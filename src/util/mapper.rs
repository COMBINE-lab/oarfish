//! Mapping-backend abstraction.
//!
//! oarfish maps raw reads with the pure-Rust
//! [`rammap`](https://github.com/jwanglab/rammap) backend.
//!
//! The backend is exposed to the rest of the crate through a small, uniform
//! surface so the hot mapping loops in [`crate::bulk`] don't need to care about
//! its internals:
//!
//! * [`Mapper`] — the built aligner type. rammap's `Aligner` is `Send + Sync`,
//!   so a single shared instance is held behind an [`Arc`](std::sync::Arc) across worker threads.
//! * [`OMapping`] — the per-alignment record type yielded for a read. It
//!   implements [`AlnRecordLike`]
//!   (transcriptome filter) and is convertible to a bramble `GenomicAlignment`
//!   via [`crate::util::projection::mapping_to_genomic_alignment`] (genome path).
//! * [`map_read`] — map one read, returning `anyhow::Result<Vec<OMapping>>`.

// ---------------------------------------------------------------------------
// Mapping backend: rammap (pure Rust)
// ---------------------------------------------------------------------------

mod backend {
    use crate::util::oarfish_types::AlnRecordLike;
    use noodles_sam::header::Header;
    use std::sync::Arc;

    /// The built aligner. rammap's `Aligner` is not `Clone` but is `Send + Sync`,
    /// so we share a single instance across worker threads behind an `Arc`
    /// (each `map_seq` call allocates its own lightweight per-call buffers).
    pub(crate) type Mapper = Arc<rammap::api::Aligner>;

    /// A rammap alignment plus the query length (rammap's `Mapping` does not carry
    /// the query length, but the transcriptome filter needs it via
    /// [`AlnRecordLike::opt_sequence_len`]).
    #[derive(Debug, Clone)]
    pub(crate) struct RammapMapping {
        pub(crate) m: rammap::api::Mapping,
        pub(crate) query_len: usize,
        /// poly(A) run at the reference-right end of the read in this mapping's orientation.
        pub(crate) tail: u32,
    }

    /// The per-alignment record yielded for a read.
    pub(crate) type OMapping = RammapMapping;

    /// Map a single read against the index, returning all of its alignments.
    ///
    /// rammap's `map_seq` is infallible and operates on a single read, which fits
    /// oarfish's existing per-thread mapping loop directly. We wrap the result in
    /// `Ok(..)` so the call sites are uniform across the mapping surface.
    #[inline]
    pub(crate) fn map_read(
        aligner: &Mapper,
        name: &[u8],
        seq: &[u8],
    ) -> anyhow::Result<Vec<OMapping>> {
        let qname = std::str::from_utf8(name).unwrap_or("read");
        let res = aligner.map_seq(qname, seq);
        // In reference orientation the tail is an A-run at the right end: the read's 3' A-run
        // when it maps forward, its 5' T-run when it maps reverse.
        let tail_fw = crate::util::read_ends::terminal_run(seq.iter().rev().copied(), b'A');
        let tail_rc = crate::util::read_ends::terminal_run(seq.iter().copied(), b'T');
        Ok(res
            .mappings
            .into_iter()
            .map(|m| {
                let tail = if m.strand == rammap::api::Strand::Reverse {
                    tail_rc
                } else {
                    tail_fw
                };
                RammapMapping {
                    m,
                    query_len: seq.len(),
                    tail,
                }
            })
            .collect())
    }

    impl AlnRecordLike for RammapMapping {
        fn opt_sequence_len(&self) -> Option<usize> {
            Some(self.query_len)
        }

        fn is_reverse_complemented(&self) -> bool {
            self.m.strand == rammap::api::Strand::Reverse
        }

        fn is_unmapped(&self) -> bool {
            // rammap only returns mapped alignments.
            false
        }

        fn ref_id(&self, _header: &Header) -> anyhow::Result<usize> {
            // rammap's `target_id` is the 0-based index into the aligner's
            // reference list, which is the same order the SAM header is built in
            // (see `crate::util::aligner`), so it equals the header reference id.
            Ok(self.m.target_id)
        }

        fn aln_span(&self) -> Option<usize> {
            // reference-consuming span of the alignment.
            Some(self.m.target_end - self.m.target_start)
        }

        fn aln_score(&self) -> Option<i64> {
            Some(self.m.score as i64)
        }

        fn aln_start(&self) -> u32 {
            self.m.target_start as u32
        }

        fn aln_end(&self) -> u32 {
            self.m.target_end as u32
        }

        fn is_supp(&self) -> bool {
            self.m.is_supplementary
        }

        fn end_evidence(&self) -> crate::util::read_ends::EndEvidence {
            // Query spans are on the read as given; in reference orientation a reverse mapping
            // swaps which end each clip is at.
            let (qs, qe) = (self.m.query_start as u32, self.m.query_end as u32);
            let ql = self.query_len as u32;
            let (clip_left, clip_right) = if self.m.strand == rammap::api::Strand::Reverse {
                (ql.saturating_sub(qe), qs)
            } else {
                (qs, ql.saturating_sub(qe))
            };
            crate::util::read_ends::EndEvidence {
                clip_left: Some(clip_left),
                clip_right: Some(clip_right),
                tail: Some(self.tail),
            }
        }

        fn name(&self) -> Option<String> {
            None
        }
    }

    /// The rammap alignment score (`AS`).
    #[inline]
    pub(crate) fn alignment_score(m: &OMapping) -> i32 {
        m.m.score
    }
}

use crate::util::oarfish_types::AlnRecordLike;
pub(crate) use backend::{OMapping, alignment_score, map_read};

/// The rammap aligner, as used by the genome-projection path.
pub(crate) type RammapMapper = std::sync::Arc<rammap::api::Aligner>;

/// Genome read-mode mapping backend: rammap (default) or spearfish's spliced mapper.
#[derive(Clone)]
pub(crate) enum GenomeMapper {
    Rammap(RammapMapper),
    Spearfish(std::sync::Arc<spearfish::genome::SplicedMapper>),
}

impl GenomeMapper {
    /// Map `seq` to the genome and append its alignments to `galns` in the form the
    /// projection takes, with their scores in `scores`.
    ///
    /// A spearfish alignment is its exon blocks and no more: each block is one `M` run (with
    /// one `I` or `D` where the read and genome lengths of the block differ), introns are
    /// `N`, and the unaligned read ends are soft clips. No base is aligned inside a block.
    /// That is all the projection reads, so the blocks go to it as they are, with no SAM or
    /// BAM record in between.
    pub(crate) fn map_into(
        &self,
        name: &[u8],
        query_name: &str,
        seq: &[u8],
        galns: &mut Vec<bramble_rs::GenomicAlignment>,
        scores: &mut Vec<i32>,
    ) -> anyhow::Result<()> {
        match self {
            GenomeMapper::Rammap(a) => {
                for m in map_read(a, name, seq)?.iter() {
                    if let Some(ga) = crate::util::projection::mapping_to_genomic_alignment(
                        m,
                        query_name,
                        seq.len(),
                    ) {
                        galns.push(ga);
                        scores.push(alignment_score(m));
                    }
                }
            }
            GenomeMapper::Spearfish(m) => {
                use spearfish::genome::TranscriptStrand;
                let r = m.map(seq);
                for a in r.alignments.iter() {
                    // (BAM operation codes: M 0, I 1, D 2, N 3, S 4)
                    let cigar: Vec<(u32, u8)> = a
                        .cigar(r.len)
                        .into_iter()
                        .map(|op| match op.len_and_letter() {
                            (n, 'M') => (n, 0),
                            (n, 'I') => (n, 1),
                            (n, 'D') => (n, 2),
                            (n, 'N') => (n, 3),
                            (n, _) => (n, 4),
                        })
                        .collect();
                    let ts_strand = match a.transcript_strand {
                        TranscriptStrand::Forward => Some('+'),
                        TranscriptStrand::Reverse => Some('-'),
                        TranscriptStrand::Unknown => None,
                    };
                    galns.push(bramble_rs::GenomicAlignment {
                        query_name: query_name.to_string(),
                        ref_id: a.seq as i32,
                        ref_start: a.target_start as i64 + 1,
                        is_reverse: a.reverse,
                        cigar,
                        sequence: None,
                        is_paired: false,
                        is_first_in_pair: false,
                        xs_strand: None,
                        ts_strand,
                        hit_index: 0,
                        mate_ref_id: None,
                        mate_ref_start: None,
                        mate_is_unmapped: false,
                        read_len: seq.len(),
                    });
                    scores.push(a.score);
                }
            }
        }
        Ok(())
    }
}

/// Transcriptome read-mode mapping backend: rammap (default) or spearfish.
#[derive(Clone)]
pub(crate) enum Mapper {
    Rammap(RammapMapper),
    Spearfish(std::sync::Arc<spearfish::Mapper>),
}

/// spearfish scores are real-valued; oarfish's filter takes integers. Scores are scaled by
/// this factor.
pub(crate) const SPEARFISH_SCORE_SCALE: f32 = 10.0;

/// Default score→probability denominator for spearfish hits (scaled scores): the scale
/// spearfish suggests, `spearfish::SCORE_DENOM`, so that mapping in process weighs hits as a RAD
/// file from `spearfish map` does (`rad_input`). With spearfish 0.2 that is 2: a hit Δ below
/// the read's best (spearfish units) weighs exp(-Δ / 2).
pub(crate) const SPEARFISH_SCORE_DENOM: f32 = spearfish::SCORE_DENOM * SPEARFISH_SCORE_SCALE;

/// A spearfish hit plus the read length (for the aligned-fraction filter).
#[derive(Debug, Clone)]
pub(crate) struct SpearfishMapping {
    pub(crate) hit: spearfish::Hit,
    pub(crate) query_len: usize,
}

/// One transcriptome alignment from either backend.
// A run uses one backend, so every value is the same variant, and they only live while their
// read is filtered. Boxing the rammap variant would add an allocation per alignment on the
// default backend to save memory only on spearfish's short-lived hits.
#[allow(clippy::large_enum_variant)]
#[derive(Debug, Clone)]
pub(crate) enum TxMapping {
    Rammap(OMapping),
    Spearfish(SpearfishMapping),
}

/// Map one read in transcriptome read mode with whichever backend is configured.
#[inline]
pub(crate) fn map_read_txome(
    mapper: &Mapper,
    name: &[u8],
    seq: &[u8],
) -> anyhow::Result<Vec<TxMapping>> {
    match mapper {
        Mapper::Rammap(a) => Ok(map_read(a, name, seq)?
            .into_iter()
            .map(TxMapping::Rammap)
            .collect()),
        Mapper::Spearfish(m) => {
            let r = m.map(seq);
            Ok(r.hits
                .into_iter()
                .map(|hit| {
                    TxMapping::Spearfish(SpearfishMapping {
                        hit,
                        query_len: seq.len(),
                    })
                })
                .collect())
        }
    }
}

impl AlnRecordLike for TxMapping {
    fn opt_sequence_len(&self) -> Option<usize> {
        match self {
            TxMapping::Rammap(m) => m.opt_sequence_len(),
            TxMapping::Spearfish(m) => Some(m.query_len),
        }
    }
    fn is_reverse_complemented(&self) -> bool {
        match self {
            TxMapping::Rammap(m) => m.is_reverse_complemented(),
            TxMapping::Spearfish(m) => m.hit.reverse,
        }
    }
    fn is_unmapped(&self) -> bool {
        match self {
            TxMapping::Rammap(m) => m.is_unmapped(),
            TxMapping::Spearfish(_) => false,
        }
    }
    fn ref_id(&self, header: &noodles_sam::header::Header) -> anyhow::Result<usize> {
        match self {
            TxMapping::Rammap(m) => m.ref_id(header),
            // spearfish transcript ids follow index order, which is the header order.
            TxMapping::Spearfish(m) => Ok(m.hit.tx as usize),
        }
    }
    fn aln_span(&self) -> Option<usize> {
        match self {
            TxMapping::Rammap(m) => m.aln_span(),
            TxMapping::Spearfish(m) => Some((m.hit.target_end - m.hit.target_start) as usize),
        }
    }
    fn aln_score(&self) -> Option<i64> {
        match self {
            TxMapping::Rammap(m) => m.aln_score(),
            // The quantification score: the mapping score plus evidence spearfish keeps out of
            // its own ranking (the end fit of reads without a poly(A) tail); equal to it otherwise.
            TxMapping::Spearfish(m) => {
                Some((m.hit.quant_score * SPEARFISH_SCORE_SCALE).round() as i64)
            }
        }
    }
    fn aln_start(&self) -> u32 {
        match self {
            TxMapping::Rammap(m) => m.aln_start(),
            TxMapping::Spearfish(m) => m.hit.target_start,
        }
    }
    fn aln_end(&self) -> u32 {
        match self {
            TxMapping::Rammap(m) => m.aln_end(),
            TxMapping::Spearfish(m) => m.hit.target_end,
        }
    }
    fn is_supp(&self) -> bool {
        match self {
            TxMapping::Rammap(m) => m.is_supp(),
            TxMapping::Spearfish(_) => false,
        }
    }
    fn name(&self) -> Option<String> {
        None
    }
}
