//! Bridge between bramble-rs (genome→transcriptome projection) and oarfish's
//! quantification machinery.
//!
//! In oarfish's "genome-space" modes the *input* references are chromosomes,
//! but the quantification *targets* are annotated transcripts. This module
//! builds the transcript set (header + [`TranscriptInfo`]) from a bramble
//! [`G2TTree`] rather than from the input BAM/aligner header, and converts
//! bramble [`ProjectedAlignment`]s into oarfish [`ProjectedAlnRecord`]s that
//! feed the existing alignment filters and EM.
//!
//! The key invariant: bramble assigns each transcript a dense 0-based id in
//! annotation/build order, and we build the SAM header in that same order, so
//! `ProjectedAlignment::transcript_id` directly indexes `txps`/`txps_name` and
//! becomes `AlnInfo::ref_id` with no remapping.

use std::fs::File;
use std::io::{BufWriter, Write};
use std::num::NonZeroUsize;
use std::path::Path;

use anyhow::{Context, anyhow};
use tracing::{info, warn};

use noodles_sam::header::Header;
use noodles_sam::header::record::value as header_val;
use noodles_sam::header::record::value::Map as HeaderMap;

use bramble_rs::GenomicAlignment;
use bramble_rs::ProjectedAlignment;
use bramble_rs::ProjectionConfig;
use bramble_rs::annotation::{Transcript, load_transcripts};
use bramble_rs::fasta::FastaDb;
use bramble_rs::g2t::{G2TTree, build_g2t_from_refnames};

use crate::prog_opts::Args;
use crate::util::oarfish_types::{ProjectedAlnRecord, TranscriptInfo};

/// Load a GTF/GFF annotation and build the genome→transcriptome index.
///
/// `refnames[i]` is the chromosome whose 0-based reference id is `i`; it must
/// match the `ref_id` placed on every `GenomicAlignment` handed to
/// [`bramble_rs::project_group`] (i.e. the input BAM header order, or the
/// aligner target order). When `genome_fasta` is provided, exon sequences are
/// loaded so bramble can perform soft-clip rescue.
/// The transcripts of an annotation, as bramble's own loader gives them. A GTF file is read
/// here, since only three of its columns and one attribute are needed and bramble's loader
/// decodes every attribute of every record, which for a large annotation takes several times
/// as long as everything else before mapping; any other file goes to bramble's loader.
pub fn load_annotation_transcripts(path: &Path) -> anyhow::Result<Vec<Transcript>> {
    let is_gtf = path
        .extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| e.eq_ignore_ascii_case("gtf"));
    if is_gtf {
        let file = std::fs::File::open(path)
            .with_context(|| format!("opening the annotation {}", path.display()))?;
        load_gtf_transcripts(std::io::BufReader::with_capacity(1 << 20, file))
            .with_context(|| format!("reading the annotation {}", path.display()))
    } else {
        load_transcripts(path)
    }
}

/// The value of the first `key` attribute in a GTF attribute column (`key "value"; ...`).
/// `Err` when a quoted value is not closed, as in a line cut short.
fn gtf_attribute<'a>(attrs: &'a [u8], key: &[u8]) -> Result<Option<&'a [u8]>, ()> {
    let mut i = 0;
    while i < attrs.len() {
        while i < attrs.len() && (attrs[i] == b' ' || attrs[i] == b';') {
            i += 1;
        }
        let key_start = i;
        while i < attrs.len() && attrs[i] != b' ' && attrs[i] != b';' {
            i += 1;
        }
        let this_key = &attrs[key_start..i];
        while i < attrs.len() && attrs[i] == b' ' {
            i += 1;
        }
        let value = if attrs.get(i) == Some(&b'"') {
            let start = i + 1;
            i = start;
            while i < attrs.len() && attrs[i] != b'"' {
                // a backslash escapes the next byte
                i += if attrs[i] == b'\\' { 2 } else { 1 };
            }
            if i >= attrs.len() {
                return Err(());
            }
            let end = i;
            i = end + 1;
            &attrs[start..end]
        } else {
            let start = i;
            while i < attrs.len() && attrs[i] != b';' {
                i += 1;
            }
            attrs[start..i].trim_ascii_end()
        };
        if this_key == key {
            return Ok(Some(value));
        }
    }
    Ok(None)
}

/// Transcripts from the `transcript` and `exon` records of a GTF stream: each transcript's
/// sequence and strand from its first record, its exons in file order, 1-based with the end
/// one past the last base (bramble's convention).
fn load_gtf_transcripts(mut reader: impl std::io::BufRead) -> anyhow::Result<Vec<Transcript>> {
    use bramble_rs::annotation::Exon;
    let mut index: std::collections::HashMap<Vec<u8>, usize> = std::collections::HashMap::new();
    let mut transcripts: Vec<Transcript> = Vec::new();
    let mut line = Vec::new();
    let mut line_no = 0u64;
    // Records that are not where their transcript's first record is: kept, as bramble's
    // loader keeps them, and reported.
    let (mut elsewhere, mut first_elsewhere) = (0u64, None);
    loop {
        line.clear();
        if reader.read_until(b'\n', &mut line)? == 0 {
            break;
        }
        line_no += 1;
        let rec = line.trim_ascii_end();
        if rec.is_empty() || rec[0] == b'#' {
            continue;
        }
        let mut cols = rec.splitn(9, |&b| b == b'\t');
        let mut col = || {
            cols.next()
                .ok_or_else(|| anyhow::anyhow!("GTF line {line_no}: fewer than 9 columns"))
        };
        let seqname = col()?;
        let _source = col()?;
        let feature = col()?;
        if feature != b"transcript" && feature != b"exon" {
            continue;
        }
        let coord = |b: &[u8], what: &str| -> anyhow::Result<u32> {
            std::str::from_utf8(b)
                .ok()
                .and_then(|s| s.parse::<u32>().ok())
                .filter(|&v| v >= 1)
                .ok_or_else(|| anyhow::anyhow!("GTF line {line_no}: bad {what}"))
        };
        let start = coord(col()?, "start")?;
        let end = coord(col()?, "end")?
            .checked_add(1)
            .ok_or_else(|| anyhow::anyhow!("GTF line {line_no}: end out of range"))?;
        let _score = col()?;
        let strand = match col()? {
            b"+" => '+',
            b"-" => '-',
            b"." => '.',
            b"?" => '?',
            _ => anyhow::bail!("GTF line {line_no}: bad strand"),
        };
        let _frame = col()?;
        if start >= end {
            anyhow::bail!("GTF line {line_no}: the record ends before it starts");
        }
        let id = gtf_attribute(col()?, b"transcript_id")
            .map_err(|()| {
                anyhow::anyhow!("GTF line {line_no}: an attribute's quote is not closed")
            })?
            .filter(|id| !id.is_empty())
            .ok_or_else(|| anyhow::anyhow!("GTF line {line_no}: missing transcript_id"))?;
        let at = match index.get(id) {
            Some(&at) => at,
            None => {
                index.insert(id.to_vec(), transcripts.len());
                transcripts.push(Transcript {
                    id: String::from_utf8_lossy(id).into_owned(),
                    seqname: String::from_utf8_lossy(seqname).into_owned(),
                    strand,
                    exons: Vec::new(),
                });
                transcripts.len() - 1
            }
        };
        let tx = &mut transcripts[at];
        if tx.strand != strand || tx.seqname.as_bytes() != seqname {
            if elsewhere == 0 {
                first_elsewhere = Some((line_no, tx.id.clone()));
            }
            elsewhere += 1;
        }
        if feature == b"exon" {
            tx.exons.push(Exon { start, end });
        }
    }
    if let Some((line, id)) = first_elsewhere {
        tracing::warn!(
            "the annotation has {elsewhere} records on another sequence or strand than their \
             transcript's first record (the first is on line {line}, transcript {id}); a \
             transcript ID should name one transcript at one locus"
        );
    }
    Ok(transcripts)
}

pub fn load_g2t(
    annotation: &Path,
    refnames: &[String],
    rescue_fasta: Option<FastaDb>,
) -> anyhow::Result<G2TTree> {
    info!("loading annotation from {}", annotation.display());
    let transcripts = load_annotation_transcripts(annotation)
        .with_context(|| format!("failed to load annotation {}", annotation.display()))?;
    info!("loaded {} transcripts from annotation", transcripts.len());
    build_g2t_from_transcripts(&transcripts, refnames, rescue_fasta)
}

/// Build the genome→transcriptome index from already-parsed transcripts. Lets
/// callers (e.g. genome-read mode) parse the annotation once and reuse the
/// transcripts for both junction extraction and index building.
///
/// `rescue_fasta` is the (already-resolved) reference sequence for bramble's
/// soft-clip rescue, sourced by the caller either from a FASTA file or from the
/// loaded aligner index; `None` disables rescue. bramble copies the per-exon
/// sequences it needs into the index, so the `FastaDb` is dropped on return.
pub fn build_g2t_from_transcripts(
    transcripts: &[Transcript],
    refnames: &[String],
    rescue_fasta: Option<FastaDb>,
) -> anyhow::Result<G2TTree> {
    let g2t = build_g2t_from_refnames(transcripts, refnames, rescue_fasta.as_ref())
        .context("failed to build genome-to-transcriptome index")?;
    info!("built g2t index over {} transcripts", g2t.num_transcripts());
    Ok(g2t)
}

/// Write a BED12 of transcript models derived from `transcripts`, suitable for
/// the aligner's `--junc-bed`-equivalent junction loader. The aligner derives
/// the splice junctions from the exon-block structure and uses them to
/// guide/score spliced alignment, which non-trivially improves alignment
/// accuracy.
///
/// Only multi-exon transcripts (which actually define junctions) are written.
/// Returns the number of transcript models written. Coordinates: bramble `Exon`
/// is 1-based `start` with `end == 1-based-inclusive-end + 1`, so the 0-based
/// half-open BED exon is `[start-1, end-1)` with size `end-start`.
pub fn write_annotation_junction_bed(
    transcripts: &[Transcript],
    path: &Path,
) -> anyhow::Result<usize> {
    let f = File::create(path)
        .with_context(|| format!("failed to create junction BED {}", path.display()))?;
    let mut w = BufWriter::new(f);
    let mut n = 0usize;
    for tx in transcripts {
        if tx.exons.len() < 2 {
            continue; // single-exon transcripts contribute no junctions
        }
        let mut exons: Vec<(u32, u32)> = tx
            .exons
            .iter()
            .map(|e| (e.start.saturating_sub(1), e.end.saturating_sub(1)))
            .collect();
        exons.sort_by_key(|e| e.0);
        let chrom_start = exons[0].0;
        let chrom_end = exons.last().unwrap().1;
        let strand = match tx.strand {
            '+' => '+',
            '-' => '-',
            _ => '.',
        };
        let mut sizes = String::new();
        let mut starts = String::new();
        for (s, e) in &exons {
            sizes.push_str(&(e - s).to_string());
            sizes.push(',');
            starts.push_str(&(s - chrom_start).to_string());
            starts.push(',');
        }
        // BED12: chrom start end name score strand thickStart thickEnd rgb blockCount blockSizes blockStarts
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            tx.seqname,
            chrom_start,
            chrom_end,
            tx.id,
            1000,
            strand,
            chrom_start,
            chrom_end,
            0,
            exons.len(),
            sizes,
            starts,
        )?;
        n += 1;
    }
    w.flush()?;
    Ok(n)
}

/// Build a transcriptome SAM header plus the parallel `TranscriptInfo` and name
/// vectors from a bramble [`G2TTree`].
///
/// The header references are the transcripts, in bramble's dense `tid` order,
/// so a returned `txps[tid]` / `names[tid]` lines up with
/// `ProjectedAlignment::transcript_id`.
pub fn build_transcriptome_header_and_info(
    g2t: &G2TTree,
    args: &Args,
) -> anyhow::Result<(Header, Vec<TranscriptInfo>, Vec<String>)> {
    let n = g2t.num_transcripts();
    let mut builder = Header::builder();
    let mut txps: Vec<TranscriptInfo> = Vec::with_capacity(n);
    let mut names: Vec<String> = Vec::with_capacity(n);

    let mut n_zero_len = 0usize;
    for tid in 0..n {
        let tid = tid as u32;
        let name = g2t
            .transcript_name(tid)
            .ok_or_else(|| anyhow!("g2t index missing a name for transcript id {tid}"))?
            .to_string();
        let raw_len = g2t
            .transcript_len(tid)
            .ok_or_else(|| anyhow!("g2t index missing a length for transcript id {tid}"))?;
        // A transcript with no usable exons would have length 0; substitute 1 so
        // the header/`TranscriptInfo` stay index-aligned with bramble's tids. No
        // alignment will project to such a transcript.
        if raw_len == 0 {
            n_zero_len += 1;
        }
        let len = NonZeroUsize::new(raw_len.max(1) as usize).expect("len >= 1");

        builder = builder.add_reference_sequence(
            name.clone(),
            HeaderMap::<header_val::map::ReferenceSequence>::new(len),
        );

        let info = if args.model_coverage {
            TranscriptInfo::with_len_and_bin_width(len, args.bin_width)
        } else {
            TranscriptInfo::with_len(len)
        };
        txps.push(info);
        names.push(name);
    }

    builder = builder.add_program("bramble", HeaderMap::<header_val::map::Program>::default());

    if n_zero_len > 0 {
        warn!(
            "{} transcript(s) in the annotation had zero exonic length; they were retained with length 1.",
            n_zero_len
        );
    }
    info!(
        "constructed transcriptome header with {} transcripts.",
        names.len()
    );

    Ok((builder.build(), txps, names))
}

/// Convert bramble's per-alignment projection results into oarfish's neutral
/// [`ProjectedAlnRecord`] hand-off type (consumed by
/// [`crate::util::oarfish_types::AlignmentFilters::filter_projected`]).
///
/// `src_scores[i]` is the alignment score of the i-th source genomic alignment
/// (the slice passed to `project_group`); each `ProjectedAlignment` carries its
/// `input_index` into that slice, so projections from the same genomic locus
/// share a score. An empty `src_scores` yields `aln_score = 0` for all.
pub fn projected_to_records(
    projected: &[ProjectedAlignment],
    src_scores: &[i32],
) -> Vec<ProjectedAlnRecord> {
    projected
        .iter()
        .map(|p| ProjectedAlnRecord {
            ref_id: p.transcript_id,
            start: p.transcript_start,
            end: p.transcript_end,
            aligned_len: p.aligned_len,
            query_aligned_len: p.query_aligned_len,
            is_reverse: p.is_reverse,
            similarity: p.similarity_score,
            aln_score: src_scores.get(p.input_index).copied().unwrap_or(0),
        })
        .collect()
}

/// The projection configuration to use for the run. oarfish is a long-read
/// quantifier, so genome-space projection always uses long-read tolerances;
/// soft-clip rescue is enabled when a genome FASTA is available.
/// Resolve the genome FASTA used for bramble's soft-clip rescue, honoring the
/// rescue-on-by-default policy and `--no-rescue`. Priority: explicit
/// `--genome-fasta`; else `--genome` itself when it is a FASTA (genome read
/// mode). Returns `None` when rescue is disabled, or when no sequence source is
/// available — e.g. `--genome` is a prebuilt index and no `--genome-fasta` was
/// given (index-sourced rescue is a separate path).
pub fn rescue_fasta_path(args: &Args) -> Option<std::path::PathBuf> {
    if args.no_rescue {
        return None;
    }
    if let Some(p) = &args.genome_fasta {
        return Some(p.clone());
    }
    if let Some(g) = &args.genome
        && crate::util::file_utils::is_fasta(g).unwrap_or(false)
    {
        return Some(g.clone());
    }
    None
}

/// Load the soft-clip-rescue reference from a FASTA path, if one is resolved by
/// [`rescue_fasta_path`] (explicit `--genome-fasta`, or a FASTA `--genome`).
/// Returns `None` when rescue is disabled or no FASTA source applies (e.g.
/// `--genome` is a prebuilt index — sequences are then sourced from the index).
pub fn load_rescue_fasta(args: &Args) -> anyhow::Result<Option<FastaDb>> {
    match rescue_fasta_path(args) {
        Some(p) => {
            info!(
                "loading genome FASTA for soft-clip rescue from {}",
                p.display()
            );
            Ok(Some(FastaDb::load(&p).with_context(|| {
                format!("failed to load genome FASTA {}", p.display())
            })?))
        }
        None => Ok(None),
    }
}

/// Long-read projection config. `use_fasta` reflects whether a rescue reference
/// was actually resolved (from a FASTA or the aligner index) — soft-clip rescue
/// is on by default and disabled by `--no-rescue` or the absence of any source.
pub fn projection_config(args: &Args, use_fasta: bool) -> ProjectionConfig {
    ProjectionConfig {
        long_reads: true,
        use_fasta,
        junc_miss_discount: args.junc_miss_discount,
    }
}

/// Reverse-complement a nucleotide sequence into a fresh uppercase buffer.
///
/// bramble's soft-clip rescue expects the read sequence in *forward-reference*
/// orientation — the orientation in which a BAM stores `SEQ` (reverse-complemented
/// relative to the original read when the alignment is on the reverse strand), and
/// the orientation the CIGAR is written in. The genome-BAM path gets this for free
/// from the BAM. In genome *read* mode we hold the read in its original FASTQ
/// orientation, so a reverse-strand mapping must be reverse-complemented before it
/// is handed to bramble; otherwise the clip-rescue slices the wrong end of the read.
pub fn revcomp(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| match b {
            b'A' | b'a' => b'T',
            b'C' | b'c' => b'G',
            b'G' | b'g' => b'C',
            b'T' | b't' => b'A',
            b'U' | b'u' => b'A',
            _ => b'N',
        })
        .collect()
}

/// Convert a rammap spliced genome alignment (wrapped as `OMapping`) into a
/// bramble [`GenomicAlignment`]. rammap's `target_id` is the 0-based index into
/// the aligner's reference list (the same order the `G2TTree` is built in; see
/// [`crate::util::aligner::get_genome_aligner_from_args`]), so it is used
/// directly as the bramble `ref_id`. The query sequence is not attached here
/// (soft-clip rescue is handled by the caller); `read_len` carries the query
/// length needed for NH / aligned-fraction. Returns `None` for mappings lacking
/// a CIGAR (the projection needs one).
pub fn mapping_to_genomic_alignment(
    m: &crate::util::mapper::OMapping,
    query_name: &str,
    read_len: usize,
) -> Option<GenomicAlignment> {
    let cigar_ops = m.m.cigar_ops.as_ref()?;
    if cigar_ops.is_empty() {
        return None;
    }
    // rammap CigarOp uses BAM op codes (0=M,1=I,2=D,3=N,4=S,5=H,...), matching
    // the `(len, op)` representation bramble expects. BUT rammap's `cigar_ops`
    // cover only the *aligned* span (M/N/I/D); the soft-clips are implicit in
    // `query_start`/`query_end` (rammap only materializes them when writing SAM).
    // bramble's soft-clip rescue keys on explicit leading/trailing `S` ops, so we
    // reconstruct them here in reference-forward orientation, otherwise rescue
    // never fires (and isoform accuracy silently drops to the no-rescue baseline).
    let is_reverse = matches!(m.m.strand, rammap::api::Strand::Reverse);
    let clip5 = if is_reverse {
        read_len.saturating_sub(m.m.query_end)
    } else {
        m.m.query_start
    };
    let clip3 = if is_reverse {
        m.m.query_start
    } else {
        read_len.saturating_sub(m.m.query_end)
    };
    let mut cigar: Vec<(u32, u8)> = Vec::with_capacity(cigar_ops.len() + 2);
    if clip5 > 0 {
        cigar.push((clip5 as u32, 4)); // 4 = S (soft clip)
    }
    cigar.extend(cigar_ops.iter().map(|c| (c.len, c.op)));
    if clip3 > 0 {
        cigar.push((clip3 as u32, 4));
    }
    let ts_strand = m.m.trans_strand.map(|s| match s {
        rammap::api::Strand::Forward => '+',
        rammap::api::Strand::Reverse => '-',
    });
    Some(GenomicAlignment {
        query_name: query_name.to_string(),
        ref_id: m.m.target_id as i32,
        ref_start: (m.m.target_start as i64) + 1, // rammap target_start is 0-based; SAM POS is 1-based
        is_reverse,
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
        read_len,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gtf_transcripts_are_read() {
        let gtf = concat!(
            "#!comment\n",
            "chr1\tsrc\tgene\t11\t90\t.\t+\t.\tgene_id \"G1\";\n",
            "chr1\tsrc\ttranscript\t11\t90\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1.1\"; tag \"a;b\";\n",
            "chr1\tsrc\texon\t11\t30\t.\t+\t.\tgene_id \"G1\"; ref_transcript_id \"X\"; transcript_id \"T1.1\";\n",
            "chr1\tsrc\tCDS\t11\t30\t.\t+\t0\tgene_id \"G1\"; transcript_id \"T1.1\";\n",
            "chr1\tsrc\texon\t71\t90\t.\t+\t.\ttranscript_id \"T1.1\"\n",
            "chr2\tsrc\texon\t5\t9\t.\t-\t.\ttranscript_id T2; gene_id G2;\r\n",
        );
        let txs = load_gtf_transcripts(gtf.as_bytes()).unwrap();
        let got: Vec<_> = txs
            .iter()
            .map(|t| {
                let exons: Vec<_> = t.exons.iter().map(|e| (e.start, e.end)).collect();
                (t.id.as_str(), t.seqname.as_str(), t.strand, exons)
            })
            .collect();
        assert_eq!(
            got,
            [
                ("T1.1", "chr1", '+', vec![(11, 31), (71, 91)]),
                ("T2", "chr2", '-', vec![(5, 10)]),
            ]
        );
    }

    /// A damaged GTF is an error that names the line, never a panic or a silent result.
    #[test]
    fn damaged_gtf_is_an_error() {
        let ex = |c: &str, a: &str| format!("chr1\ts\texon\t{c}\t.\t+\t.\t{a}\n");
        let good = ex("11\t30", "transcript_id \"T1\";");
        let bad_strand = good.replace("\t+\t", "\tx\t");
        let spaces = good.replace('\t', " ");
        let cut = format!("{good}chr1\ts\texon\t40\t");
        for (what, gtf, says) in [
            (
                "no transcript_id",
                ex("11\t30", "gene_id \"G\";"),
                "missing transcript_id",
            ),
            (
                "empty transcript_id",
                ex("11\t30", "transcript_id \"\";"),
                "missing transcript_id",
            ),
            (
                "GFF3 attributes",
                ex("11\t30", "ID=e1;Parent=T1"),
                "missing transcript_id",
            ),
            (
                "open quote",
                ex("11\t30", "transcript_id \"T1"),
                "quote is not closed",
            ),
            ("start 0", ex("0\t30", "transcript_id \"T1\";"), "bad start"),
            ("letters", ex("a\tb", "transcript_id \"T1\";"), "bad start"),
            (
                "end too large",
                ex("11\t99999999999", "transcript_id \"T1\";"),
                "bad end",
            ),
            (
                "end before start",
                ex("30\t11", "transcript_id \"T1\";"),
                "ends before it starts",
            ),
            ("strand", bad_strand, "bad strand"),
            ("spaces for tabs", spaces, "fewer than 9 columns"),
            ("cut short", cut, "line 2: fewer than 9 columns"),
            (
                "not text",
                "\u{1f}\u{8}\0\0\n\u{7}".to_string(),
                "fewer than 9 columns",
            ),
        ] {
            let err = load_gtf_transcripts(gtf.as_bytes()).expect_err(what);
            assert!(err.to_string().contains(says), "{what}: {err}");
        }
        // Read without complaint: an empty file, blank lines, and a record that is not a
        // transcript or an exon, whatever its columns hold.
        assert!(load_gtf_transcripts(&b""[..]).unwrap().is_empty());
        let odd = format!("\n{good}\nchr1\ts\tCDS\ta\tb\t.\t+\t.\tx\n");
        assert_eq!(load_gtf_transcripts(odd.as_bytes()).unwrap().len(), 1);
    }

    /// On the GTF files named in `OARFISH_TEST_GTFS` (colon-separated), this loader and
    /// bramble's give the same transcripts.
    #[test]
    #[ignore]
    fn gtf_loader_matches_bramble() {
        let Ok(paths) = std::env::var("OARFISH_TEST_GTFS") else {
            return;
        };
        for p in paths.split(':') {
            let key = |mut v: Vec<Transcript>| {
                v.sort_by(|a, b| a.id.cmp(&b.id));
                v.into_iter()
                    .map(|t| {
                        let exons: Vec<_> = t.exons.iter().map(|e| (e.start, e.end)).collect();
                        (t.id, t.seqname, t.strand, exons)
                    })
                    .collect::<Vec<_>>()
            };
            let t = std::time::Instant::now();
            let ours = key(load_annotation_transcripts(Path::new(p)).unwrap());
            let t_ours = t.elapsed();
            let t = std::time::Instant::now();
            let theirs = key(load_transcripts(Path::new(p)).unwrap());
            eprintln!(
                "{p}: {} transcripts, {t_ours:.1?} here, {:.1?} bramble",
                ours.len(),
                t.elapsed()
            );
            assert!(ours == theirs, "{p}: transcripts differ");
        }
    }
}
