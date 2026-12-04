use clap::Parser;
use noodles_sam::Header;
use std::num::NonZeroUsize;
use util::oarfish_types::NamedDigestVec;

// Genome-projection mapping churns many small allocations across worker threads;
// glibc malloc fragments/retains that into large peak RSS. mimalloc keeps the
// peak down and returns memory to the OS. (Disable with `--no-default-features`.)
//
// `nudgy::Bump` wraps it (or the system allocator) and forwards every call until
// the per-thread arenas for small blocks are turned on: by default with
// `--mapper spearfish`, and not with `--bump-alloc=off`.
#[cfg(feature = "mimalloc")]
#[global_allocator]
static GLOBAL: nudgy::Bump<mimalloc::MiMalloc> = nudgy::Bump::new(mimalloc::MiMalloc);
#[cfg(not(feature = "mimalloc"))]
#[global_allocator]
static GLOBAL: nudgy::Bump<std::alloc::System> = nudgy::Bump::new(std::alloc::System);

use num_format::{Locale, ToFormattedString};
use std::{fs::File, io};
use tracing::info;
use tracing_subscriber::{EnvFilter, filter::LevelFilter, fmt, prelude::*};

use noodles_bam as bam;
use noodles_bgzf as bgzf;

mod alignment_parser;
mod bootstrap;
mod bulk;
mod em;
mod em_components;
mod em_read;
#[cfg(test)]
mod em_tests;
mod eq_classes;
mod presence;
mod prog_opts;
mod rad_input;
mod single_cell;
mod truncation;
mod util;

use crate::prog_opts::{Args, FilterGroup};
use crate::util::aligner::{get_aligner_from_args, get_aligner_from_fastas};
use crate::util::digest_utils;
use crate::util::normalize_probability::normalize_read_probs;
use crate::util::oarfish_types::{AlignmentFilters, TranscriptInfo};
use crate::util::projection;
use crate::util::{
    binomial_probability::binomial_continuous_prob, kde_utils, logistic_probability::logistic_prob,
};

/// The header whose names the output files hold: with `--gencode`, each cut at its first
/// `|`. Reference signatures are computed from the header as given, before this.
fn output_header(header: Header, args: &Args) -> anyhow::Result<Header> {
    if args.gencode {
        crate::util::aligner::gencode_names(&header)
    } else {
        Ok(header)
    }
}

/// The transcript names of a header, in order.
fn names_of(header: &Header) -> Vec<String> {
    header
        .reference_sequences()
        .iter()
        .map(|(rseq, _)| rseq.to_string())
        .collect()
}

fn get_txp_info_from_header(
    header: &Header,
    args: &Args,
) -> anyhow::Result<(Vec<TranscriptInfo>, Vec<String>)> {
    let num_ref_seqs = header.reference_sequences().len();
    let mut txps: Vec<TranscriptInfo> = Vec::with_capacity(num_ref_seqs);
    let mut txps_name: Vec<String> = Vec::with_capacity(num_ref_seqs);

    // loop over the transcripts in the header and fill in the relevant
    // information here.
    if args.model_coverage {
        for (rseq, rmap) in header.reference_sequences().iter() {
            txps.push(TranscriptInfo::with_len_and_bin_width(
                rmap.length(),
                args.bin_width,
            ));
            txps_name.push(rseq.to_string());
        }
    } else {
        for (rseq, rmap) in header.reference_sequences().iter() {
            txps.push(TranscriptInfo::with_len(rmap.length()));
            txps_name.push(rseq.to_string());
        }
    }
    info!(
        "parsed reference information for {} transcripts.",
        txps.len().to_formatted_string(&Locale::en)
    );
    Ok((txps, txps_name))
}

/// The score→probability denominator: the one given, else the default of the mode (genome
/// modes weigh projected alignments by the aligner's score on their own scale).
fn default_score_prob_denom(args: &Args) -> f32 {
    args.score_prob_denom.unwrap_or(
        if args.genome.is_some() || args.genome_alignments.is_some() {
            crate::prog_opts::DEFAULT_PROJECTED_SCORE_PROB_DENOM
        } else {
            crate::prog_opts::DEFAULT_SCORE_PROB_DENOM
        },
    )
}

fn get_filter_opts(args: &Args) -> anyhow::Result<AlignmentFilters> {
    // In genome (projection) mode `--score-prob-denom` scales the mapper's alignment score
    // where a read's projected alignments are weighted by it (`--projected-prob-source score`
    // or `combined`). With `similarity` the score is not used, so the flag would do nothing:
    // reject it rather than silently ignoring it.
    if args.score_prob_denom.is_some()
        && (args.genome.is_some() || args.genome_alignments.is_some())
        && args.projected_prob_source == crate::prog_opts::ProjProbSource::Similarity
    {
        anyhow::bail!(
            "--score-prob-denom does not apply with --projected-prob-source similarity: a read's \
             projected alignments are then weighted by the projection similarity alone, not by \
             the alignment score that --score-prob-denom scales."
        );
    }

    // set all of the filter options that the user
    // wants to apply.
    match args.filter_group {
        Some(FilterGroup::NoFilters) => {
            info!("disabling alignment filters.");
            // override individual parameters if the user passed them in explicitly
            let fpc = args
                .five_prime_clip
                .provided_or_u32("overriding 5' clip with user-provided value", u32::MAX);
            let tpc = args
                .three_prime_clip
                .provided_or_i64("overriding 3' clip with user-provided value", i64::MAX);
            let st = args
                .score_threshold
                .provided_or_f32("overriding score threshold with user-provided value", 0_f32);
            let maf = args.min_aligned_fraction.provided_or_f32(
                "overriding min aligned fraction with user-provided value",
                0_f32,
            );
            let mal = args.min_aligned_len.provided_or_u32(
                "overriding min aligned length with user-provided value",
                1_u32,
            );

            Ok(AlignmentFilters::builder()
                .five_prime_clip(fpc)
                .three_prime_clip(tpc)
                .score_threshold(st)
                .min_aligned_fraction(maf)
                .min_aligned_len(mal)
                .which_strand(args.strand_filter)
                .model_coverage(args.model_coverage)
                .logistic_growth_rate(args.growth_rate)
                .write_assignment_probs(args.write_assignment_probs.is_some())
                .write_assignment_probs_type(args.write_assignment_probs.clone())
                .score_prob_denom(default_score_prob_denom(args))
                .build())
        }
        Some(FilterGroup::NanocountFilters) => {
            info!("setting filters to nanocount defaults.");
            // override individual parameters if the user passed them in explicitly
            let fpc = args
                .five_prime_clip
                .provided_or_u32("overriding 5' clip with user-provided value", u32::MAX);
            let tpc = args
                .three_prime_clip
                .provided_or_i64("overriding 3' clip with user-provided value", 50_i64);
            let st = args.score_threshold.provided_or_f32(
                "overriding score threshold with user-provided value",
                0.95_f32,
            );
            let maf = args.min_aligned_fraction.provided_or_f32(
                "overriding min aligned fraction with user-provided value",
                0.5_f32,
            );
            let mal = args.min_aligned_len.provided_or_u32(
                "overriding min aligned length with user-provided value",
                50_u32,
            );

            Ok(AlignmentFilters::builder()
                .five_prime_clip(fpc)
                .three_prime_clip(tpc)
                .score_threshold(st)
                .min_aligned_fraction(maf)
                .min_aligned_len(mal)
                .which_strand(bio_types::strand::Strand::Forward)
                .model_coverage(args.model_coverage)
                .logistic_growth_rate(args.growth_rate)
                .write_assignment_probs(args.write_assignment_probs.is_some())
                .write_assignment_probs_type(args.write_assignment_probs.clone())
                .score_prob_denom(default_score_prob_denom(args))
                .build())
        }
        None => {
            info!("setting user-provided filter parameters.");
            Ok(AlignmentFilters::builder()
                .five_prime_clip(args.five_prime_clip.try_as_u32()?)
                .three_prime_clip(args.three_prime_clip.try_as_i64()?)
                .score_threshold(args.score_threshold.try_as_f32()?)
                .min_aligned_fraction(args.min_aligned_fraction.try_as_f32()?)
                .min_aligned_len(args.min_aligned_len.try_as_u32()?)
                .which_strand(args.strand_filter)
                .model_coverage(args.model_coverage)
                .logistic_growth_rate(args.growth_rate)
                .write_assignment_probs(args.write_assignment_probs.is_some())
                .write_assignment_probs_type(args.write_assignment_probs.clone())
                .score_prob_denom(default_score_prob_denom(args))
                .build())
        }
    }
}

/// Genome-BAM mode: project a spliced, genome-aligned (name-collated) BAM onto
/// the transcripts in `--annotation` and quantify.
fn run_genome_alignments(args: &Args, filter_opts: AlignmentFilters) -> anyhow::Result<()> {
    let bam_path = args
        .genome_alignments
        .clone()
        .expect("genome_alignments present");
    let annotation = args
        .annotation
        .clone()
        .expect("--annotation is required with --genome-alignments");

    info!("oarfish is operating in genome-alignment (projection) mode");

    // open the genome BAM with a multithreaded bgzf decoder
    let afile = File::open(&bam_path)?;
    let decomp_threads = 1.max(args.threads.saturating_sub(1));
    let worker_count = NonZeroUsize::new(decomp_threads).expect("decompression threads >= 1");
    let decoder = bgzf::io::MultithreadedReader::with_worker_count(worker_count, afile);
    let mut reader = bam::io::Reader::from(decoder);

    // the genome header gives us the chromosome -> RefId mapping; also enforce
    // that the BAM is name-collated (required for per-read-name projection).
    let genome_header = alignment_parser::read_and_verify_genome_header(&mut reader, &bam_path)?;
    let refnames: Vec<String> = genome_header
        .reference_sequences()
        .iter()
        .map(|(rseq, _)| rseq.to_string())
        .collect();

    // build the genome->transcriptome index and the transcriptome header/info.
    // genome-alignments (BAM) mode has no aligner index, so the rescue reference
    // comes from a FASTA (`--genome-fasta`) only.
    let rescue_db = projection::load_rescue_fasta(args)?;
    let use_fasta = rescue_db.is_some();
    let g2t = projection::load_g2t(&annotation, &refnames, rescue_db)?;
    let (txp_header, mut txps, txps_name) =
        projection::build_transcriptome_header_and_info(&g2t, args)?;
    let proj_config = projection::projection_config(args, use_fasta);

    let seqcol_digest = digest_utils::digest_from_header(&txp_header)?;
    let digest: NamedDigestVec = vec![("transcriptome_digest".to_string(), seqcol_digest)].into();
    let txp_header = output_header(txp_header, args)?;
    let txps_name = if args.gencode {
        names_of(&txp_header)
    } else {
        txps_name
    };

    bulk::quantify_genome_alignments_from_bam(
        &genome_header,
        &txp_header,
        &g2t,
        &proj_config,
        filter_opts,
        &mut reader,
        &mut txps,
        &txps_name,
        args,
        digest,
    )
}

/// Genome-read mode: spliced-align raw reads to the genome with the rammap
/// aligner, then project onto the transcripts in `--annotation` and quantify.
fn run_genome_reads(args: &mut Args, filter_opts: AlignmentFilters) -> anyhow::Result<()> {
    let annotation = args
        .annotation
        .clone()
        .expect("--annotation is required with --genome");
    let read_paths = args
        .reads
        .clone()
        .expect("--reads is required in genome read mode");

    // parse the annotation once; reused for both junction extraction and the
    // genome->transcriptome index.
    info!("loading annotation from {}", annotation.display());
    let transcripts = bramble_rs::annotation::load_transcripts(&annotation)?;
    info!("loaded {} transcripts from annotation", transcripts.len());

    let spearfish = args.mapper == Some(crate::prog_opts::MapperBackend::Spearfish);
    // Determine the splice-junction BED to bias spliced alignment toward
    // annotated junctions (rammap `load_junctions_bed`).
    // Prefer a user-supplied BED; otherwise derive a BED12 of transcript models
    // from the annotation (default on). Computed before the aligner is built so
    // it can be loaded into the index by the aligner builder. spearfish reads the
    // annotation itself, so nothing is derived or written for it.
    let junc_bed: Option<std::path::PathBuf> = if let Some(b) = args.junctions.clone() {
        Some(b)
    } else if args.ignore_annotation_junctions {
        info!("not using annotated splice junctions (--ignore-annotation-junctions)");
        None
    } else if spearfish {
        Some(annotation.clone())
    } else {
        let mut bed = args.output.clone().expect("output prefix required");
        let fname = format!(
            "{}.annot_junctions.bed",
            bed.file_name()
                .map(|f| f.to_string_lossy().into_owned())
                .unwrap_or_default()
        );
        bed.set_file_name(fname);
        let n = projection::write_annotation_junction_bed(&transcripts, &bed)?;
        info!(
            "derived {} spliced transcript models from the annotation for the splice-junction BED",
            n
        );
        Some(bed)
    };

    // build the spliced genome aligner (loading the junction BED into the index)
    // and obtain its reference (chromosome) names in target-id order (== the g2t
    // RefId order).
    // Rescue is on by default: source its reference from a FASTA (`--genome-fasta`,
    // or a FASTA `--genome`), else from the reference sequences resident in the
    // loaded genome index (`--genome` is a prebuilt rammap index). `--no-rescue` / no
    // available source => off.
    let (aligner, refnames, rescue_db) = if spearfish {
        let (m, refnames) =
            crate::util::aligner::get_spearfish_genome_mapper_from_args(args, junc_bed.as_deref())?;
        let db = projection::load_rescue_fasta(args)?;
        if db.is_none() && !args.no_rescue {
            info!(
                "soft-clip rescue is off: with the spearfish mapper and a prebuilt genome index it \
                 needs the genome's FASTA (--genome-fasta)"
            );
        }
        (
            crate::util::mapper::GenomeMapper::Spearfish(m),
            refnames,
            db,
        )
    } else {
        let (aligner, refnames) =
            crate::util::aligner::get_genome_aligner_from_args(args, junc_bed.as_deref())?;
        let db = match projection::load_rescue_fasta(args)? {
            Some(db) => Some(db),
            None if !args.no_rescue => crate::util::aligner::rescue_db_from_genome_index(&aligner),
            None => None,
        };
        (
            crate::util::mapper::GenomeMapper::Rammap(aligner),
            refnames,
            db,
        )
    };
    let use_fasta = rescue_db.is_some();
    let g2t = projection::build_g2t_from_transcripts(&transcripts, &refnames, rescue_db)?;
    let (txp_header, mut txps, txps_name) =
        projection::build_transcriptome_header_and_info(&g2t, args)?;
    let proj_config = projection::projection_config(args, use_fasta);

    let seqcol_digest = digest_utils::digest_from_header(&txp_header)?;
    let digest: NamedDigestVec = vec![("transcriptome_digest".to_string(), seqcol_digest)].into();
    let txp_header = output_header(txp_header, args)?;
    let txps_name = if args.gencode {
        names_of(&txp_header)
    } else {
        txps_name
    };

    bulk::quantify_genome_raw_reads(
        &txp_header,
        aligner,
        &g2t,
        &proj_config,
        filter_opts,
        &read_paths,
        &mut txps,
        &txps_name,
        args,
        digest,
    )
}

fn main() -> anyhow::Result<()> {
    util::write_function::record_start_time();
    let env_filter = EnvFilter::builder()
        .with_default_directive(LevelFilter::INFO.into())
        .from_env_lossy();
    let (filtered_layer, reload_handle) = tracing_subscriber::reload::Layer::new(env_filter);

    // set up the logging.  Here we will take the
    // logging level from the environment variable if
    // it is set.  Otherwise, we'll set the default
    tracing_subscriber::registry()
        // log level to INFO.
        .with(fmt::layer().with_writer(io::stderr))
        .with(filtered_layer)
        .init();

    let mut args = Args::parse();
    args.resolve_coverage_model()?;
    if args.resolve_mapper() {
        info!(
            "the index given is a rammap index: mapping with rammap (spearfish, the default \
             mapper, builds its own index; --mapper chooses explicitly)"
        );
    }
    // Parallel work outside the explicitly sized pools (reordering the alignment store,
    // normalizing coverage probabilities) uses at most the requested threads.
    rayon::ThreadPoolBuilder::new()
        .num_threads(args.threads.max(1))
        .build_global()?;

    // change the logging filter if the user specified quiet or
    // verbose.
    if args.quiet {
        reload_handle.modify(|filter| *filter = EnvFilter::new("WARN"))?;
    }
    if args.verbose {
        reload_handle.modify(|filter| *filter = EnvFilter::new("TRACE"))?;
    }

    // Apply an explicit DP scratch-cache cap if the user set one; otherwise the
    // rammap mapper uses its default (128 MB) or the RAMMAP_DP_CACHE_CAP_MB env var.
    if let Some(mb) = args.dp_cache_cap_mb {
        rammap::set_dp_cache_cap_mb(mb);
    }

    if args.mapper == Some(crate::prog_opts::MapperBackend::Spearfish) {
        if args.genome_alignments.is_some() {
            anyhow::bail!(
                "--mapper spearfish maps reads; it does not apply to --genome-alignments (a BAM file)"
            );
        }
        if args.only_index && args.index_out.is_none() {
            anyhow::bail!("--only-index needs --index-out, the path to write the index to");
        }
        // spearfish scores are scaled by SPEARFISH_SCORE_SCALE; a hit Δ below the best weighs
        // exp(-Δ / spearfish::SCORE_DENOM) in spearfish units.
        if args.score_prob_denom.is_none() && args.reads.is_some() && args.genome.is_none() {
            args.score_prob_denom = Some(crate::util::mapper::SPEARFISH_SCORE_DENOM);
        }
    } else if args.map_strand.is_some() {
        anyhow::bail!(
            "--map-strand needs --mapper spearfish (with rammap, --strand-filter keeps the \
             alignments of one orientation)"
        );
    } else if args.bump_alloc.is_some_and(|max_block| max_block > 0) {
        anyhow::bail!("--bump-alloc needs --mapper spearfish");
    } else if args.end_fit.is_some() || args.end_fit_tol.is_some() || args.end_fit_from.is_some() {
        anyhow::bail!("--end-fit, --end-fit-tol and --end-fit-from need --mapper spearfish");
    } else if args.orient_evidence.is_some() {
        anyhow::bail!("--orient-evidence needs --mapper spearfish");
    } else if args.t2g.is_some() || args.infer_genes {
        anyhow::bail!("--t2g and --infer-genes need --mapper spearfish");
    } else if args.max_intron.is_some() || args.sensitive || args.short_introns.is_some() {
        anyhow::bail!(
            "--max-intron, --sensitive and --short-introns are settings of the spearfish \
             mapper in genome read mode (--reads with --genome, without --mapper rammap)"
        );
    }
    if args.dp_cache_cap_mb.is_some()
        && args.mapper == Some(crate::prog_opts::MapperBackend::Spearfish)
    {
        tracing::warn!(
            "--dp-cache-cap-mb is a setting of the rammap mapper; it has no effect here"
        );
    }
    // The arenas are on by default where spearfish maps reads; `--bump-alloc=off` is no arenas.
    let arenas_asked_for = args.bump_alloc.is_some();
    let max_block = match args.bump_alloc {
        Some(max_block) => max_block,
        None if args.mapper == Some(crate::prog_opts::MapperBackend::Spearfish)
            && args.reads.is_some() =>
        {
            nudgy::DEFAULT_MAX_BLOCK
        }
        None => 0,
    };
    // Before the mapping threads start, so that each takes its arena with its first read.
    if max_block > 0 {
        if nudgy::enable_with(nudgy::Config::new().with_max_block(max_block)) {
            info!(
                "per-thread arenas serve allocations of up to {} bytes (--bump-alloc=off for none)",
                nudgy::stats().max_block
            );
        } else if arenas_asked_for {
            tracing::warn!("--bump-alloc: the arenas are not available here; mapping without them");
        }
    }

    // if we are just indexing, don't bother with anything else
    if args.only_index {
        let (header, _reader, _aligner, digest) =
            if args.mapper == Some(crate::prog_opts::MapperBackend::Spearfish) {
                get_aligner_from_args(&mut args)?
            } else {
                get_aligner_from_fastas(&mut args)?
            };
        info!(
            "indexing completed; index over {} references written to {}",
            header.reference_sequences().len(),
            &args.index_out.expect("nonempty").display()
        );
        info!(
            "reference digest = {}",
            serde_json::to_string_pretty(&digest.to_json())?
        );
        return Ok(());
    }

    // A RAD file given as --alignments: read its header first, since it can set options
    // (the score denominator).
    let rad_hdr = match args.alignments.clone() {
        Some(p) if rad_input::is_rad(&p)? => Some(rad_input::read_header(&p, &mut args)?),
        _ => None,
    };

    // if we are quantifying, handle this below
    let mut filter_opts = get_filter_opts(&args)?;

    if let Some(rad) = rad_hdr {
        let path = args.alignments.clone().expect("RAD input is --alignments");
        let header = rad_input::sam_header(&rad)?;
        let digest = digest_utils::digest_from_header(&header)?;
        let header = output_header(header, &args)?;
        let (mut txps, txps_name) = get_txp_info_from_header(&header, &args)?;
        rad_input::quantify(
            &path,
            &header,
            &rad,
            filter_opts,
            &mut txps,
            &txps_name,
            &args,
            vec![("rad_digest".to_string(), digest)].into(),
        )?;
        info!("oarfish completed successfully.");
        return Ok(());
    }

    // Genome-space modes: rather than quantifying against the input BAM/aligner
    // references directly, we project genomic alignments onto the transcripts in
    // `--annotation` (via bramble) and quantify those. These paths build the
    // transcriptome header / `TranscriptInfo` from the annotation, not from the
    // input header, so they are handled separately and return early.
    if args.genome_alignments.is_some() {
        run_genome_alignments(&args, filter_opts)?;
        info!("oarfish completed successfully.");
        return Ok(());
    } else if args.genome.is_some() {
        run_genome_reads(&mut args, filter_opts)?;
        info!("oarfish completed successfully.");
        return Ok(());
    }

    // `digest` is `None` for a BAM given as --alignments: its signature comes from
    // the header and is computed below, beside the parse on the bulk path.
    let (header, reader, aligner, digest) = if args.alignments.is_none() {
        let (header, reader, aligner, digest) = get_aligner_from_args(&mut args)?;
        (header, reader, aligner, Some(digest))
    } else {
        let alignments = args.alignments.clone().unwrap();
        let afile = File::open(&alignments)?;

        let decomp_threads = if args.single_cell {
            // we will overlap quantification with parsing, so don't try to use too many
            // parser threads, and adjust the worker threads accordingly.

            // is there a better heuristic than this?
            // <= 6 threads, use only 1 for decompression
            // 6-8 threads, use 2 for decompression
            // > 8 threads, use 3 for decompression
            match args.threads {
                1..=6 => 1,
                7 | 8 => 2,
                _ => 3,
            }
        } else {
            // try to use all but 1 thread, and assume we have at least 2.
            1.max(args.threads.saturating_sub(1))
        };

        let worker_count = NonZeroUsize::new(decomp_threads).expect("decompression threads >= 1");
        if args.single_cell {
            args.threads = 1.max(args.threads.saturating_sub(decomp_threads));
        }

        let decoder = bgzf::io::MultithreadedReader::with_worker_count(worker_count, afile);
        let mut reader = bam::io::Reader::from(decoder);
        // parse the header, and ensure that the reads were mapped with a known long-read
        // aligner (as far as we can tell).
        let header = alignment_parser::read_and_verify_header(&mut reader, &alignments)?;
        (header, Some(reader), None, None)
    };

    // Tail-neutral scores need the aligner's per-base match score: --tail-match-score if given
    // (0 = off), else what the aligner that produced the alignments implies.
    let tail_score = match args.tail_match_score {
        Some(s) => Some(s),
        None if args.alignments.is_some() => util::read_ends::match_score_from_header(&header),
        None => util::aligner::rammap_match_score(&args.seq_tech),
    };
    filter_opts.tail_neutral = tail_score
        .filter(|&s| s > 0)
        .map(|match_score| util::read_ends::TailNeutral { match_score });
    match filter_opts.tail_neutral {
        Some(tn) => info!(
            "tail-neutral alignment scores on (aligner match score {})",
            tn.match_score
        ),
        None => info!("tail-neutral alignment scores off"),
    }

    // where we'll write down the per-transcript information we need
    // to track.
    // A BAM file's signature is of its header as given, computed below.
    let given_header = (args.gencode && digest.is_none()).then(|| header.clone());
    let header = output_header(header, &args)?;
    let digest_header = given_header.as_ref().unwrap_or(&header);
    let (mut txps, txps_name) = get_txp_info_from_header(&header, &args)?;

    if args.single_cell {
        // TODO: do this better (quiet the EM during single-cell quant)
        reload_handle.modify(|filter| {
            *filter = if args.quiet {
                EnvFilter::new("WARN")
                    .add_directive("oarfish=warn".parse().unwrap())
                    .add_directive("oarfish::single_cell=warn".parse().unwrap())
            } else if args.verbose {
                EnvFilter::new("TRACE")
                    .add_directive("oarfish=info".parse().unwrap())
                    .add_directive("oarfish::single_cell=trace".parse().unwrap())
            } else {
                // be quiet about normal things in single-cell mode
                // e.g. EM iterations, and only print out info for
                // oarfish::single_cell events.
                EnvFilter::new("INFO")
                    .add_directive("oarfish=warn".parse().unwrap())
                    .add_directive("oarfish::single_cell=info".parse().unwrap())
            }
        })?;

        let digest = match digest {
            Some(d) => d,
            None => vec![(
                "bam_digest".to_string(),
                digest_utils::digest_from_header(digest_header)?,
            )]
            .into(),
        };
        single_cell::quantify_single_cell_from_collated_bam(
            &header,
            &filter_opts,
            &mut reader.unwrap(),
            &mut txps,
            &args,
            digest,
        )?;
    } else if args.alignments.is_some() {
        // The signature is needed only for meta_info.json: compute it on a scoped
        // thread while the alignments are parsed and quantified.
        std::thread::scope(|scope| {
            let digest = match digest {
                Some(d) => d.into(),
                None => digest_utils::DeferredDigest::spawn_from_header(
                    scope,
                    digest_header,
                    "bam_digest",
                ),
            };
            bulk::quantify_bulk_alignments_from_bam(
                &header,
                filter_opts,
                reader.unwrap(),
                &mut txps,
                &txps_name,
                &args,
                digest,
            )
        })?;
    } else {
        bulk::quantify_bulk_alignments_raw_reads(
            &header,
            aligner.expect("need valid alinger to align reads"),
            filter_opts,
            &args.reads.clone().expect("expected read file(s)"),
            &mut txps,
            &txps_name,
            &args,
            digest.expect("read-based mode computes the reference digest"),
        )?;
    }

    info!("oarfish completed successfully.");
    Ok(())
}
