#!/usr/bin/env python3
"""
shufflonfinder: Annotate shufflon structures in bacterial genomes.

Searches proteins against a library of shufflon-associated HMM profiles,
extracts flanking DNA (±5 kb by default) around each hit, detects inverted
repeats in those flanking regions (via EMBOSS einverted), and merges all
annotations into Prokka GFF files with windowed output.

Usage:
    # From raw genome FASTAs (runs Prokka first):
    shufflonfinder --input-fasta genomes/ --outdir results/

    # From a single FASTA:
    shufflonfinder --input-fasta genome.fna --outdir results/

    # From pre-annotated samples (skip Prokka):
    shufflonfinder --sample-sheet samples.tsv --outdir results/

    # Custom HMM directory and flanking distance:
    shufflonfinder --input-fasta genomes/ --hmm-dir my_hmms/ --flank-bp 10000 --outdir results/
"""

import argparse
import atexit
import importlib.resources
import logging
import os
import shutil
import sys
import tempfile
from collections import defaultdict

import pandas as pd

from .utils import setup_logging, ensure_dir, check_tool
from .sample_sheet import (
    Sample,
    load_sample_sheet,
    samples_from_fasta_dir,
    samples_from_single_fasta,
)
from .step_prokka import run_prokka
from .step_hmmsearch import (
    prepare_hmm_profiles,
    run_hmmsearch_all_profiles,
    combine_and_filter_hmmsearch,
)
from .step_flanking import (
    extract_flanking_regions,
    flanking_regions_to_tsv,
    parse_fasta_file,
    parse_fasta_from_gff,
)
from .step_phava import (
    detect_inverted_repeats,
    combine_ir_tables,
    filter_ir_table,
    filter_irs_in_hmm_hits,
    filter_shufflon_candidates,
    refine_sfx_sites,
)
from .step_gff import (
    hmm_hits_to_gff,
    ir_to_gff,
    merge_gff_into_prokka,
    extract_shufflon_windows,
    shufflon_windows_to_tsv,
)
from .step_clinker import generate_shufflon_plots
from .step_kofamscan import run_ir_cds_kofamscan

logger = logging.getLogger("shufflonfinder")


def _bundled_hmm_dir() -> str:
    """Return the path to the bundled hmms/ directory inside the package."""
    try:
        # Python 3.9+
        ref = importlib.resources.files("shufflonfinder") / "hmms"
        return str(ref)
    except AttributeError:
        # Fallback for older Python
        return os.path.join(os.path.dirname(__file__), "hmms")


def parse_args(argv=None):
    p = argparse.ArgumentParser(
        prog="shufflonfinder",
        description="Annotate shufflon structures in bacterial genomes.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )

    # Input (mutually exclusive)
    inp = p.add_mutually_exclusive_group(required=True)
    inp.add_argument(
        "--input-fasta",
        help="Path to a genome FASTA file or a directory of FASTA files. "
             "Prokka will be run on these to produce .faa and .gff outputs.",
    )
    inp.add_argument(
        "--sample-sheet",
        help="TSV file with columns: sample_id, fna_path, faa_path, gff_path. "
             "Use this when Prokka has already been run externally.",
    )

    # Required
    p.add_argument(
        "--outdir",
        required=True,
        help="Output directory for all pipeline results.",
    )

    # Optional
    p.add_argument(
        "--hmm-dir",
        default=None,
        help="Directory containing .hmm or .hmm.gz profile files "
             "(default: bundled profiles shipped with shufflonfinder).",
    )
    p.add_argument("--cpus", type=int, default=4, help="Threads per tool invocation (default: 4).")
    p.add_argument(
        "--bitscore", type=float, default=25.0,
        help="Minimum bitscore for HMM hits (default: 25.0).",
    )
    p.add_argument(
        "--flank-bp", type=int, default=5000,
        help="Base pairs of flanking DNA to extract on each side of an HMM "
             "hit protein for inverted repeat detection (default: 5000).",
    )
    p.add_argument(
        "--window-size", type=int, default=3000,
        help="Window size (bp) for clustering nearby IRs (default: 3000).",
    )
    p.add_argument(
        "--min-ir-arm-length", type=int, default=13,
        help="Minimum IR arm length in bp to keep. Shufflon sfx "
             "recognition sites are typically 19 bp, but einverted may "
             "report shorter partial alignments for genuine sites "
             "(default: 13).",
    )
    p.add_argument(
        "--max-ir-arm-length", type=int, default=35,
        help="Maximum IR arm length in bp to keep. Shufflon sfx recognition "
             "sites are typically 19 bp; longer arms usually come from "
             "transposon or IS-element IRs, or from einverted extending "
             "across two abutting sites (default: 35).",
    )
    p.add_argument(
        "--min-ir-identity", type=float, default=85.0,
        help="Minimum percent identity between IR arms to keep. "
             "Within-type sfx pairs are near-perfect reverse "
             "complements (≥95%%), but cross-type pairs and "
             "divergent recognition sites may be lower; 85%% "
             "retains genuine sites while excluding most noise "
             "(default: 85.0).",
    )
    p.add_argument(
        "--min-ir-pairs", type=int, default=2,
        help="Minimum number of IR pairs per cluster to seed a shufflon "
             "candidate. Two pairs sharing a core motif are enough to "
             "call recognition sites; the shufflon-like call itself "
             "requires --min-sites recognition sites (default: 2).",
    )
    p.add_argument(
        "--min-sites", type=int, default=3,
        help="Minimum number of recognition sites sharing a conserved "
             "core for a cluster to be classified as shufflon-like "
             "(default: 3).",
    )
    p.add_argument(
        "--min-core-length", type=int, default=10,
        help="Minimum length (bp) of the conserved core motif shared by "
             "IR pairs in a cluster (default: 10).",
    )
    p.add_argument(
        "--cluster-distance", type=int, default=1000,
        help="Maximum gap (bp) between adjacent IR pairs for chaining "
             "into one cluster during shufflon candidate filtering. "
             "Tighter than --window-size to isolate the dense shufflon "
             "core from neighboring transposon or IS-element repeats "
             "(default: 1000).",
    )
    p.add_argument(
        "--min-ir-density", type=float, default=1.0,
        help="Minimum IR pairs per kilobase within a cluster to qualify "
             "as a shufflon candidate. einverted typically detects 3-5 "
             "of the pairwise sfx combinations in a shufflon spanning "
             "~2 kb, giving densities of 1.5-2.5 pairs/kb (default: 1.0).",
    )
    p.add_argument(
        "--skip-prokka", action="store_true",
        help="Skip Prokka for FASTA inputs. For each input FASTA "
             "<name>.<ext>, files <name>.faa and <name>.gff must exist in "
             "the same directory.",
    )
    p.add_argument(
        "--ko-profiles-dir",
        default=None,
        help="Path to the KOfamscan profile directory (must contain "
             "profiles/ and ko_list). When provided, KOfamscan is run "
             "on the IR-overlapping CDS identified in shufflon-like and "
             "inverton-like windows to assign KO accessions.",
    )
    p.add_argument(
        "-v", "--verbose", action="count", default=0,
        help="Print debug messages (default log level is INFO).",
    )
    p.add_argument(
        "-q", "--quiet", action="store_true",
        help="Suppress all output except errors.",
    )

    return p.parse_args(argv)


def resolve_samples(args) -> list[Sample]:
    """Build the sample list from CLI arguments."""
    if args.sample_sheet:
        return load_sample_sheet(args.sample_sheet)

    path = args.input_fasta
    if os.path.isdir(path):
        samples = samples_from_fasta_dir(path)
    elif os.path.isfile(path):
        samples = samples_from_single_fasta(path)
    else:
        logger.error("Input path does not exist: %s", path)
        sys.exit(1)

    if not samples:
        logger.error(
            "No FASTA files (.fasta, .fa, .fna, optionally .gz) found in %s", path,
        )
        sys.exit(1)

    if args.skip_prokka:
        # Pre-computed annotation must sit next to each FASTA.
        missing = []
        for sample in samples:
            stem = os.path.join(os.path.dirname(sample.fna_path), sample.sample_id)
            faa, gff = stem + ".faa", stem + ".gff"
            if os.path.isfile(faa) and os.path.isfile(gff):
                sample.faa_path, sample.gff_path = faa, gff
                sample.needs_prokka = False
            else:
                missing.append(f"{faa} / {gff}")
        if missing:
            logger.error(
                "--skip-prokka requires <name>.faa and <name>.gff next to each "
                "input FASTA. Missing: %s", "; ".join(missing),
            )
            sys.exit(1)

    return samples


def main(argv=None):
    args = parse_args(argv)
    verbosity = 0 if args.quiet else min(2, 1 + args.verbose)
    setup_logging(verbosity)

    # Resolve HMM directory: user-supplied or bundled
    hmm_dir = args.hmm_dir if args.hmm_dir else _bundled_hmm_dir()

    outdir = ensure_dir(args.outdir)
    logger.info("Output directory: %s", outdir)

    # ---- Check external tools ----
    required_tools = ["hmmsearch", "einverted"]
    if not args.sample_sheet and not args.skip_prokka:
        required_tools.append("prokka")

    if args.ko_profiles_dir:
        required_tools.append("exec_annotation")

    for tool in required_tools:
        check_tool(tool)

    # ==================================================================
    # Step 0: Resolve samples
    # ==================================================================
    logger.info("=" * 60)
    logger.info("STEP 0: Loading samples")
    logger.info("=" * 60)
    samples = resolve_samples(args)
    logger.info("Loaded %d sample(s)", len(samples))

    seen_ids: set[str] = set()
    for sample in samples:
        if sample.sample_id in seen_ids:
            logger.error(
                "Duplicate sample ID '%s' (e.g. x.fa and x.fasta in one "
                "directory). Sample IDs must be unique.", sample.sample_id,
            )
            sys.exit(1)
        seen_ids.add(sample.sample_id)

    # ---- Per-sample directory trees ----
    # Structure: outdir/<sample_id>/01_prokka/, 02_hmmsearch/, …, 07_shufflon_windows/
    # Shared resources (HMM profiles) stay at outdir level.
    def sample_dirs(sample_id: str) -> dict[str, str]:
        root = ensure_dir(os.path.join(outdir, sample_id))
        win_root = os.path.join(root, "07_shufflon_windows")
        return {
            "root":         root,
            "prokka":       ensure_dir(os.path.join(root, "01_prokka")),
            "hmm":          ensure_dir(os.path.join(root, "02_hmmsearch")),
            "hmm_results":  ensure_dir(os.path.join(root, "02_hmmsearch", "results")),
            "flanking":     ensure_dir(os.path.join(root, "03_flanking")),
            "ir":           ensure_dir(os.path.join(root, "04_inverted_repeats")),
            "shufflon":     ensure_dir(os.path.join(root, "05_shufflon_filter")),
            "gff_hmm":      ensure_dir(os.path.join(root, "06_gff", "hmm_hits")),
            "gff_ir":       ensure_dir(os.path.join(root, "06_gff", "ir")),
            "gff_merged":   ensure_dir(os.path.join(root, "06_gff", "merged")),
            "windows":      ensure_dir(win_root),
            "shufflon_gffs":  ensure_dir(os.path.join(win_root, "shufflon_like", "gffs")),
            "shufflon_plots": ensure_dir(os.path.join(win_root, "shufflon_like", "plots")),
            "inverton_gffs":  ensure_dir(os.path.join(win_root, "inverton_like", "gffs")),
            "inverton_plots": ensure_dir(os.path.join(win_root, "inverton_like", "plots")),
        }

    # Build dirs for each sample up front
    sdirs = {s.sample_id: sample_dirs(s.sample_id) for s in samples}

    # A failure of an external tool on one sample must not discard the
    # other samples of a batch: the sample is recorded and dropped.
    failed: dict[str, str] = {}

    def mark_failed(sample_id: str, stage: str, exc) -> None:
        reason = f"{stage}: {type(exc).__name__ if isinstance(exc, Exception) else 'error'}: {exc}"
        failed[sample_id] = " ".join(reason.split())[:500]
        logger.error("Sample %s failed and is skipped (%s)", sample_id, failed[sample_id])

    # ==================================================================
    # Step 1: Prokka (if needed)
    # ==================================================================
    prokka_needed = [s for s in samples if s.needs_prokka and not args.skip_prokka]
    if prokka_needed:
        logger.info("=" * 60)
        logger.info("STEP 1: Running Prokka on %d sample(s)", len(prokka_needed))
        logger.info("=" * 60)
        for sample in prokka_needed:
            try:
                run_prokka(sample, sdirs[sample.sample_id]["prokka"], cpus=args.cpus)
            except Exception as exc:  # noqa: BLE001 - keep the batch going
                mark_failed(sample.sample_id, "prokka", exc)
        samples = [s for s in samples if s.sample_id not in failed]
    else:
        logger.info("STEP 1: Prokka — skipped (all samples pre-annotated)")

    # Validate all samples have required paths
    for s in samples:
        try:
            s.validate()
            if not s.faa_path or not s.gff_path:
                raise FileNotFoundError("no protein FASTA / GFF annotation")
        except Exception as exc:  # noqa: BLE001
            mark_failed(s.sample_id, "input", exc)
    samples = [s for s in samples if s.sample_id not in failed]

    # Contig sequences per sample.  Keyed by sample first: contig names
    # are not unique across samples.  Falls back to the nucleotide FASTA
    # when the GFF carries no ##FASTA section.
    sample_sequences: dict[str, dict[str, str]] = {}
    for s in samples:
        seqs = parse_fasta_from_gff(s.gff_path)
        if not seqs and s.fna_path and os.path.isfile(s.fna_path):
            seqs = parse_fasta_file(s.fna_path)
        if not seqs:
            mark_failed(
                s.sample_id, "input",
                "no contig sequences: the GFF has no ##FASTA section and no "
                "nucleotide FASTA is available",
            )
            continue
        sample_sequences[s.sample_id] = seqs
    samples = [s for s in samples if s.sample_id not in failed]

    # ==================================================================
    # Step 2: Prepare HMM profiles + hmmsearch all profiles x all samples
    # ==================================================================
    logger.info("=" * 60)
    logger.info("STEP 2: HMM search (all profiles)")
    logger.info("=" * 60)

    # Prepared profiles go into a temp directory (cleaned up on exit)
    _hmm_tmpdir = tempfile.mkdtemp(prefix="shufflonfinder_hmm_")
    atexit.register(shutil.rmtree, _hmm_tmpdir, ignore_errors=True)
    profiles = prepare_hmm_profiles(hmm_dir, _hmm_tmpdir)
    logger.info("Searching %d HMM profiles against %d samples", len(profiles), len(samples))

    all_tblout_files = []
    for sample in samples:
        sd = sdirs[sample.sample_id]
        try:
            tblouts = run_hmmsearch_all_profiles(
                sample, profiles, sd["hmm_results"], cpus=args.cpus
            )
        except Exception as exc:  # noqa: BLE001
            mark_failed(sample.sample_id, "hmmsearch", exc)
            continue
        for t in tblouts:
            all_tblout_files.append((t, sample.sample_id))
    samples = [s for s in samples if s.sample_id not in failed]

    # Per-sample combined hits
    hmm_hits_dfs = []
    for sample in samples:
        sd = sdirs[sample.sample_id]
        sample_tblouts = [(t, sid) for t, sid in all_tblout_files if sid == sample.sample_id]
        if sample_tblouts:
            hits_path = os.path.join(sd["hmm"], "hmm_hits.tsv")
            df = combine_and_filter_hmmsearch(
                sample_tblouts, hits_path, bitscore_threshold=args.bitscore
            )
            hmm_hits_dfs.append(df)

    hmm_hits_df = pd.concat(hmm_hits_dfs, ignore_index=True) if hmm_hits_dfs else pd.DataFrame()

    # ==================================================================
    # Step 3: Extract flanking DNA around each HMM hit
    # ==================================================================
    logger.info("=" * 60)
    logger.info("STEP 3: Extracting ±%d bp flanking DNA around HMM hits", args.flank_bp)
    logger.info("=" * 60)

    all_flanking_regions = []  # (sample, fasta_path, regions)
    all_flanking_flat = []

    for sample in samples:
        sd = sdirs[sample.sample_id]
        sample_hits = hmm_hits_df[hmm_hits_df["genome"] == sample.sample_id] if not hmm_hits_df.empty else hmm_hits_df
        try:
            fasta_path, regions = extract_flanking_regions(
                sample, sample_hits, sd["flanking"], flank_bp=args.flank_bp
            )
        except Exception as exc:  # noqa: BLE001
            mark_failed(sample.sample_id, "flanking", exc)
            continue
        all_flanking_regions.append((sample, fasta_path, regions))
        all_flanking_flat.extend(regions)
        if regions:
            flanking_tsv = os.path.join(sd["flanking"], "flanking_regions.tsv")
            flanking_regions_to_tsv(regions, flanking_tsv)

    # ==================================================================
    # Step 4: Inverted repeat detection (einverted) on flanking regions
    # ==================================================================
    logger.info("=" * 60)
    logger.info("STEP 4: Inverted repeat detection (flanking regions)")
    logger.info("=" * 60)

    ir_dfs = []
    for sample, fasta_path, regions in all_flanking_regions:
        if not regions:
            continue
        sd = sdirs[sample.sample_id]
        try:
            ir_dir = detect_inverted_repeats(
                sample, fasta_path, sd["ir"], cpus=args.cpus,
            )
            # Combine IR tables per sample (remapped to genome coords)
            combined_path = os.path.join(sd["ir"], "IRs_remapped.tsv")
            df = combine_ir_tables([(ir_dir, sample.sample_id, regions)], combined_path)
        except Exception as exc:  # noqa: BLE001
            mark_failed(sample.sample_id, "inverted_repeats", exc)
            continue
        if not df.empty:
            ir_dfs.append(df)
    samples = [s for s in samples if s.sample_id not in failed]
    all_flanking_flat = [r for r in all_flanking_flat if r.sample_id not in failed]
    ir_df = pd.concat(ir_dfs, ignore_index=True) if ir_dfs else pd.DataFrame()

    # Apply IR quality filters (arm length / identity).
    # Pairs whose arms exceed --max-ir-arm-length are not reported, but
    # pairs up to three times that length are kept as "seed-only": an
    # arm spanning two abutting recognition sites (2 x site + junction)
    # still carries the core motif and can seed a candidate cluster.
    if not ir_df.empty:
        ir_df = filter_ir_table(
            ir_df,
            min_arm_length=args.min_ir_arm_length,
            max_arm_length=0,
            min_identity=args.min_ir_identity,
        )
    if not ir_df.empty:
        longest_arm = pd.concat(
            [ir_df["LeftIRStop"] - ir_df["LeftIRStart"],
             ir_df["RightIRStop"] - ir_df["RightIRStart"]], axis=1,
        ).max(axis=1)
        if args.max_ir_arm_length > 0:
            ir_df = ir_df.loc[longest_arm <= 3 * args.max_ir_arm_length].copy()
            ir_df["seed_only"] = (longest_arm > args.max_ir_arm_length).loc[ir_df.index]
        else:
            ir_df = ir_df.copy()
            ir_df["seed_only"] = False
        n_seed = int(ir_df["seed_only"].sum())
        logger.info(
            "Arm-length filter (<= %d bp): %d IRs reportable, %d long-arm IRs "
            "kept as cluster seeds only",
            args.max_ir_arm_length, len(ir_df) - n_seed, n_seed,
        )
        # Write filtered (reportable) table per sample
        reportable = ir_df.loc[~ir_df["seed_only"]].drop(columns=["seed_only"])
        for sample_id, group in reportable.groupby("sample_id"):
            filtered_path = os.path.join(sdirs[sample_id]["ir"], "IRs_filtered.tsv")
            group.to_csv(filtered_path, sep="\t", index=False)
        logger.info("Filtered IR table: %d records", len(reportable))

    # Remove IRs whose arms fall inside a recombinase CDS
    if not ir_df.empty:
        ir_df = filter_irs_in_hmm_hits(ir_df, all_flanking_flat)

    # ==================================================================
    # Step 5: Shufflon candidate filtering (density + core motif)
    # ==================================================================
    logger.info("=" * 60)
    logger.info("STEP 5: Shufflon candidate filtering")
    logger.info("=" * 60)

    # Keep a copy of all quality-filtered IRs before the shufflon
    # candidate filter.  IRs that don't pass are still candidates for
    # inverton-like classification in step 7.
    if not ir_df.empty and "seed_only" in ir_df.columns:
        quality_ir_df = ir_df.loc[~ir_df["seed_only"]].drop(columns=["seed_only"]).copy()
    else:
        quality_ir_df = ir_df.copy() if not ir_df.empty else ir_df

    ir_df = filter_shufflon_candidates(
        ir_df,
        samples,
        cluster_distance=args.cluster_distance,
        min_ir_pairs=args.min_ir_pairs,
        min_ir_density=args.min_ir_density,
        window_size=args.window_size,
    )

    # Spans of the candidate clusters (before motif refinement removes
    # extended pairs), used below to keep discarded pairs of a cluster
    # from re-appearing as separate inverton candidates.
    cluster_spans: dict[tuple[str, str], list[tuple[int, int]]] = defaultdict(list)
    if not ir_df.empty and "cluster_id" in ir_df.columns:
        for _cid, grp in ir_df.groupby("cluster_id"):
            key = (grp["sample_id"].iloc[0], grp["IR_Chr"].iloc[0])
            cluster_spans[key].append((
                int(grp[["LeftIRStart", "RightIRStart"]].min().min()),
                int(grp[["LeftIRStop", "RightIRStop"]].max().max()),
            ))

    # Motif-based refinement: recognition sites from the conserved core
    ir_df, sites_df = refine_sfx_sites(
        ir_df, sample_sequences, min_core=args.min_core_length,
    )

    # Write candidate IRs and recognition sites per sample
    if not ir_df.empty:
        for sample_id, group in ir_df.groupby("sample_id"):
            cand_path = os.path.join(sdirs[sample_id]["shufflon"], "IRs_shufflon_candidates.tsv")
            group.to_csv(cand_path, sep="\t", index=False)
    if not sites_df.empty:
        for sample_id, group in sites_df.groupby("sample_id"):
            sites_path = os.path.join(sdirs[sample_id]["shufflon"], "recognition_sites.tsv")
            group.to_csv(sites_path, sep="\t", index=False)
    logger.info("Shufflon candidate IRs: %d records", len(ir_df))
    logger.info("Recognition sites: %d records", len(sites_df))

    # Inverton candidates: quality-filtered IRs NOT in candidate clusters.
    # These lack a cluster_id in the GFF, so extract_shufflon_windows
    # will group them by proximity and apply inverton-specific criteria.
    # Pairs that were dropped from a candidate cluster (nested or
    # extended pairs) lie inside that cluster's span and are excluded, so
    # that one locus is not reported twice.
    shufflon_ir_df = ir_df
    if quality_ir_df.empty:
        inverton_ir_df = pd.DataFrame()
    else:
        shufflon_keys = set()
        if not shufflon_ir_df.empty:
            shufflon_keys = set(zip(
                shufflon_ir_df["sample_id"],
                shufflon_ir_df["IR_Chr"],
                shufflon_ir_df["LeftIRStart"],
                shufflon_ir_df["RightIRStart"],
            ))

        def _is_inverton_candidate(row) -> bool:
            key = (row["sample_id"], row["IR_Chr"], row["LeftIRStart"], row["RightIRStart"])
            if key in shufflon_keys:
                return False
            lo, hi = int(row["LeftIRStart"]), int(row["RightIRStop"])
            for c_lo, c_hi in cluster_spans.get((row["sample_id"], row["IR_Chr"]), []):
                if lo >= c_lo and hi <= c_hi:
                    return False
            return True

        inverton_mask = quality_ir_df.apply(_is_inverton_candidate, axis=1)
        inverton_ir_df = quality_ir_df[inverton_mask].copy()

    logger.info("Inverton candidate IRs: %d records", len(inverton_ir_df))

    # Combined IR DataFrame for GFF generation (candidate-cluster IRs
    # carry cluster_id; the others do not -- this distinction drives the
    # grouping logic in extract_shufflon_windows).
    frames = [df for df in (shufflon_ir_df, inverton_ir_df) if not df.empty]
    combined_ir_df = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()

    # ==================================================================
    # Step 6: Generate and merge GFF files
    # ==================================================================
    logger.info("=" * 60)
    logger.info("STEP 6: GFF generation and merging")
    logger.info("=" * 60)

    for sample in samples:
        sd = sdirs[sample.sample_id]

        # HMM hit GFF
        sample_hits = hmm_hits_df[hmm_hits_df["genome"] == sample.sample_id] if not hmm_hits_df.empty else hmm_hits_df
        hmm_gff_map = hmm_hits_to_gff(sample_hits, [sample], sd["gff_hmm"])

        # IR GFF (both shufflon + inverton candidates)
        sample_irs = combined_ir_df[combined_ir_df["sample_id"] == sample.sample_id] if not combined_ir_df.empty else combined_ir_df
        sample_sites = sites_df[sites_df["sample_id"] == sample.sample_id] if not sites_df.empty else sites_df
        ir_gff_map = ir_to_gff(sample_irs, sd["gff_ir"], sites_df=sample_sites)

        # Merge into Prokka GFF
        extra_gffs = []
        if sample.sample_id in hmm_gff_map:
            extra_gffs.append(hmm_gff_map[sample.sample_id])
        if sample.sample_id in ir_gff_map:
            extra_gffs.append(ir_gff_map[sample.sample_id])

        merged_path = os.path.join(sd["gff_merged"], f"{sample.sample_id}.gff")
        merge_gff_into_prokka(
            sample.gff_path, extra_gffs, merged_path,
            fallback_sequences=sample_sequences[sample.sample_id],
        )

    # ==================================================================
    # Step 7: Extract shufflon windows
    # ==================================================================
    logger.info("=" * 60)
    logger.info("STEP 7: Extracting shufflon windows")
    logger.info("=" * 60)

    all_shufflon_windows = []
    all_inverton_windows = []
    for sample in samples:
        sd = sdirs[sample.sample_id]
        merged_gff = os.path.join(sd["gff_merged"], f"{sample.sample_id}.gff")
        if not os.path.isfile(merged_gff):
            logger.warning("No merged GFF for %s, skipping window extraction", sample.sample_id)
            continue

        shuf_wins, inv_wins = extract_shufflon_windows(
            merged_gff,
            sd["shufflon_gffs"],
            sd["inverton_gffs"],
            sample_id=sample.sample_id,
            window_size=args.window_size,
            min_sites=args.min_sites,
        )
        all_shufflon_windows.extend(shuf_wins)
        all_inverton_windows.extend(inv_wins)

        # Summary per sample
        if shuf_wins:
            shufflon_windows_to_tsv(
                shuf_wins,
                os.path.join(sd["windows"], "shufflon_like_summary.tsv"),
                contig_names=sample.contig_names,
            )
        if inv_wins:
            shufflon_windows_to_tsv(
                inv_wins,
                os.path.join(sd["windows"], "inverton_like_summary.tsv"),
                contig_names=sample.contig_names,
            )

    # ==================================================================
    # Step 8: Generate shufflon plots
    # ==================================================================
    logger.info("=" * 60)
    logger.info("STEP 8: Generating shufflon plots")
    logger.info("=" * 60)

    total_plots = 0
    for sample in samples:
        sd = sdirs[sample.sample_id]
        plot_files = generate_shufflon_plots(sd["shufflon_gffs"], sd["shufflon_plots"])
        plot_files += generate_shufflon_plots(sd["inverton_gffs"], sd["inverton_plots"])
        total_plots += len(plot_files)
    logger.info("Generated %d plot file(s)", total_plots)

    # ==================================================================
    # Step 9: KOfamscan on IR-overlapping CDS (optional)
    # ==================================================================
    ko_enabled = bool(args.ko_profiles_dir)

    if ko_enabled:
        logger.info("=" * 60)
        logger.info("STEP 9: KOfamscan on IR-overlapping CDS")
        logger.info("=" * 60)

        # Build per-sample window lists
        sample_shufflon_wins: dict[str, list] = defaultdict(list)
        sample_inverton_wins: dict[str, list] = defaultdict(list)
        for win in all_shufflon_windows:
            sample_shufflon_wins[win.sample_id].append(win)
        for win in all_inverton_windows:
            sample_inverton_wins[win.sample_id].append(win)

        for sample in samples:
            sid = sample.sample_id
            sd = sdirs[sid]
            s_wins = sample_shufflon_wins.get(sid, [])
            i_wins = sample_inverton_wins.get(sid, [])

            if not s_wins and not i_wins:
                logger.info("No windows for %s, skipping IR-CDS KOfamscan", sid)
                continue

            try:
                run_ir_cds_kofamscan(
                    sid,
                    sample.faa_path,
                    s_wins,
                    i_wins,
                    args.ko_profiles_dir,
                    sd["windows"],
                    cpus=args.cpus,
                )
            except Exception as exc:  # noqa: BLE001
                mark_failed(sid, "kofamscan", exc)
    else:
        logger.info("STEP 9: KOfamscan — skipped (no --ko-profiles-dir)")

    # ==================================================================
    # Summary
    # ==================================================================
    logger.info("=" * 60)
    logger.info("PIPELINE COMPLETE")
    logger.info("=" * 60)
    logger.info("Samples processed:     %d", len(samples))
    logger.info("HMM profiles searched: %d", len(profiles))
    logger.info("HMM hits (filtered):   %d", len(hmm_hits_df))
    logger.info("Flanking regions:      %d", len(all_flanking_flat))
    logger.info("Shufflon candidate IRs:%d", len(shufflon_ir_df))
    logger.info("Recognition sites:     %d", len(sites_df))
    logger.info("Inverton candidate IRs:%d", len(inverton_ir_df))
    logger.info("Shufflon-like windows: %d", len(all_shufflon_windows))
    logger.info("Inverton-like windows: %d", len(all_inverton_windows))
    logger.info("Results in:            %s", outdir)

    if failed:
        failed_path = os.path.join(outdir, "failed_samples.tsv")
        with open(failed_path, "w") as fh:
            fh.write("sample_id\treason\n")
            for sample_id, reason in failed.items():
                fh.write(f"{sample_id}\t{reason}\n")
        logger.error(
            "%d sample(s) failed and were skipped; see %s",
            len(failed), failed_path,
        )

    # Clean up temporary HMM profile directory
    shutil.rmtree(_hmm_tmpdir, ignore_errors=True)

    if failed:
        sys.exit(2)


if __name__ == "__main__":
    main()
