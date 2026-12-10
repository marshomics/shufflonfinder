"""Steps 4-5: inverted repeats (EMBOSS einverted) and recognition sites.

Runs einverted at two sensitivity thresholds (51 and 75) on the flanking
regions, merges the results with coordinate-based deduplication
(preserving distinct pairs in dense clusters), extracts arm sequences and
computes percent identity.  Dense clusters of IR pairs are then examined
for a conserved core motif shared by the arms of several pairs; every
occurrence of that core in the cluster region is reported as a
strand-aware recognition site.

Coordinate convention used throughout this module (and in every IR / site
table written by the pipeline): 0-based start, exclusive end (Python
slice semantics).  Conversion to 1-based inclusive GFF coordinates
happens only when GFF files are written (see ``step_gff``).
"""

import logging
import os
import re
import statistics
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass

import pandas as pd

from .sample_sheet import Sample
from .step_flanking import FlankingRegion, parse_fasta_file
from .utils import ensure_dir, run_cmd

logger = logging.getLogger("shufflonfinder")

# Tolerance (bp) for considering two IR pairs as the same detection
_COORD_DEDUP_TOLERANCE = 3


# ---------------------------------------------------------------------------
# Data model
# ---------------------------------------------------------------------------

@dataclass
class InvertedRepeat:
    """One pair of inverted repeat arms detected by einverted.

    Coordinate convention: half-open intervals (0-based start, exclusive end).
    This matches Python slice semantics, so ``seq[left_start:left_stop]``
    yields the left arm sequence directly.

    einverted outputs 1-based inclusive coordinates.  The parser converts
    them: start is decremented by 1 (to 0-based), stop is kept as-is
    (1-based inclusive == 0-based exclusive for the same position).
    """
    chrom: str
    left_start: int   # 0-based inclusive
    left_stop: int     # 0-based exclusive (== 1-based inclusive)
    right_start: int   # 0-based inclusive
    right_stop: int    # 0-based exclusive (== 1-based inclusive)
    left_seq: str = ""
    right_seq: str = ""
    middle_seq: str = ""
    percent_identity: float = 0.0


# ---------------------------------------------------------------------------
# Running einverted
# ---------------------------------------------------------------------------

def _run_einverted(
    fasta_path: str,
    out_dir: str,
    threshold: int,
    match: int,
    mismatch: int,
) -> tuple[str, str]:
    """Run EMBOSS einverted with given parameters.

    Returns (outfile_path, outseq_path).
    """
    ensure_dir(out_dir)
    outfile = os.path.join(out_dir, f"einverted.{threshold}.outfile")
    outseq = os.path.join(out_dir, f"einverted.{threshold}.outseq")

    cmd = [
        "einverted",
        "-maxrepeat", "750",
        "-gap", "100",
        "-threshold", str(threshold),
        "-match", str(match),
        "-mismatch", str(mismatch),
        "-outfile", outfile,
        "-outseq", outseq,
        "-sequence", fasta_path,
    ]
    run_cmd(cmd, description=f"einverted (threshold={threshold})")
    return outfile, outseq


def run_einverted_dual(
    fasta_path: str,
    out_dir: str,
    cpus: int = 4,
) -> tuple[str, str]:
    """Run einverted at two thresholds (51 and 75) in parallel.

    Returns (outfile_51, outfile_75).
    """
    intermediate = ensure_dir(os.path.join(out_dir, "intermediate"))

    def _run51():
        return _run_einverted(fasta_path, intermediate, 51, match=5, mismatch=-9)

    def _run75():
        return _run_einverted(fasta_path, intermediate, 75, match=5, mismatch=-15)

    with ThreadPoolExecutor(max_workers=min(2, cpus)) as pool:
        f51 = pool.submit(_run51)
        f75 = pool.submit(_run75)
        outfile_51 = f51.result()[0]
        outfile_75 = f75.result()[0]

    return outfile_51, outfile_75


# ---------------------------------------------------------------------------
# Parsing einverted output
# ---------------------------------------------------------------------------

_EINVERTED_HEADER_RE = re.compile(r"^(?P<chrom>.+?): Score\s+-?\d+: ")


def _parse_einverted_outfile(path: str) -> list[tuple[str, int, int, int, int]]:
    """Parse an einverted .outfile into coordinate tuples.

    Each hit is reported as a header line followed by three alignment
    lines::

        <seqid>: Score 95: 19/19 (100%) matches, 0 gaps
              10 gtgccaatccggtacctgg 28
                 |||||||||||||||||||
             560 cacggttaggccatggacc 542

    The parser is anchored on the header line rather than on a fixed
    block size, so blank lines between records do not matter.

    Returns list of (chrom, left_start, left_stop, right_start, right_stop)
    using half-open intervals: 0-based start, exclusive end.  (The end
    value equals the 1-based inclusive coordinate from einverted, which is
    numerically identical to 0-based exclusive.)
    """
    if not os.path.isfile(path):
        return []

    with open(path) as fh:
        lines = [ln.rstrip("\n") for ln in fh]

    irs = []
    i = 0
    while i < len(lines):
        m = _EINVERTED_HEADER_RE.match(lines[i])
        if not m:
            i += 1
            continue
        if i + 3 >= len(lines):
            raise ValueError(f"Truncated einverted record at line {i + 1} of {path}")
        chrom = m.group("chrom").strip()
        left_parts = lines[i + 1].split()
        right_parts = lines[i + 3].split()
        try:
            left_start = int(left_parts[0]) - 1    # to 0-based
            left_stop = int(left_parts[-1])
            right_start = int(right_parts[-1]) - 1  # to 0-based
            right_stop = int(right_parts[0])
        except (ValueError, IndexError) as exc:
            raise ValueError(
                f"Cannot parse einverted record at line {i + 1} of {path}"
            ) from exc
        if not (left_start < left_stop <= right_start < right_stop):
            raise ValueError(
                f"Unexpected einverted coordinates at line {i + 1} of {path}: "
                f"{left_start + 1}-{left_stop} / {right_start + 1}-{right_stop}"
            )
        irs.append((chrom, left_start, left_stop, right_start, right_stop))
        i += 4

    return irs


def _is_coordinate_duplicate(
    a: tuple[str, int, int, int, int],
    b: tuple[str, int, int, int, int],
    tolerance: int = _COORD_DEDUP_TOLERANCE,
) -> bool:
    """Check if two IR tuples represent the same detection.

    Two IRs are duplicates if they're on the same contig and all four
    coordinate values are within `tolerance` bp of each other.  This is
    much more conservative than the old overlap-based check, which
    incorrectly discarded distinct pairs in dense clusters.
    """
    if a[0] != b[0]:
        return False
    return (
        abs(a[1] - b[1]) <= tolerance
        and abs(a[2] - b[2]) <= tolerance
        and abs(a[3] - b[3]) <= tolerance
        and abs(a[4] - b[4]) <= tolerance
    )


def merge_einverted_results(
    outfile_51: str,
    outfile_75: str,
) -> list[tuple[str, int, int, int, int]]:
    """Merge results from two einverted runs with coordinate-based dedup.

    Pools all IRs from both threshold runs.  When two IRs from different
    runs have nearly identical coordinates (both arms within 3 bp), the
    duplicate is removed.  Unlike the old overlap-based merge, this
    preserves distinct IR pairs that happen to share a dense genomic
    region (exactly the pattern seen in shufflons).
    """
    irs_75 = _parse_einverted_outfile(outfile_75)
    irs_51 = _parse_einverted_outfile(outfile_51)

    # Start with all threshold-75 results
    merged = list(irs_75)

    # Add threshold-51 results that aren't coordinate-duplicates of a t75 hit
    for ir51 in irs_51:
        if not any(_is_coordinate_duplicate(ir51, existing) for existing in merged):
            merged.append(ir51)

    return merged


def _to_forward_coords(
    ir: tuple[str, int, int, int, int],
    seq_len: int,
) -> tuple[str, int, int, int, int]:
    """Convert an IR found on the reverse-complemented sequence to
    forward-strand coordinates (0-based half-open)."""
    chrom, ls, le, rs, re_ = ir
    return (chrom, seq_len - re_, seq_len - rs, seq_len - le, seq_len - ls)


def einverted_both_orientations(
    fasta_path: str,
    out_dir: str,
    cpus: int = 4,
) -> list[tuple[str, int, int, int, int]]:
    """Run einverted on a FASTA and on its reverse complement; pool the hits.

    einverted does not report the same set of inverted repeats for a
    sequence and for its reverse complement (on plasmid R64 it reports
    four pairs within the shufflon in one orientation and two in the
    other).  Detection must not depend on which strand of a replicon
    happens to be in the input file, so both orientations are searched
    and the hits pooled, with coordinate-based deduplication.

    Returns coordinate tuples on the forward strand, sorted.
    """
    sequences = parse_fasta_file(fasta_path)

    rc_dir = ensure_dir(os.path.join(out_dir, "intermediate", "revcomp"))
    rc_fasta = os.path.join(rc_dir, "flanking_revcomp.fasta")
    with open(rc_fasta, "w") as fh:
        for seq_id, seq in sequences.items():
            rc = seq[::-1].translate(str.maketrans("ACGTacgtNn", "TGCAtgcaNn"))
            fh.write(f">{seq_id}\n")
            for i in range(0, len(rc), 80):
                fh.write(rc[i:i + 80] + "\n")

    outfile_51, outfile_75 = run_einverted_dual(fasta_path, out_dir, cpus=cpus)
    rc_51, rc_75 = run_einverted_dual(rc_fasta, rc_dir, cpus=cpus)

    merged = merge_einverted_results(outfile_51, outfile_75)
    n_fwd = len(merged)
    for ir in merge_einverted_results(rc_51, rc_75):
        seq = sequences.get(ir[0])
        if seq is None:
            continue
        fwd = _to_forward_coords(ir, len(seq))
        if not any(_is_coordinate_duplicate(fwd, existing) for existing in merged):
            merged.append(fwd)

    logger.debug(
        "einverted: %d IRs on the input orientation, %d additional on the "
        "reverse complement", n_fwd, len(merged) - n_fwd,
    )
    return sorted(merged)


# ---------------------------------------------------------------------------
# Sequence extraction and identity computation
# ---------------------------------------------------------------------------

def _compute_percent_identity(seq_a: str, seq_b: str) -> float:
    """Compute percent identity between two IR arm sequences.

    Compares seq_a to the reverse complement of seq_b (since IR arms are
    complementary-reversed).
    """
    complement = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
    rev_comp_b = seq_b[::-1].translate(complement)

    compare_len = min(len(seq_a), len(rev_comp_b))
    if compare_len == 0:
        return 0.0

    matches = sum(
        1 for i in range(compare_len)
        if seq_a[i].upper() == rev_comp_b[i].upper()
    )
    return (matches / compare_len) * 100.0


def annotate_ir_sequences(
    raw_irs: list[tuple[str, int, int, int, int]],
    sequences: dict[str, str],
    min_middle_bp: int = 30,
) -> list[InvertedRepeat]:
    """Extract arm/middle sequences for each IR and compute percent identity.

    Also applies the minimum inter-arm distance filter (default 30 bp).

    Args:
        raw_irs: Coordinate tuples from merged einverted output.
        sequences: Dict of chrom -> DNA sequence.
        min_middle_bp: Minimum length of the sequence between the two arms.

    Returns:
        List of fully annotated InvertedRepeat objects.
    """
    results = []
    for chrom, ls, le, rs, re_ in raw_irs:
        seq = sequences.get(chrom)
        if seq is None:
            logger.debug("Contig '%s' not in FASTA, skipping IR", chrom)
            continue

        left_seq = seq[ls:le]
        right_seq = seq[rs:re_]
        middle_seq = seq[le:rs]

        if len(middle_seq) < min_middle_bp:
            continue

        pct_id = _compute_percent_identity(left_seq, right_seq)

        results.append(InvertedRepeat(
            chrom=chrom,
            left_start=ls,
            left_stop=le,
            right_start=rs,
            right_stop=re_,
            left_seq=left_seq,
            right_seq=right_seq,
            middle_seq=middle_seq,
            percent_identity=pct_id,
        ))

    return results


IR_COLUMNS = [
    "IR_Chr", "LeftIRStart", "LeftIRStop", "RightIRStart", "RightIRStop",
    "LeftIRSequence", "InvertibleSequence", "RightIRSequence", "PercentIdentity",
]


def irs_to_dataframe(irs: list[InvertedRepeat]) -> pd.DataFrame:
    """Convert InvertedRepeat objects to a DataFrame.

    The columns are always present, so that a table with no rows is
    still written with a header and can be read back.
    """
    rows = []
    for ir in irs:
        rows.append({
            "IR_Chr": ir.chrom,
            "LeftIRStart": ir.left_start,
            "LeftIRStop": ir.left_stop,
            "RightIRStart": ir.right_start,
            "RightIRStop": ir.right_stop,
            "LeftIRSequence": ir.left_seq,
            "InvertibleSequence": ir.middle_seq,
            "RightIRSequence": ir.right_seq,
            "PercentIdentity": round(ir.percent_identity, 2),
        })
    return pd.DataFrame(rows, columns=IR_COLUMNS)


def export_irs_tsv(ir_df: pd.DataFrame, out_dir: str) -> str:
    """Write IRs.tsv to the data/ subdirectory."""
    data_dir = ensure_dir(os.path.join(out_dir, "data"))
    path = os.path.join(data_dir, "IRs.tsv")
    ir_df.to_csv(path, sep="\t", index=False)
    logger.info("Wrote %d IRs to %s", len(ir_df), path)
    return path


# ---------------------------------------------------------------------------
# Top-level detection entry point
# ---------------------------------------------------------------------------

def detect_inverted_repeats(
    sample: Sample,
    flanking_fasta: str,
    outdir: str,
    cpus: int = 4,
) -> str:
    """Detect inverted repeats in flanking DNA via einverted.

    Runs einverted at two thresholds on both orientations of the
    flanking sequences, merges with coordinate-based deduplication,
    extracts sequences, computes percent identity, and writes IRs.tsv.

    Args:
        sample: The Sample being processed.
        flanking_fasta: Path to the multi-record FASTA of flanking regions.
        outdir: Base output directory.
        cpus: Number of threads.

    Returns:
        Path to the output directory for this sample (contains data/IRs.tsv).
    """
    if not flanking_fasta or not os.path.isfile(flanking_fasta):
        logger.warning("No flanking FASTA for %s, skipping IR detection", sample.sample_id)
        return ""

    with open(flanking_fasta) as fh:
        if not fh.read(1):
            logger.warning("Empty flanking FASTA for %s, skipping IR detection", sample.sample_id)
            return ""

    ensure_dir(outdir)

    raw_irs = einverted_both_orientations(flanking_fasta, outdir, cpus=cpus)
    logger.info(
        "einverted found %d IRs for %s (after coordinate dedup)",
        len(raw_irs), sample.sample_id,
    )

    sequences = parse_fasta_file(flanking_fasta)
    annotated = annotate_ir_sequences(raw_irs, sequences)
    logger.info(
        "%d IRs passed min-middle-distance filter for %s",
        len(annotated), sample.sample_id,
    )

    ir_df = irs_to_dataframe(annotated)
    export_irs_tsv(ir_df, outdir)

    logger.info("IR detection complete for %s", sample.sample_id)
    return outdir


# ---------------------------------------------------------------------------
# Loading, remapping, combining
# ---------------------------------------------------------------------------

def load_ir_table(ir_dir: str) -> pd.DataFrame:
    """Load the inverted repeats table from an output directory."""
    if not ir_dir:
        return pd.DataFrame()

    ir_path = os.path.join(ir_dir, "data", "IRs.tsv")
    if not os.path.isfile(ir_path):
        logger.info("No IRs.tsv found at %s (no inverted repeats detected)", ir_path)
        return pd.DataFrame()

    try:
        df = pd.read_csv(ir_path, sep="\t", dtype={"IR_Chr": str})
    except pd.errors.EmptyDataError:
        # written by an older version for a sample without any IR
        logger.info("IR table %s is empty (no inverted repeats detected)", ir_path)
        return pd.DataFrame()
    if df.empty:
        logger.info("No inverted repeats detected (%s)", ir_path)
        return pd.DataFrame()
    for col in ("LeftIRStart", "LeftIRStop", "RightIRStart", "RightIRStop"):
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce")

    logger.info("Loaded %d inverted repeats from %s", len(df), ir_path)
    return df


def remap_ir_to_genome_coords(
    ir_df: pd.DataFrame,
    flanking_regions: list[FlankingRegion],
) -> pd.DataFrame:
    """Convert IR coordinates from flanking-region-local to genome-absolute."""
    if ir_df.empty:
        return ir_df

    region_map = {r.hit_id: r for r in flanking_regions}

    rows = []
    for _, ir_row in ir_df.iterrows():
        ir_chr = str(ir_row["IR_Chr"])
        region = region_map.get(ir_chr)
        if region is None:
            logger.debug("IR_Chr '%s' doesn't match any flanking region, skipping", ir_chr)
            continue

        offset = region.flank_start - 1

        remapped = ir_row.copy()
        remapped["IR_Chr"] = region.contig
        remapped["LeftIRStart"] = ir_row["LeftIRStart"] + offset
        remapped["LeftIRStop"] = ir_row["LeftIRStop"] + offset
        remapped["RightIRStart"] = ir_row["RightIRStart"] + offset
        remapped["RightIRStop"] = ir_row["RightIRStop"] + offset

        remapped["sample_id"] = region.sample_id
        remapped["hmm_profiles"] = ";".join(region.hmm_profiles)
        remapped["locus_tag"] = region.locus_tag
        remapped["hit_id"] = region.hit_id

        rows.append(remapped)

    if not rows:
        logger.warning("No IRs could be remapped to genome coordinates")
        return pd.DataFrame()

    result = pd.DataFrame(rows)
    logger.info("Remapped %d IRs to genome coordinates", len(result))
    return result


def filter_ir_table(
    ir_df: pd.DataFrame,
    min_arm_length: int = 0,
    max_arm_length: int = 0,
    min_identity: float = 0.0,
) -> pd.DataFrame:
    """Filter inverted repeats by arm length and percent identity."""
    if ir_df.empty:
        return ir_df

    before = len(ir_df)

    if min_arm_length > 0:
        # Half-open coordinates: length == stop - start
        left_len = ir_df["LeftIRStop"] - ir_df["LeftIRStart"]
        right_len = ir_df["RightIRStop"] - ir_df["RightIRStart"]
        mask = (left_len >= min_arm_length) & (right_len >= min_arm_length)
        ir_df = ir_df.loc[mask].copy()
        logger.info(
            "Arm-length filter (>= %d bp): %d -> %d IRs",
            min_arm_length, before, len(ir_df),
        )

    if max_arm_length > 0 and not ir_df.empty:
        before_max = len(ir_df)
        left_len = ir_df["LeftIRStop"] - ir_df["LeftIRStart"]
        right_len = ir_df["RightIRStop"] - ir_df["RightIRStart"]
        mask = (left_len <= max_arm_length) & (right_len <= max_arm_length)
        ir_df = ir_df.loc[mask].copy()
        logger.info(
            "Arm-length filter (<= %d bp): %d -> %d IRs",
            max_arm_length, before_max, len(ir_df),
        )

    if min_identity > 0 and not ir_df.empty:
        identity_col = None
        for candidate in ("PercentIdentity", "Percent", "Match", "Score", "Identity"):
            if candidate in ir_df.columns:
                identity_col = candidate
                break

        if identity_col is None:
            logger.warning(
                "No percent-identity column found in IR table. "
                "Skipping identity filter."
            )
        else:
            before_id = len(ir_df)
            vals = pd.to_numeric(ir_df[identity_col], errors="coerce")
            ir_df = ir_df.loc[vals >= min_identity].copy()
            logger.info(
                "Identity filter (>= %.1f%%, column '%s'): %d -> %d IRs",
                min_identity, identity_col, before_id, len(ir_df),
            )

    removed = before - len(ir_df)
    if removed:
        logger.info("IR filtering removed %d of %d records", removed, before)

    return ir_df


def filter_irs_in_hmm_hits(
    ir_df: pd.DataFrame,
    flanking_regions: list[FlankingRegion],
) -> pd.DataFrame:
    """Remove IRs where either arm falls inside an HMM-hit CDS.

    sfx recognition sites sit between invertible gene cassettes, not
    inside the recombinase gene itself.  einverted sometimes reports
    palindromic structure within the recombinase coding sequence as
    an inverted repeat; these are false positives for shufflon
    annotation purposes.

    An IR is removed if *either* arm (left or right) is fully
    contained within the CDS coordinates of any HMM hit on the same
    sample and contig.

    Args:
        ir_df: IR DataFrame with genome-absolute coordinates (must
            contain ``sample_id``, ``IR_Chr``, ``LeftIRStart``,
            ``LeftIRStop``, ``RightIRStart``, ``RightIRStop``).
        flanking_regions: List of FlankingRegion objects from step 3,
            each carrying ``sample_id``, ``contig``, ``cds_start``,
            ``cds_end`` for the HMM-hit CDS.

    Returns:
        Filtered DataFrame with offending IRs removed.
    """
    if ir_df.empty or not flanking_regions:
        return ir_df

    # Build lookup: (sample_id, contig) -> list of (cds_start, cds_end)
    hmm_cds: dict[tuple[str, str], list[tuple[int, int]]] = {}
    for region in flanking_regions:
        key = (region.sample_id, region.contig)
        hmm_cds.setdefault(key, []).append((region.cds_start, region.cds_end))

    def _arm_inside_any_cds(row) -> bool:
        key = (row["sample_id"], row["IR_Chr"])
        cds_list = hmm_cds.get(key)
        if not cds_list:
            return False
        ls, le = int(row["LeftIRStart"]), int(row["LeftIRStop"])
        rs, re = int(row["RightIRStart"]), int(row["RightIRStop"])
        for cds_s, cds_e in cds_list:
            # CDS coordinates are 1-based inclusive (GFF); IR coordinates
            # are 0-based half-open.  Convert the CDS start to 0-based.
            cds_s = cds_s - 1
            left_inside = (ls >= cds_s and le <= cds_e)
            right_inside = (rs >= cds_s and re <= cds_e)
            if left_inside or right_inside:
                return True
        return False

    mask = ir_df.apply(_arm_inside_any_cds, axis=1)
    n_removed = mask.sum()
    if n_removed:
        logger.info(
            "Removed %d IR(s) with arm(s) inside HMM-hit CDS regions",
            n_removed,
        )
    return ir_df.loc[~mask].reset_index(drop=True)


def _deduplicate_ir_by_coords(ir_df: pd.DataFrame) -> pd.DataFrame:
    """Deduplicate IRs that share identical genome-absolute coordinates.

    The same physical IR pair can appear multiple times when it falls
    within the flanking regions of several HMM hits.  After remapping
    to genome-absolute coordinates these rows are identical except for
    the ``locus_tag`` / ``hit_id`` / ``hmm_profiles`` columns.  We
    keep one representative row per unique coordinate set, merging the
    HMM profile and locus tag information so nothing is lost.
    """
    if ir_df.empty:
        return ir_df

    coord_cols = [
        "sample_id", "IR_Chr",
        "LeftIRStart", "LeftIRStop",
        "RightIRStart", "RightIRStop",
    ]
    # Verify all coordinate columns are present
    missing = [c for c in coord_cols if c not in ir_df.columns]
    if missing:
        logger.warning(
            "Cannot deduplicate IRs: missing columns %s", missing,
        )
        return ir_df

    before = len(ir_df)

    # Merge metadata fields for duplicate groups.  We use a dict keyed
    # by the representative row's original index so that metadata stays
    # aligned with its coordinate row regardless of iteration order.
    meta_merge: dict[int, dict[str, str]] = {}
    keep_rows = []

    for _key, group in ir_df.groupby(coord_cols, sort=False):
        # Keep the first row as the representative
        rep = group.index[0]
        keep_rows.append(rep)

        merged = {}
        # Merge metadata from all duplicates
        if "hmm_profiles" in ir_df.columns:
            all_profiles = set()
            for val in group["hmm_profiles"].dropna():
                for p in str(val).split(";"):
                    p = p.strip()
                    if p:
                        all_profiles.add(p)
            merged["hmm_profiles"] = ";".join(sorted(all_profiles))
        if "locus_tag" in ir_df.columns:
            tags = sorted(set(group["locus_tag"].dropna().astype(str)))
            merged["locus_tag"] = ";".join(tags)
        if "hit_id" in ir_df.columns:
            ids = sorted(set(group["hit_id"].dropna().astype(str)))
            merged["hit_id"] = ";".join(ids)

        meta_merge[rep] = merged

    deduped = ir_df.loc[keep_rows].copy().reset_index(drop=True)

    # Overwrite merged metadata columns using index-safe assignment.
    # deduped has been reset_index'd, so we iterate keep_rows in the
    # same order to build aligned lists.
    for col in ("hmm_profiles", "locus_tag", "hit_id"):
        if col in deduped.columns:
            values = [meta_merge[rep].get(col, "") for rep in keep_rows]
            if any(values):
                deduped[col] = values

    removed = before - len(deduped)
    if removed:
        logger.info(
            "Coordinate deduplication: %d -> %d IRs "
            "(%d duplicates from overlapping flanking regions removed)",
            before, len(deduped), removed,
        )
    return deduped


def combine_ir_tables(
    ir_results: list[tuple[str, str, list[FlankingRegion]]],
    output_path: str,
) -> pd.DataFrame:
    """Combine and remap IR tables from multiple einverted runs."""
    frames = []
    for ir_dir, sid, flanking_regions in ir_results:
        raw_ir = load_ir_table(ir_dir)
        if raw_ir.empty:
            continue
        remapped = remap_ir_to_genome_coords(raw_ir, flanking_regions)
        if not remapped.empty:
            frames.append(remapped)

    if not frames:
        logger.info("No inverted repeats found for this sample.")
        combined = pd.DataFrame(
            columns=IR_COLUMNS + ["sample_id", "hmm_profiles", "locus_tag", "hit_id"]
        )
    else:
        combined = pd.concat(frames, ignore_index=True)
        combined = _deduplicate_ir_by_coords(combined)

    combined.to_csv(output_path, sep="\t", index=False)
    logger.info("Combined IR table: %d records -> %s", len(combined), output_path)
    return combined


# ---------------------------------------------------------------------------
# Shufflon candidate filtering: density + CDS overlap
# ---------------------------------------------------------------------------

def _ir_span(row: pd.Series) -> tuple[int, int]:
    """Return the full span (min_coord, max_coord) of an IR pair."""
    coords = [row["LeftIRStart"], row["LeftIRStop"],
              row["RightIRStart"], row["RightIRStop"]]
    return int(min(coords)), int(max(coords))


def _cluster_ir_rows(
    ir_df: pd.DataFrame,
    window_size: int,
) -> list[list[int]]:
    """Cluster IR rows by proximity on the same contig.

    Returns a list of clusters, where each cluster is a list of row indices.
    Two IR pairs are in the same cluster if any of their arms is within
    window_size bp of any arm in the cluster.
    """
    if ir_df.empty:
        return []

    # Sort by contig then by leftmost coordinate
    ir_df = ir_df.copy()
    ir_df["_span_min"] = ir_df.apply(lambda r: _ir_span(r)[0], axis=1)
    sorted_idx = ir_df.sort_values(["IR_Chr", "_span_min"]).index.tolist()

    clusters = []
    current_cluster = [sorted_idx[0]]
    current_contig = ir_df.loc[sorted_idx[0], "IR_Chr"]
    current_max = _ir_span(ir_df.loc[sorted_idx[0]])[1]

    for idx in sorted_idx[1:]:
        row = ir_df.loc[idx]
        span_min, span_max = _ir_span(row)
        contig = row["IR_Chr"]

        if contig == current_contig and span_min <= current_max + window_size:
            current_cluster.append(idx)
            current_max = max(current_max, span_max)
        else:
            clusters.append(current_cluster)
            current_cluster = [idx]
            current_contig = contig
            current_max = span_max

    clusters.append(current_cluster)
    return clusters



def _cluster_density(ir_df: pd.DataFrame, cluster_idx: list[int]) -> float:
    """Compute IR pair density (pairs per kilobase) for a cluster."""
    if len(cluster_idx) < 2:
        return float("inf")  # single-pair clusters are infinitely dense

    spans = [_ir_span(ir_df.loc[idx]) for idx in cluster_idx]
    cluster_start = min(s[0] for s in spans)
    cluster_end = max(s[1] for s in spans)

    if cluster_end <= cluster_start:
        # All pairs share identical coordinates (likely the same physical
        # site detected multiple times).  Treat as infinitely dense so
        # they pass density filters, but log for visibility.
        logger.debug(
            "IR cluster has zero-length span (%d-%d); treating as infinite density",
            cluster_start, cluster_end,
        )
        return float("inf")

    span_kb = (cluster_end - cluster_start) / 1000.0
    return len(cluster_idx) / span_kb


def _remove_nested_pairs(
    ir_df: pd.DataFrame,
    cluster_idx: list[int],
) -> list[int]:
    """Remove IR pairs whose span is entirely contained within another pair.

    An IR pair's span runs from its leftmost arm coordinate to its
    rightmost arm coordinate.  If pair B's span falls entirely within
    pair A's span, B is considered nested and is removed.  When two
    pairs have identical spans, neither is treated as nested (they are
    kept as potential distinct sfx combinations at the same locus).

    Args:
        ir_df: Full IR DataFrame (indexed so .loc works).
        cluster_idx: Row indices belonging to one cluster.

    Returns:
        Filtered list of row indices with nested pairs removed.
    """
    if len(cluster_idx) <= 1:
        return cluster_idx

    # Seed-only pairs (arms longer than the reporting limit) take no part
    # in the nesting test: they are never reported, so they must neither
    # be removed here nor cause a reportable pair to be removed.
    seed_only = set()
    if "seed_only" in ir_df.columns:
        seed_only = {idx for idx in cluster_idx if bool(ir_df.loc[idx, "seed_only"])}
    regular = [idx for idx in cluster_idx if idx not in seed_only]

    spans = {idx: _ir_span(ir_df.loc[idx]) for idx in regular}
    nested = set()

    for idx_b in regular:
        b_min, b_max = spans[idx_b]
        for idx_a in regular:
            if idx_a == idx_b:
                continue
            a_min, a_max = spans[idx_a]
            # B is strictly nested inside A (not identical spans)
            if a_min <= b_min and a_max >= b_max and (a_min, a_max) != (b_min, b_max):
                nested.add(idx_b)
                break

    if nested:
        logger.debug(
            "Removed %d nested IR pair(s) from cluster of %d",
            len(nested), len(cluster_idx),
        )
    return [idx for idx in cluster_idx if idx not in nested]


def filter_shufflon_candidates(
    ir_df: pd.DataFrame,
    samples: list[Sample],
    cluster_distance: int = 1000,
    min_ir_pairs: int = 2,
    min_ir_density: float = 1.0,
    window_size: int = 3000,
) -> pd.DataFrame:
    """Filter IRs to keep only dense, shufflon-like clusters.

    For each cluster the pipeline:
      1. Removes nested IR pairs (pairs whose span falls entirely
         within another pair's span).
      2. Requires at least ``min_ir_pairs`` remaining pairs.
      3. Requires a density of at least ``min_ir_density`` pairs/kb.

    Every IR in the input already comes from the flanking region of a
    recombinase HMM hit (within ±flank_bp of the gene), so proximity to a
    recombinase is guaranteed by construction.  The count and density
    requirements are sufficient to distinguish real shufflon recognition
    site clusters from sparse transposon or IS-element IRs.

    Note: CDS overlap is intentionally NOT required.  Shufflon cassettes
    contain partial genes (truncated C-terminal segments) that Prodigal
    often does not predict, so a CDS overlap test would reject genuine
    shufflons.

    Passing this filter only makes a cluster a *candidate*.  IR pairs
    meeting the default arm-length / identity filters occur by chance
    at a rate of roughly 3 per 10 kb in bacterial DNA, so pair count and
    density alone are weak evidence; the decisive evidence is a
    conserved core shared between pairs (see ``refine_sfx_sites``) and
    the site organisation tested in ``step_gff``.

    Args:
        ir_df: Remapped IR DataFrame (genome-absolute coordinates).
        samples: List of all Sample objects.
        cluster_distance: Maximum gap (bp) between IR pairs for chaining
            into one cluster.  Default 1000 (tighter than the window
            extraction distance, to isolate the dense shufflon core).
        min_ir_pairs: Minimum number of IR pairs per cluster.
        min_ir_density: Minimum IR pairs per kilobase of cluster span.
        window_size: Passed through for compatibility but NOT used for
            clustering; use ``cluster_distance`` instead.

    Returns:
        Filtered DataFrame containing only IRs from qualifying clusters,
        plus a new ``cluster_id`` column.
    """
    if ir_df.empty:
        return ir_df

    before = len(ir_df)
    n_nested_total = 0
    keep_indices = []
    cluster_labels = {}

    for sample_id, sample_irs in ir_df.groupby("sample_id"):
        clusters = _cluster_ir_rows(sample_irs, cluster_distance)

        for ci, cluster_idx in enumerate(clusters):
            # --- remove nested pairs first ---
            before_nesting = len(cluster_idx)
            cluster_idx = _remove_nested_pairs(ir_df, cluster_idx)
            n_nested_total += before_nesting - len(cluster_idx)

            # --- count check (applied after nesting removal) ---
            if len(cluster_idx) < min_ir_pairs:
                continue

            # --- density check ---
            density = _cluster_density(ir_df, cluster_idx)
            if density < min_ir_density:
                spans = [_ir_span(ir_df.loc[idx]) for idx in cluster_idx]
                span_bp = max(s[1] for s in spans) - min(s[0] for s in spans)
                logger.debug(
                    "Cluster with %d pairs over %d bp (%.2f pairs/kb) "
                    "rejected by density filter (min %.2f)",
                    len(cluster_idx), span_bp, density, min_ir_density,
                )
                continue

            cid = f"{sample_id}_cluster_{ci + 1}"
            for idx in cluster_idx:
                keep_indices.append(idx)
                cluster_labels[idx] = cid

    if n_nested_total:
        logger.info("Removed %d nested IR pair(s) across all clusters", n_nested_total)

    if not keep_indices:
        logger.warning("No IR clusters met the shufflon candidate criteria")
        return pd.DataFrame(columns=list(ir_df.columns) + ["cluster_id"])

    result = ir_df.loc[keep_indices].copy()
    result["cluster_id"] = [cluster_labels[i] for i in keep_indices]

    removed = before - len(result)
    n_clusters = result["cluster_id"].nunique()
    logger.info(
        "Shufflon candidate filter: %d -> %d IRs in %d cluster(s) "
        "(removed %d IRs: %d nested + %d from sparse/small regions)",
        before, len(result), n_clusters, removed,
        n_nested_total, removed - n_nested_total,
    )
    return result


# ---------------------------------------------------------------------------
# Motif-based refinement: recognition sites from a conserved core
# ---------------------------------------------------------------------------

SITE_COLUMNS = [
    "sample_id", "IR_Chr", "cluster_id",
    "SiteStart", "SiteStop", "Strand", "SiteSequence",
    "core_motif", "n_supporting_pairs", "in_einverted_arm",
]

_COMPLEMENT = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def _reverse_complement(seq: str) -> str:
    """Return the reverse complement of a DNA sequence."""
    return seq[::-1].translate(_COMPLEMENT)


def _canonical(kmer: str) -> str:
    """Strand-independent representation of a k-mer."""
    rc = _reverse_complement(kmer)
    return kmer if kmer <= rc else rc


def _derive_core_motif(
    arm_pairs: list[tuple[str, str]],
    min_core: int = 10,
    min_support: int = 2,
) -> tuple[str, int]:
    """Derive the conserved core shared by the arms of several IR pairs.

    All recognition sites of one site-specific recombinase share a
    conserved core (``GTGCCAATCCGGT`` for the Rci sfx sites of R64 and
    TP114).  einverted reports each site only as part of a pairwise
    alignment, so the arms are extended, truncated or shifted relative
    to the site itself, and the left arm of a pair can lie on either
    strand of the site.  The core is therefore searched for in a
    strand-independent way:

    1. For every pair, collect the k-mers present in *both* arms (the
       right arm is reverse-complemented first) and reduce each to its
       canonical (strand-independent) form.
    2. At ``k = min_core`` find the highest number of pairs supporting
       any k-mer.  This support must be at least ``min_support``.
    3. Extend k while a k-mer with that same support still exists; the
       longest such k-mer is the core.

    Maximising support before length keeps the core general (a longer
    k-mer shared by only some pairs would miss the other sites) and
    tolerates unrelated IR pairs that happen to fall in the cluster.

    Args:
        arm_pairs: ``(left_arm, right_arm)`` sequences as read on the
            forward strand.
        min_core: Minimum core length.
        min_support: Minimum number of pairs that must contain the core
            in both arms.

    Returns:
        ``(core, support)``; ``("", 0)`` when no core qualifies.  The
        core is returned in canonical orientation (the caller decides
        the reported orientation).
    """
    norm = []
    for left, right in arm_pairs:
        a = str(left).upper()
        b = _reverse_complement(str(right)).upper()
        if a and b:
            norm.append((a, b))
    if len(norm) < min_support:
        return "", 0

    max_len = max(min(len(a), len(b)) for a, b in norm)
    if max_len < min_core:
        return "", 0

    def support_table(k: int) -> Counter:
        counts: Counter = Counter()
        for a, b in norm:
            if min(len(a), len(b)) < k:
                continue
            kmers_b = {b[i:i + k] for i in range(len(b) - k + 1)}
            shared = {a[i:i + k] for i in range(len(a) - k + 1)} & kmers_b
            counts.update({
                _canonical(x) for x in shared
                if set(x) <= set("ACGT") and len(set(x)) >= 3
            })
        return counts

    table = support_table(min_core)
    if not table:
        return "", 0
    top = max(table.values())
    if top < min_support:
        return "", 0

    core = sorted(x for x, v in table.items() if v == top)[0]
    for k in range(min_core + 1, max_len + 1):
        table = support_table(k)
        candidates = sorted(x for x, v in table.items() if v == top)
        if not candidates:
            break
        core = candidates[0]
    return core, top


def _find_core_occurrences(
    seq: str,
    core: str,
    region_start: int,
    region_end: int,
) -> list[tuple[int, int, str]]:
    """Find every exact occurrence of ``core`` (both strands) in a region.

    Returns a list of ``(start, end, strand)`` sorted by start, in
    0-based half-open coordinates of ``seq``.  Occurrences of a
    palindromic core get strand ``"."``, as do sites in which a forward
    and a reverse occurrence overlap by at least half the core (a
    palindromic site).  Overlapping occurrences on the same strand are
    collapsed to the first one.
    """
    region = seq[region_start:region_end].upper()
    core = core.upper()
    rc = _reverse_complement(core)
    palindromic = rc == core

    hits = []
    for motif, strand in ((core, "." if palindromic else "+"), (rc, "-")):
        last_end = -1
        pos = region.find(motif)
        while pos != -1:
            if pos >= last_end:
                hits.append((region_start + pos, region_start + pos + len(motif), strand))
                last_end = pos + len(motif)
            pos = region.find(motif, pos + 1)
        if palindromic:
            break

    # A site that is itself (nearly) palindromic contains the core on both
    # strands, offset by a few bases.  Report it once, without orientation.
    merged: list[tuple[int, int, str]] = []
    for hit in sorted(hits):
        if merged:
            prev = merged[-1]
            overlap = min(prev[1], hit[1]) - max(prev[0], hit[0])
            if hit[2] != prev[2] and overlap * 2 >= len(core):
                merged[-1] = (prev[0], max(prev[1], hit[1]), ".")
                continue
        merged.append(hit)
    return merged


def _maximise_site_count(
    seq: str,
    core: str,
    region_start: int,
    region_end: int,
    min_core: int,
) -> str:
    """Trim the core to the longest sub-motif shared by the most sites.

    The core derived from the IR pairs can be longer than the motif that
    is truly common to all sites: if the few pairs einverted happened to
    report share extra bases, sites that differ there would be missed
    (in R621a the three reported pairs share 15 bp, but only 13 bp are
    common to all seven sites).  Every substring of the core of at
    least ``min_core`` bp is therefore tested, and the one with the
    most occurrences in the region is kept; ties go to the longest,
    then the leftmost.  An exact match of >= 10 bp is not expected by
    chance within a few kb, so additional occurrences of a shorter
    sub-motif are additional sites.
    """
    best = (len(_find_core_occurrences(seq, core, region_start, region_end)), len(core), 0, core)
    for length in range(len(core) - 1, min_core - 1, -1):
        for offset in range(len(core) - length + 1):
            sub = core[offset:offset + length]
            if len(set(sub)) < 3:
                continue
            n = len(_find_core_occurrences(seq, sub, region_start, region_end))
            cand = (n, length, -offset, sub)
            if cand[:3] > best[:3]:
                best = cand
    return best[3]


def _extended_pair_indices(cluster: pd.DataFrame, ratio: float = 1.4) -> set:
    """Identify IR pairs whose arms bridge two adjacent recognition sites.

    einverted sometimes aligns a stretch covering two abutting sites as
    one long arm.  A pair is flagged when BOTH arms exceed ``ratio`` x
    the median arm length of the cluster.  At least three pairs are
    needed for the median to be meaningful.
    """
    if len(cluster) < 3:
        return set()
    lens = []
    for _, row in cluster.iterrows():
        lens.append(int(row["LeftIRStop"]) - int(row["LeftIRStart"]))
        lens.append(int(row["RightIRStop"]) - int(row["RightIRStart"]))
    median_arm = statistics.median(lens) if lens else 0
    if median_arm <= 0:
        return set()
    extended = set()
    for idx, row in cluster.iterrows():
        l_len = int(row["LeftIRStop"]) - int(row["LeftIRStart"])
        r_len = int(row["RightIRStop"]) - int(row["RightIRStart"])
        if l_len > median_arm * ratio and r_len > median_arm * ratio:
            extended.add(idx)
    return extended


def refine_sfx_sites(
    ir_df: pd.DataFrame,
    sequences: dict[str, dict[str, str]],
    search_margin: int = 1000,
    min_core: int = 10,
    min_support: int = 2,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Call recognition sites in each candidate cluster from a conserved core.

    einverted finds *pairs* of sequences that are reverse complements of
    each other.  The recognition sites of a shufflon are not naturally a
    set of pairs: every site shares a conserved core with every other
    site, but pairwise alignments (i) extend into flanking sequence that
    happens to match, (ii) stop early where the variable part of two
    sites differs, (iii) bridge two abutting sites, and (iv) miss sites
    whose best partner was already used.  This function therefore:

    1. Derives the conserved core from the arms of the IR pairs in each
       cluster (see ``_derive_core_motif``).
    2. Reports every exact occurrence of the core within the cluster
       span +/- ``search_margin`` as one recognition site with a strand
       (the span is extended to each newly found site and searched
       again until no further site is found).
       The core is oriented so that it reads 5'->3' on the forward
       strand at the leftmost site, i.e. the outermost site points into
       the invertible region (the orientation of the 19-bp repeats in
       the R64 and TP114 annotations).
    3. Trims the core to the longest sub-motif shared by the largest
       number of sites (see ``_maximise_site_count``).
    4. Removes "extended" IR pairs (einverted artefacts whose arms
       bridge two neighbouring sites) and seed-only pairs (column
       ``seed_only``: arms longer than the reporting limit, kept only
       to seed clustering and core derivation) from the IR table.

    The reported site interval is the conserved core itself.  The full
    functional site is longer (the R64 sfx site is 31 bp: a 7-bp spacer
    flanked by 12-bp arms, of which the 19 bp starting at the core are
    conserved), but only the invariant core can be delimited from
    sequence alone.

    Args:
        ir_df: Shufflon candidate IR DataFrame (with ``cluster_id``).
        sequences: ``{sample_id: {contig_id: sequence}}``.  Keyed by
            sample first because contig names are not unique across
            samples.
        search_margin: Extra bp searched beyond the outermost IR arm or
            site on each side.  Must exceed the longest segment
            (segments of the shufflons examined are 314-721 bp).
        min_core: Minimum core length (bp).  An exact 10-mer is
            expected by chance about once per 500 kb per strand.
        min_support: Minimum number of IR pairs that must contain the
            core in both arms.

    Returns:
        ``(ir_df, sites_df)``: the IR table without extended pairs, and
        a table of recognition sites (columns ``SITE_COLUMNS``; 0-based
        half-open coordinates).
    """
    empty_sites = pd.DataFrame(columns=SITE_COLUMNS)
    if ir_df.empty or "cluster_id" not in ir_df.columns:
        return ir_df, empty_sites

    site_rows = []
    all_extended: set = set()
    # (sample, contig, canonical core) -> [(cluster_id, set of site intervals)]
    resolved: dict[tuple[str, str, str], list[tuple[str, set]]] = {}
    merged_into: dict[str, str] = {}

    for cluster_id, cluster in ir_df.groupby("cluster_id", sort=False):
        sample_id = cluster["sample_id"].iloc[0]
        contig = cluster["IR_Chr"].iloc[0]
        seq = sequences.get(sample_id, {}).get(contig, "")
        if not seq:
            logger.warning(
                "Cluster %s: no sequence for contig '%s' of sample '%s'; "
                "skipping motif refinement", cluster_id, contig, sample_id,
            )
            continue

        # Consistency check: the arm sequences stored in the IR table
        # must match the sequence we are about to scan.  A mismatch
        # means the coordinates and the sequence come from different
        # sources (e.g. a contig-name collision).
        first = cluster.iloc[0]
        expected = str(first["LeftIRSequence"]).upper()
        observed = seq[int(first["LeftIRStart"]):int(first["LeftIRStop"])].upper()
        if expected != observed:
            raise ValueError(
                f"Cluster {cluster_id}: IR arm sequence does not match contig "
                f"'{contig}' of sample '{sample_id}' at {int(first['LeftIRStart']) + 1}-"
                f"{int(first['LeftIRStop'])}. Coordinates and sequence are out of sync."
            )

        if "seed_only" in cluster.columns:
            reported = cluster[~cluster["seed_only"].astype(bool)]
        else:
            reported = cluster

        extended = _extended_pair_indices(reported)
        if extended:
            logger.info(
                "Cluster %s: %d extended IR pair(s) bridging adjacent sites "
                "will be removed", cluster_id, len(extended),
            )
            all_extended |= extended

        # The core is derived from every pair in the cluster, including
        # seed-only and extended pairs: their arms still contain it.
        arm_pairs = [
            (str(row["LeftIRSequence"]), str(row["RightIRSequence"]))
            for _, row in cluster.iterrows()
        ]
        core, support = _derive_core_motif(
            arm_pairs, min_core=min_core, min_support=min_support,
        )
        if not core:
            logger.debug("Cluster %s: no shared core motif >= %d bp", cluster_id, min_core)
            continue

        coords = []
        for _, row in cluster.iterrows():
            coords.extend([
                int(row["LeftIRStart"]), int(row["LeftIRStop"]),
                int(row["RightIRStart"]), int(row["RightIRStop"]),
            ])
        arm_spans = []
        for idx, row in reported.iterrows():
            if idx in extended:
                continue
            arm_spans.append((int(row["LeftIRStart"]), int(row["LeftIRStop"])))
            arm_spans.append((int(row["RightIRStart"]), int(row["RightIRStop"])))
        # Search the cluster span +/- search_margin; whenever a site is
        # found beyond the current span, extend the span to it and search
        # again, so that a shufflon is followed outward from wherever the
        # seed pairs happen to lie.
        pair_core = core
        span_lo, span_hi = min(coords), max(coords)
        hits = []
        for _ in range(50):
            region_start = max(0, span_lo - search_margin)
            region_end = min(len(seq), span_hi + search_margin)
            core = _maximise_site_count(seq, pair_core, region_start, region_end, min_core)
            hits = _find_core_occurrences(seq, core, region_start, region_end)
            if not hits:
                break
            new_lo = min(span_lo, hits[0][0])
            new_hi = max(span_hi, max(h[1] for h in hits))
            if (new_lo, new_hi) == (span_lo, span_hi):
                break
            span_lo, span_hi = new_lo, new_hi
        if not hits:
            continue

        # Orient the core so that the leftmost site is on the + strand.
        if hits[0][2] == "-":
            core = _reverse_complement(core)
            flip = {"+": "-", "-": "+", ".": "."}
            hits = [(s, e, flip[st]) for s, e, st in hits]

        # Two candidate clusters can resolve to the same sites (the IR
        # pairs of one shufflon may be more than --cluster-distance
        # apart).  Merge them so that the locus is reported once.
        key = (sample_id, contig, _canonical(core))
        intervals = {(s, e) for s, e, _ in hits}
        target = None
        for other_id, other_intervals in resolved.get(key, []):
            if intervals & other_intervals:
                target = other_id
                other_intervals |= intervals
                break
        if target is not None:
            merged_into[cluster_id] = target
            known = {
                (r["SiteStart"], r["SiteStop"]) for r in site_rows
                if r["cluster_id"] == target
            }
            hits = [h for h in hits if (h[0], h[1]) not in known]
            for r in site_rows:
                if r["cluster_id"] == target and any(
                    r["SiteStart"] < ae and r["SiteStop"] > as_ for as_, ae in arm_spans
                ):
                    r["in_einverted_arm"] = True
            logger.info(
                "Cluster %s resolves to the same sites as %s; merged",
                cluster_id, target,
            )
        else:
            resolved.setdefault(key, []).append((cluster_id, intervals))
        site_cluster_id = target or cluster_id

        for s, e, strand in hits:
            in_arm = any(s < ae and e > as_ for as_, ae in arm_spans)
            site_rows.append({
                "sample_id": sample_id,
                "IR_Chr": contig,
                "cluster_id": site_cluster_id,
                "SiteStart": s,
                "SiteStop": e,
                "Strand": strand,
                "SiteSequence": seq[s:e].upper(),
                "core_motif": core,
                "n_supporting_pairs": support,
                "in_einverted_arm": in_arm,
            })

        n_new = sum(
            1 for s, e, _ in hits
            if not any(s < ae and e > as_ for as_, ae in arm_spans)
        )
        logger.info(
            "Cluster %s: core %s (%d bp, supported by %d of %d IR pairs); "
            "%d recognition site(s), %d of them outside any reported einverted arm",
            cluster_id, core, len(core), support, len(cluster), len(hits), n_new,
        )

    if merged_into:
        ir_df = ir_df.copy()
        ir_df["cluster_id"] = ir_df["cluster_id"].replace(merged_into)

    # Seed-only pairs have served their purpose (clustering and core
    # derivation) and are not reported.
    if "seed_only" in ir_df.columns:
        seed_idx = set(ir_df.index[ir_df["seed_only"].astype(bool)])
        if seed_idx:
            logger.info(
                "Motif refinement: %d long-arm seed pair(s) used for core "
                "derivation only", len(seed_idx),
            )
        all_extended |= seed_idx
        ir_df = ir_df.drop(columns=["seed_only"])

    if all_extended:
        ir_df = ir_df.drop(index=list(all_extended)).reset_index(drop=True)
        logger.info(
            "Motif refinement: removed %d extended / seed-only IR pair(s)", len(all_extended),
        )

    sites_df = pd.DataFrame(site_rows, columns=SITE_COLUMNS) if site_rows else empty_sites
    logger.info(
        "Motif refinement: %d recognition site(s) in %d cluster(s)",
        len(sites_df), sites_df["cluster_id"].nunique() if len(sites_df) else 0,
    )
    return ir_df, sites_df
