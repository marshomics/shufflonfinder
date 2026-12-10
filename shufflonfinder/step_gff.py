"""Steps 6-7: generate, merge and window GFF files for shufflon annotations.

Coordinate conventions:

* IR / recognition-site tables use 0-based start, exclusive end.
* GFF files written here use 1-based inclusive coordinates, as GFF3
  requires.  ``ir_to_gff`` converts on output.
* ``Feature`` objects parsed back from GFF are 0-based half-open again.
"""

import csv
import logging
import os
import re
from collections import defaultdict
from dataclasses import dataclass, field
from io import StringIO

import pandas as pd

from .sample_sheet import Sample
from .step_flanking import FlankingRegion, parse_cds_from_gff
from .utils import ensure_dir

logger = logging.getLogger("shufflonfinder")


# ---------------------------------------------------------------------------
# GFF generation from HMM hits (generic, multi-profile)
# ---------------------------------------------------------------------------

def hmm_hits_to_gff(
    hmm_hits_df: pd.DataFrame,
    samples: list[Sample],
    output_dir: str,
) -> dict[str, str]:
    """Convert HMM hit proteins into per-sample GFF annotation files.

    Each hit becomes an ``hmm_hit`` feature (a distinct GFF type, separate
    from the Prokka CDS) with source ``shufflonfinder`` and the matching
    HMM profile recorded in the attributes.  This lets downstream window
    extraction identify HMM hit genes unambiguously and render them as
    their own annotation track.

    Args:
        hmm_hits_df: Filtered HMM hits DataFrame with columns:
                     target_name, genome, hmm_profile.
        samples: List of all Sample objects (for GFF coordinate lookup).
        output_dir: Directory to write per-sample .gff files.

    Returns:
        Dict mapping sample_id -> path to the HMM hits GFF file.
    """
    ensure_dir(output_dir)
    files = {}

    if hmm_hits_df.empty:
        return files

    sample_map = {s.sample_id: s for s in samples}

    # Collect all profiles per protein so we can write them once per gene
    profiles_per_gene = (
        hmm_hits_df.groupby(["genome", "target_name"])["hmm_profile"]
        .apply(lambda x: ";".join(sorted(set(x))))
    )

    grouped = hmm_hits_df.groupby("genome")
    for sample_id, group in grouped:
        sample = sample_map.get(sample_id)
        if sample is None:
            logger.warning("Sample %s not found, skipping GFF generation", sample_id)
            continue

        cds_map = parse_cds_from_gff(sample.gff_path)

        gff_path = os.path.join(output_dir, f"{sample_id}_hmm_hits.gff")
        written = 0
        seen = set()
        with open(gff_path, "w") as fh:
            for _, row in group.iterrows():
                protein_id = row["target_name"]
                if protein_id in seen:
                    continue
                seen.add(protein_id)

                cds = cds_map.get(protein_id)
                if cds is None:
                    continue

                profiles = profiles_per_gene.get((sample_id, protein_id), row["hmm_profile"])
                # ';' separates attributes in GFF3; multiple values of one
                # attribute are separated by ','.
                profiles = str(profiles).replace(";", ",")

                attrs = (
                    f"ID=hmm_hit_{cds.locus_tag};"
                    f"locus_tag={cds.locus_tag};"
                    f"hmm_profiles={profiles};"
                    f"Name=HMM hit: {profiles}"
                )
                fields = [
                    cds.contig,
                    "shufflonfinder",
                    "hmm_hit",
                    str(cds.start),
                    str(cds.end),
                    ".",
                    cds.strand,
                    ".",
                    attrs,
                ]
                fh.write("\t".join(fields) + "\n")
                written += 1

        files[sample_id] = gff_path
        logger.debug("Wrote HMM hits GFF for %s: %d features", sample_id, written)

    return files


# ---------------------------------------------------------------------------
# GFF generation from IR coordinates
# ---------------------------------------------------------------------------

def ir_to_gff(
    ir_df: pd.DataFrame,
    output_dir: str,
    sites_df: pd.DataFrame | None = None,
) -> dict[str, str]:
    """Convert IR pairs and recognition sites into per-sample GFF files.

    Each IR pair produces two ``inverted_repeat`` features (left arm
    ``_FOR`` on ``+``, right arm ``_REV`` on ``-``; these labels mean
    left/right arm of the pairwise alignment, not the orientation of a
    recognition site).  Each recognition site produces one
    ``recognition_site`` feature whose strand is the orientation of the
    conserved core.

    The input tables hold 0-based half-open coordinates; GFF3 is 1-based
    inclusive, so starts are incremented by one and ends are unchanged.

    Args:
        ir_df: DataFrame with columns: IR_Chr, LeftIRStart, LeftIRStop,
               RightIRStart, RightIRStop, sample_id.
        output_dir: Directory to write per-sample .gff files.
        sites_df: Optional recognition-site table from
               ``refine_sfx_sites`` (columns ``SITE_COLUMNS``).

    Returns:
        Dict mapping sample_id -> path to the IR GFF file.
    """
    ensure_dir(output_dir)
    files = {}

    have_irs = ir_df is not None and not ir_df.empty
    have_sites = sites_df is not None and not sites_df.empty
    if not have_irs and not have_sites:
        return files

    sample_ids = []
    if have_irs:
        sample_ids.extend(ir_df["sample_id"].unique())
    if have_sites:
        sample_ids.extend(sites_df["sample_id"].unique())

    for sample_id in dict.fromkeys(sample_ids):
        gff_path = os.path.join(output_dir, f"{sample_id}_ir.gff")
        n_ir = n_site = 0
        with open(gff_path, "w", newline="") as fh:
            writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
            if have_irs:
                group = ir_df[ir_df["sample_id"] == sample_id]
                for counter, (_, row) in enumerate(group.iterrows(), start=1):
                    seq_num = f"{counter:02d}"
                    cluster_attr = ""
                    if "cluster_id" in row.index and pd.notna(row.get("cluster_id")):
                        cluster_attr = f";cluster_id={row['cluster_id']}"
                    identity_attr = ""
                    if "PercentIdentity" in row.index and pd.notna(row.get("PercentIdentity")):
                        identity_attr = f";percent_identity={float(row['PercentIdentity']):.2f}"
                    writer.writerow([
                        row["IR_Chr"], "einverted", "inverted_repeat",
                        int(row["LeftIRStart"]) + 1, int(row["LeftIRStop"]),
                        ".", "+", ".",
                        f"ID=inverted_repeat_{seq_num}_FOR;Name=inverted_repeat_{seq_num}_FOR"
                        f"{identity_attr}{cluster_attr}",
                    ])
                    writer.writerow([
                        row["IR_Chr"], "einverted", "inverted_repeat",
                        int(row["RightIRStart"]) + 1, int(row["RightIRStop"]),
                        ".", "-", ".",
                        f"ID=inverted_repeat_{seq_num}_REV;Name=inverted_repeat_{seq_num}_REV"
                        f"{identity_attr}{cluster_attr}",
                    ])
                    n_ir += 1
            if have_sites:
                group = sites_df[sites_df["sample_id"] == sample_id]
                group = group.sort_values(["IR_Chr", "SiteStart"])
                for counter, (_, row) in enumerate(group.iterrows(), start=1):
                    seq_num = f"{counter:02d}"
                    writer.writerow([
                        row["IR_Chr"], "motif_search", "recognition_site",
                        int(row["SiteStart"]) + 1, int(row["SiteStop"]),
                        ".", row["Strand"], ".",
                        f"ID=recognition_site_{seq_num};Name=recognition_site_{seq_num}"
                        f";core_motif={row['core_motif']}"
                        f";n_supporting_pairs={int(row['n_supporting_pairs'])}"
                        f";cluster_id={row['cluster_id']}",
                    ])
                    n_site += 1
        files[sample_id] = gff_path
        logger.debug(
            "Wrote IR GFF for %s: %d IR pairs, %d recognition sites",
            sample_id, n_ir, n_site,
        )

    return files


# ---------------------------------------------------------------------------
# Merge annotations into Prokka GFF
# ---------------------------------------------------------------------------

def merge_gff_into_prokka(
    prokka_gff: str,
    extra_gff_files: list[str],
    output_gff: str,
    fallback_sequences: dict[str, str] | None = None,
) -> str:
    """Insert additional GFF features into a Prokka GFF file.

    Prokka GFFs have a ##FASTA section at the bottom. This function inserts
    the extra annotations between the Prokka feature lines and the FASTA block.

    Args:
        prokka_gff: Path to the original Prokka .gff file.
        extra_gff_files: List of paths to GFF files to merge in.
        output_gff: Where to write the merged GFF.
        fallback_sequences: Contig sequences to embed as a ##FASTA
            section when the input GFF does not contain one (e.g. GFF
            files that were not produced by Prokka).  Window extraction
            needs the sequences in the merged GFF.

    Returns:
        Path to the merged GFF file.
    """
    ensure_dir(os.path.dirname(output_gff))

    annotation_lines = []
    fasta_lines = []
    in_fasta = False

    with open(prokka_gff) as fh:
        for line in fh:
            if line.startswith("##FASTA"):
                in_fasta = True
                fasta_lines.append(line)
            elif in_fasta:
                fasta_lines.append(line)
            else:
                annotation_lines.append(line)

    # Read extra features
    extra_lines = []
    for gff_path in extra_gff_files:
        if not os.path.isfile(gff_path):
            continue
        with open(gff_path) as fh:
            for line in fh:
                if not line.startswith("#"):
                    extra_lines.append(line)

    with open(output_gff, "w") as fh:
        fh.writelines(annotation_lines)
        if extra_lines:
            # Ensure newline separation
            if annotation_lines and not annotation_lines[-1].endswith("\n"):
                fh.write("\n")
            fh.writelines(extra_lines)
        if fasta_lines:
            fh.writelines(fasta_lines)
        elif fallback_sequences:
            fh.write("##FASTA\n")
            for contig_id, seq in fallback_sequences.items():
                fh.write(f">{contig_id}\n")
                for i in range(0, len(seq), 60):
                    fh.write(seq[i:i + 60] + "\n")

    logger.debug("Merged GFF -> %s (%d extra features)", output_gff, len(extra_lines))
    return output_gff


# ---------------------------------------------------------------------------
# Window-based GFF filtering (IR + CDS co-location)
# ---------------------------------------------------------------------------

def _parse_gff_attributes(attr_string: str) -> dict[str, str]:
    """Parse a GFF3 attributes column into a dict.

    Handles semicolon-separated key=value pairs.  Returns a dict with
    lowercased keys for case-insensitive lookup.
    """
    attrs = {}
    for part in attr_string.split(";"):
        part = part.strip()
        if "=" in part:
            key, _, val = part.partition("=")
            attrs[key] = val
            attrs[key.lower()] = val   # also store lowercase for easy lookup
    return attrs


class Feature:
    """Lightweight representation of a GFF feature for spatial operations."""

    __slots__ = ("seqid", "source", "type", "start", "end", "strand", "attributes")

    def __init__(self, seqid, source, type, start, end, strand, attributes):
        self.seqid = seqid
        self.source = source
        self.type = type
        self.start = start
        self.end = end
        self.strand = strand
        self.attributes = attributes

    def overlaps(self, other):
        # Half-open intervals: features that merely abut do not overlap.
        return self.seqid == other.seqid and self.start < other.end and self.end > other.start

    def distance_to(self, other):
        """Number of bases between two features (0 if they overlap or abut)."""
        if self.seqid != other.seqid:
            return float("inf")
        if self.overlaps(other):
            return 0
        return max(self.start - other.end, other.start - self.end, 0)

    @property
    def parsed_attributes(self) -> dict[str, str]:
        return _parse_gff_attributes(self.attributes)

    @property
    def locus_tag(self) -> str:
        attrs = self.parsed_attributes
        return attrs.get("ID", attrs.get("locus_tag", ""))

    @property
    def product(self) -> str:
        attrs = self.parsed_attributes
        return attrs.get("product", attrs.get("Product", ""))

    @property
    def name(self) -> str:
        attrs = self.parsed_attributes
        return attrs.get("Name", attrs.get("name", ""))


@dataclass
class ShufflonWindow:
    """Structured representation of one extracted shufflon window."""
    sample_id: str
    window_id: str
    contig: str
    window_start: int   # 0-based
    window_end: int     # exclusive (== 1-based inclusive end)
    n_ir_pairs: int     # complete einverted pairs
    ir_features: list[Feature] = field(default_factory=list)
    cds_features: list[Feature] = field(default_factory=list)
    hmm_hit_features: list[Feature] = field(default_factory=list)
    gff_path: str = ""
    site_features: list[Feature] = field(default_factory=list)
    segments: list[tuple[int, int]] = field(default_factory=list)  # 0-based half-open
    category: str = ""
    core_motif: str = ""
    site_architecture: str = ""


def parse_gff_with_fasta(gff_path: str):
    """Parse a GFF file (with embedded FASTA) into features and sequences.

    Returns:
        Tuple of (ir_by_contig, cds_by_contig, hmm_by_contig,
        site_by_contig, sequences) where sequences is a dict of
        contig_id -> sequence_str.
    """
    ir_by_contig = defaultdict(list)
    site_by_contig = defaultdict(list)
    cds_by_contig = defaultdict(list)
    hmm_by_contig = defaultdict(list)
    fasta_lines = []
    in_fasta = False

    with open(gff_path) as fh:
        for line in fh:
            if line.startswith("##FASTA"):
                in_fasta = True
                continue
            if in_fasta:
                fasta_lines.append(line)
                continue
            if line.startswith("#"):
                continue
            fields = line.strip().split("\t")
            if len(fields) < 9:
                continue

            feat = Feature(
                seqid=fields[0],
                source=fields[1],
                type=fields[2],
                start=int(fields[3]) - 1,  # convert to 0-based
                end=int(fields[4]),
                strand=fields[6],
                attributes=fields[8],
            )

            if feat.type == "inverted_repeat":
                ir_by_contig[feat.seqid].append(feat)
            elif feat.type == "recognition_site":
                site_by_contig[feat.seqid].append(feat)
            elif feat.type == "hmm_hit":
                hmm_by_contig[feat.seqid].append(feat)
            elif feat.type == "CDS":
                cds_by_contig[feat.seqid].append(feat)

    # Parse FASTA
    sequences = {}
    current_id = None
    current_seq = []
    for line in fasta_lines:
        if line.startswith(">"):
            if current_id:
                sequences[current_id] = "".join(current_seq)
            current_id = line[1:].strip().split()[0]
            current_seq = []
        else:
            current_seq.append(line.strip())
    if current_id:
        sequences[current_id] = "".join(current_seq)

    return ir_by_contig, cds_by_contig, hmm_by_contig, site_by_contig, sequences


def group_features_by_window(features: list[Feature], window_size: int = 3000):
    """Group features that are within window_size bp of each other."""
    if not features:
        return []

    sorted_feats = sorted(features, key=lambda f: f.start)
    groups = [[sorted_feats[0]]]

    for feat in sorted_feats[1:]:
        in_window = any(
            feat.distance_to(g) <= window_size for g in groups[-1]
        )
        if in_window:
            groups[-1].append(feat)
        else:
            groups.append([feat])

    return groups


def find_intersecting_cds(ir_group, cds_features):
    """Find CDS features overlapping the span of an IR group."""
    group_start = min(ir.start for ir in ir_group)
    group_end = max(ir.end for ir in ir_group)
    seqid = ir_group[0].seqid
    window = Feature(seqid, ".", "window", group_start, group_end, "+", "")
    return [cds for cds in cds_features if window.overlaps(cds)]


def _find_invertible_cassettes(
    ir_group: list[Feature],
) -> list[tuple[int, int]]:
    """Identify invertible cassettes from IR pairs in a shufflon cluster.

    Each einverted-detected IR pair defines one invertible cassette: the
    DNA spanning from the left arm through to the right arm (inclusive).
    The cassette boundaries include the repeat arms themselves because
    the coding sequences within shufflon cassettes typically overlap the
    sfx recognition sites.

    Overlapping cassettes are reported separately (not merged).

    Returns a list of (start, end) tuples in the same coordinate space
    as the input features (0-based start, 1-based end).
    """
    # Group IR features into left/right pairs by their ID prefix.
    # Supports both old (_F/_R) and new (_FOR/_REV) naming conventions.
    pairs = {}
    for ir in ir_group:
        attrs = _parse_gff_attributes(ir.attributes)
        ir_id = attrs.get("ID", "")
        if ir_id.endswith("_FOR"):
            pairs.setdefault(ir_id[:-4], {})["F"] = ir
        elif ir_id.endswith("_REV"):
            pairs.setdefault(ir_id[:-4], {})["R"] = ir
        elif ir_id.endswith("_F"):
            pairs.setdefault(ir_id[:-2], {})["F"] = ir
        elif ir_id.endswith("_R"):
            pairs.setdefault(ir_id[:-2], {})["R"] = ir
        else:
            pairs.setdefault(ir_id, {})["?"] = ir

    # Each complete pair (both F and R) defines a cassette span.
    # Unpaired sites (from motif refinement) are skipped here — they are
    # recognition sites that do not define an invertible segment on their own.
    raw_cassettes = []
    for pair_id, sides in pairs.items():
        f = sides.get("F")
        r = sides.get("R")
        if f and r:
            span_start = min(f.start, r.start)
            span_end = max(f.end, r.end)
            raw_cassettes.append((span_start, span_end))

    if not raw_cassettes:
        return []

    # Sort by start position but do NOT merge overlapping cassettes.
    # Adjacent shufflon cassettes share a boundary repeat (~19 bp overlap),
    # and merging would collapse distinct invertible units into one.
    raw_cassettes.sort()
    return raw_cassettes


def _segments_from_sites(
    site_features: list[Feature],
    min_segment_bp: int = 30,
) -> list[tuple[int, int]]:
    """Invertible segments delimited by consecutive recognition sites.

    A segment is the DNA from the start of one recognition site to the
    end of the next, provided the two sites are at least
    ``min_segment_bp`` apart.  Sites that abut (the back-to-back site
    pairs at shufflon segment junctions, 8 bp apart in R64 and TP114)
    do not enclose a segment.  This reproduces the curated segment
    boundaries of R64 (segments B, C, D, A).

    Returns (start, end) tuples, 0-based half-open.
    """
    sites = sorted(site_features, key=lambda f: f.start)
    segments = []
    for left, right in zip(sites, sites[1:]):
        if right.start - left.end >= min_segment_bp:
            segments.append((left.start, right.end))
    return segments


def _find_nearby_hmm_hits(
    ir_group: list[Feature],
    hmm_features: list[Feature],
    window_size: int,
) -> list[Feature]:
    """Find hmm_hit features near an IR cluster.

    An HMM hit is included if it overlaps the IR span or is within
    window_size bp of any IR feature in the group.
    """
    group_start = min(ir.start for ir in ir_group)
    group_end = max(ir.end for ir in ir_group)
    seqid = ir_group[0].seqid
    expanded = Feature(
        seqid, ".", "window",
        max(0, group_start - window_size),
        group_end + window_size,
        "+", "",
    )
    return [h for h in hmm_features if expanded.overlaps(h)]


def _group_irs_by_cluster(
    ir_features: list[Feature],
    window_size: int,
) -> list[list[Feature]]:
    """Group IR features by their cluster_id attribute.

    If cluster_id attributes are present, IRs sharing the same cluster_id
    form one group.  This preserves the cluster assignments made during
    shufflon candidate filtering, so that adjacent-but-distinct shufflon
    clusters produce separate windows.

    Falls back to proximity-based grouping (``group_features_by_window``)
    when no cluster_id attributes are found.
    """
    cluster_map: dict[str, list[Feature]] = defaultdict(list)
    unclustered: list[Feature] = []

    for ir in ir_features:
        attrs = _parse_gff_attributes(ir.attributes)
        cid = attrs.get("cluster_id", "")
        if cid:
            cluster_map[cid].append(ir)
        else:
            unclustered.append(ir)

    if not cluster_map:
        # No cluster_id on any feature — fall back to proximity grouping
        return group_features_by_window(ir_features, window_size)

    groups = [sorted(feats, key=lambda f: f.start) for feats in cluster_map.values()]

    # Handle any unclustered IRs via proximity grouping
    if unclustered:
        groups.extend(group_features_by_window(unclustered, window_size))

    return groups


# ── Window classification helpers ────────────────────────────────────────────

_IR_NAME_RE = re.compile(r"inverted_repeat_(\d+)_(FOR|REV)", re.IGNORECASE)


def _ir_pairs_from_features(ir_features: list[Feature]) -> dict[int, dict]:
    """Group IR features into pairs by their pair number.

    Returns a dict mapping pair_number -> {"for": Feature, "rev": Feature}.
    Only pairs with both a FOR and REV arm are included.
    """
    pairs: dict[int, dict] = {}
    for ir in ir_features:
        name = ir.name or ""
        m = _IR_NAME_RE.search(name)
        if not m:
            continue
        pair_num = int(m.group(1))
        direction = m.group(2).upper()
        pairs.setdefault(pair_num, {})
        pairs[pair_num]["for" if direction == "FOR" else "rev"] = ir

    # Keep only complete pairs
    return {k: v for k, v in pairs.items() if "for" in v and "rev" in v}


def _site_architecture(
    site_features: list[Feature],
    junction_gap: int = 20,
    min_segment_bp: int = 100,
) -> str:
    """Compact description of the site layout, e.g. ``+ S - J + S -``.

    Sites are listed left to right by strand; the gap between two
    consecutive sites is ``J`` (junction, <= ``junction_gap`` bp),
    ``S`` (segment, >= ``min_segment_bp``) or ``x`` (neither).
    """
    sites = sorted(site_features, key=lambda f: f.start)
    if not sites:
        return ""
    parts = [sites[0].strand]
    for left, right in zip(sites, sites[1:]):
        gap = right.start - left.end
        if 0 <= gap <= junction_gap:
            parts.append("J")
        elif gap >= min_segment_bp:
            parts.append("S")
        else:
            parts.append("x")
        parts.append(right.strand)
    return " ".join(parts)


def _shufflon_evidence(
    ir_features: list[Feature],
    site_features: list[Feature] | None = None,
    min_sites: int = 3,
    site_junction_gap: int = 20,
    min_segment_bp: int = 100,
    min_segments: int = 2,
) -> str:
    """Decide whether a cluster has shufflon-like organisation.

    A shufflon is a set of contiguous invertible segments.  Each
    segment is delimited by recognition sites, and neighbouring segments
    are separated only by a junction: two sites lying back to back.  The
    call is made from the recognition sites (occurrences of the
    conserved core) alone:

      1. at least ``min_sites`` sites share the core;
      2. every gap between consecutive sites is either a junction
         (<= ``site_junction_gap`` bp) or a segment
         (>= ``min_segment_bp``);
      3. there is at least one junction, the two sites of every
         junction are in opposite orientation, and all junctions have
         the same orientation pattern;
      4. there are at least ``min_segments`` segments;
      5. an outermost site that borders a segment points the same way
         as the junction site on the far side of a junction would,
         i.e. into the shufflon (if junctions read ``- J +``, the
         leftmost site is ``+`` and the rightmost ``-``);
      6. the segments are contiguous: junctions outnumber the places
         where two segments are separated by a single site.  R64 and
         R621a have one such single-site boundary (segments D and A
         share a site) against two junctions; the other five shufflons
         have none.  Dispersed copies of a repeat that happen to be
         >= ``min_segment_bp`` apart fail this condition (a 7-kb
         stretch of N. meningitidis MC58 holds twelve DNA-uptake
         sequences forming one hairpin pair and nine single-site
         boundaries).

    These conditions are preserved by every inversion between two
    sites, are independent of which strand is given, and tolerate a
    shufflon truncated at a contig end.  In the seven IncI1 / IncI2 /
    IncK shufflons examined (R64, TP114, R721, ColIb-P9, R621a, pCT,
    pHNSHP45) every junction gap is 8 bp and every segment gap is
    >= 314 bp.  Arrays of short interspersed repeats (e.g. Neisseria
    dRS3 or DNA-uptake sequences) also share a core in both
    orientations but fail conditions 2, 3, 5 or 6.

    A cluster without a shared core is never shufflon-like: sites
    recognised by one recombinase necessarily share sequence.

    Returns ``"sites"`` when the conditions hold, otherwise ``""``.
    ``ir_features`` is accepted for interface stability and not used.
    """
    sites = sorted(site_features or [], key=lambda f: f.start)
    if len(sites) < min_sites:
        return ""

    gaps = [right.start - left.end for left, right in zip(sites, sites[1:])]
    kinds = []
    for gap in gaps:
        if 0 <= gap <= site_junction_gap:
            kinds.append("J")
        elif gap >= min_segment_bp:
            kinds.append("S")
        else:
            return ""                      # condition 2

    if kinds.count("J") < 1 or kinds.count("S") < min_segments:
        return ""                          # conditions 3 (existence) and 4

    single_site_boundaries = sum(
        1 for a, b in zip(kinds, kinds[1:]) if a == "S" and b == "S"
    )
    if kinds.count("J") <= single_site_boundaries:
        return ""                          # condition 6

    palindromic = all(s.strand == "." for s in sites)
    if palindromic:
        return "sites"

    patterns = {
        (sites[i].strand, sites[i + 1].strand)
        for i, kind in enumerate(kinds) if kind == "J"
    }
    if len(patterns) != 1:
        return ""                          # condition 3 (consistency)
    left_strand, right_strand = next(iter(patterns))
    if left_strand == right_strand or "." in (left_strand, right_strand):
        return ""                          # condition 3 (opposite orientation)

    # condition 5
    if kinds[0] == "S" and sites[0].strand != right_strand:
        return ""
    if kinds[-1] == "S" and sites[-1].strand != left_strand:
        return ""

    return "sites"


def _is_shufflon_like(ir_features, site_features=None, **kwargs) -> bool:
    """Boolean form of :func:`_shufflon_evidence`."""
    return bool(_shufflon_evidence(ir_features, site_features, **kwargs))


def _safe_name(text: str) -> str:
    """Make a string safe for use in a file name (Prokka --compliant
    contig IDs such as ``gnl|Prokka|ABC_1`` contain shell metacharacters)."""
    return re.sub(r"[^A-Za-z0-9._-]+", "_", text).strip("_")


def _ir_near_hmm_hit(
    ir_features: list[Feature],
    hmm_features: list[Feature],
    max_distance: int = 2000,
) -> bool:
    """Check if at least one IR arm is within max_distance of an HMM hit."""
    if not hmm_features:
        return False
    for ir in ir_features:
        for hmm in hmm_features:
            if ir.distance_to(hmm) <= max_distance:
                return True
    return False


def extract_shufflon_windows(
    merged_gff: str,
    shufflon_output_dir: str,
    inverton_output_dir: str,
    sample_id: str = "",
    window_size: int = 3000,
    inverton_hmm_distance: int = 2000,
    min_sites: int = 3,
    site_junction_gap: int = 20,
    min_segment_bp: int = 100,
) -> tuple[list[ShufflonWindow], list[ShufflonWindow]]:
    """Extract and classify GFF+FASTA windows from merged annotations.

    Each cluster of nearby IRs is classified as shufflon-like or
    inverton-like:

      * Shufflon-like -- the recognition sites of the cluster (at least
        *min_sites* occurrences of a conserved core) are laid out as
        contiguous invertible segments separated by back-to-back site
        pairs, the R64 / TP114 organisation.  The exact conditions are
        listed in :func:`_shufflon_evidence`.

      * Inverton-like -- at least one complete IR pair within
        *inverton_hmm_distance* bp of an HMM-hit CDS.  This category is
        a list of unverified candidates: IR pairs of this quality are
        expected by chance near most genes.

    Windows matching neither category are skipped.

    Returns:
        ``(shufflon_windows, inverton_windows)`` -- each a list of
        :class:`ShufflonWindow`.
    """
    ensure_dir(shufflon_output_dir)
    ensure_dir(inverton_output_dir)
    input_prefix = os.path.splitext(os.path.basename(merged_gff))[0]

    ir_by_contig, cds_by_contig, hmm_by_contig, site_by_contig, sequences = (
        parse_gff_with_fasta(merged_gff)
    )

    if not sequences:
        logger.warning(
            "No FASTA sequences found in %s; cannot extract windows", merged_gff,
        )
        return [], []

    shufflon_windows: list[ShufflonWindow] = []
    inverton_windows: list[ShufflonWindow] = []
    window_counter = defaultdict(int)

    for contig_id, ir_features in ir_by_contig.items():
        ir_groups = _group_irs_by_cluster(ir_features, window_size)
        contig_cds = cds_by_contig.get(contig_id, [])
        contig_hmm = hmm_by_contig.get(contig_id, [])
        seq = sequences.get(contig_id, "")
        seq_len = len(seq)
        if not seq:
            logger.warning(
                "Contig %s has IR features but no sequence in %s; skipping",
                contig_id, merged_gff,
            )
            continue

        sites_by_cluster: dict[str, list[Feature]] = defaultdict(list)
        for site in site_by_contig.get(contig_id, []):
            cid = _parse_gff_attributes(site.attributes).get("cluster_id", "")
            sites_by_cluster[cid].append(site)

        for ir_group in ir_groups:
            n_ir_pairs = len(_ir_pairs_from_features(ir_group))
            if n_ir_pairs < 1:
                continue

            cluster_ids = {
                _parse_gff_attributes(ir.attributes).get("cluster_id", "")
                for ir in ir_group
            } - {""}
            group_sites = sorted(
                (s for cid in cluster_ids for s in sites_by_cluster.get(cid, [])),
                key=lambda f: f.start,
            )
            span_features = list(ir_group) + group_sites

            # -- Classify --------------------------------------------------
            nearby_hmm = _find_nearby_hmm_hits(span_features, contig_hmm, window_size)

            evidence = _shufflon_evidence(
                ir_group,
                group_sites,
                min_sites=min_sites,
                site_junction_gap=site_junction_gap,
                min_segment_bp=min_segment_bp,
            )
            architecture = _site_architecture(
                group_sites, site_junction_gap, min_segment_bp,
            )

            if evidence:
                category = "shufflon_like"
                output_dir = shufflon_output_dir
            elif _ir_near_hmm_hit(ir_group, contig_hmm, max_distance=inverton_hmm_distance):
                category = "inverton_like"
                output_dir = inverton_output_dir
            else:
                logger.debug(
                    "IR group on %s (%d pairs) matches neither shufflon nor inverton criteria, skipping",
                    contig_id, n_ir_pairs,
                )
                continue

            # -- Build window ----------------------------------------------
            intersecting_cds = find_intersecting_cds(span_features, contig_cds)

            if not intersecting_cds and not nearby_hmm:
                continue

            window_counter[contig_id] += 1
            wnum = window_counter[contig_id]

            # Window bounds encompassing all feature types
            all_starts = [f.start for f in span_features]
            all_ends = [f.end for f in span_features]
            for c in intersecting_cds:
                all_starts.append(c.start)
                all_ends.append(c.end)
            for h in nearby_hmm:
                all_starts.append(h.start)
                all_ends.append(h.end)

            win_start = max(0, min(all_starts))
            win_end = min(seq_len, max(all_ends))

            if win_start >= win_end:
                continue

            # Re-collect CDS within the (possibly expanded) window
            win_span = Feature(contig_id, ".", "window", win_start, win_end, "+", "")
            intersecting_cds = [c for c in contig_cds if win_span.overlaps(c)]

            safe_contig = _safe_name(contig_id)
            seq_id = f"{input_prefix}_{safe_contig}_{wnum}"
            window_id = f"{sample_id}_{contig_id}_w{wnum}" if sample_id else seq_id
            out_path = os.path.join(
                output_dir,
                f"{input_prefix}_contig_{safe_contig}_window_{wnum}.gff",
            )

            # Segments: delimited by recognition sites when the site-based
            # rule made the call, otherwise by the IR pairs.
            if evidence == "sites":
                segments = _segments_from_sites(
                    group_sites, min_segment_bp=site_junction_gap + 1,
                )
            else:
                segments = _find_invertible_cassettes(ir_group)

            core_motif = ""
            if group_sites:
                core_motif = _parse_gff_attributes(group_sites[0].attributes).get("core_motif", "")

            # -- Write per-window GFF --------------------------------------
            with open(out_path, "w") as fh:
                fh.write("##gff-version 3\n")
                fh.write(f"##sequence-region {seq_id} 1 {win_end - win_start}\n")
                fh.write(
                    f"#shufflonfinder category={category} contig={contig_id} "
                    f"window_start={win_start + 1} window_end={win_end}\n"
                )

                for ir in ir_group:
                    ir_source = ir.source if ir.source else "einverted"
                    fh.write(
                        f"{seq_id}\t{ir_source}\tinverted_repeat\t"
                        f"{ir.start - win_start + 1}\t{ir.end - win_start}\t.\t"
                        f"{ir.strand}\t.\t{ir.attributes}\n"
                    )

                for site in group_sites:
                    fh.write(
                        f"{seq_id}\t{site.source}\trecognition_site\t"
                        f"{site.start - win_start + 1}\t{site.end - win_start}\t.\t"
                        f"{site.strand}\t.\t{site.attributes}\n"
                    )

                for hmm in nearby_hmm:
                    fh.write(
                        f"{seq_id}\tshufflonfinder\thmm_hit\t"
                        f"{hmm.start - win_start + 1}\t{hmm.end - win_start}\t.\t"
                        f"{hmm.strand}\t.\t{hmm.attributes}\n"
                    )

                for cds in intersecting_cds:
                    fh.write(
                        f"{seq_id}\t{cds.source}\tCDS\t"
                        f"{max(cds.start, win_start) - win_start + 1}\t"
                        f"{min(cds.end, win_end) - win_start}\t.\t"
                        f"{cds.strand}\t.\t{cds.attributes}\n"
                    )

                for si, (seg_s, seg_e) in enumerate(segments, start=1):
                    local_s = seg_s - win_start + 1
                    local_e = seg_e - win_start
                    seg_len = seg_e - seg_s
                    fh.write(
                        f"{seq_id}\tshufflonfinder\tinvertible_segment\t"
                        f"{local_s}\t{local_e}\t.\t.\t.\t"
                        f"ID=invertible_segment_{si:03d};"
                        f"Name=Invertible segment {si} ({seg_len} bp)\n"
                    )

                fh.write("##FASTA\n")
                fh.write(f">{seq_id}\n{seq[win_start:win_end]}\n")

            win = ShufflonWindow(
                sample_id=sample_id,
                window_id=window_id,
                contig=contig_id,
                window_start=win_start,
                window_end=win_end,
                n_ir_pairs=n_ir_pairs,
                ir_features=list(ir_group),
                cds_features=list(intersecting_cds),
                hmm_hit_features=list(nearby_hmm),
                gff_path=out_path,
                site_features=list(group_sites),
                segments=list(segments),
                category=category,
                core_motif=core_motif,
                site_architecture=architecture,
            )

            if category == "shufflon_like":
                shufflon_windows.append(win)
            else:
                inverton_windows.append(win)

    logger.info(
        "Extracted %d shufflon-like + %d inverton-like windows from %s",
        len(shufflon_windows), len(inverton_windows), merged_gff,
    )
    return shufflon_windows, inverton_windows


def shufflon_windows_to_tsv(
    windows: list[ShufflonWindow],
    output_path: str,
    contig_names: dict[str, str] | None = None,
) -> pd.DataFrame:
    """Write a summary table of all shufflon windows with IR, CDS, and HMM hit details.

    Each row represents one CDS feature within a window.  Window-level info
    (IR coordinates, HMM hit gene) is repeated on every row.  CDS features
    whose locus_tag matches an HMM hit in the same window are flagged with
    ``is_hmm_hit=True`` and the matching ``hmm_profiles``.

    Args:
        windows: List of ShufflonWindow objects.
        output_path: Where to write the TSV.
        contig_names: Optional map from annotation contig ID to the contig
            ID in the user's input FASTA (Prokka renames contigs).  Fills
            the ``contig_original`` column; without it that column
            repeats ``contig``.

    Returns:
        The summary DataFrame.
    """
    rows = []
    for win in windows:
        # Build compact IR coordinate string
        ir_pairs = defaultdict(dict)
        for ir in win.ir_features:
            attrs = _parse_gff_attributes(ir.attributes)
            ir_id = attrs.get("ID", "")
            if ir_id.endswith("_FOR"):
                ir_pairs[ir_id[:-4]]["F"] = ir
            elif ir_id.endswith("_REV"):
                ir_pairs[ir_id[:-4]]["R"] = ir
            elif ir_id.endswith("_F"):
                ir_pairs[ir_id[:-2]]["F"] = ir
            elif ir_id.endswith("_R"):
                ir_pairs[ir_id[:-2]]["R"] = ir
            else:
                ir_pairs[ir_id]["?"] = ir

        ir_coord_parts = []
        for pair_id, sides in ir_pairs.items():
            f = sides.get("F")
            r = sides.get("R")
            if f and r:
                ir_coord_parts.append(
                    f"{f.start + 1}-{f.end}..{r.start + 1}-{r.end}"
                )
            elif f:
                ir_coord_parts.append(f"{f.start + 1}-{f.end}")
            elif r:
                ir_coord_parts.append(f"{r.start + 1}-{r.end}")
        ir_coords_str = "; ".join(ir_coord_parts) if ir_coord_parts else ""

        sites_sorted = sorted(win.site_features, key=lambda f: f.start)
        site_coords_str = "; ".join(
            f"{sf.start + 1}-{sf.end}({sf.strand})" for sf in sites_sorted
        )
        segment_coords_str = "; ".join(f"{a + 1}-{b}" for a, b in win.segments)

        # Build a lookup: locus_tag -> hmm_profiles for HMM hit genes in
        # this window, so we can flag matching CDS rows
        hmm_lookup = {}
        for hmm in win.hmm_hit_features:
            attrs = hmm.parsed_attributes
            tag = attrs.get("locus_tag", "")
            # comma-separated in the GFF attribute; semicolon-separated in the table
            profiles = attrs.get("hmm_profiles", "").replace(",", ";")
            if tag:
                hmm_lookup[tag] = profiles

        # Shared window-level columns
        base = {
            "sample_id": win.sample_id,
            "window_id": win.window_id,
            "contig": win.contig,
            "contig_original": (contig_names or {}).get(win.contig, win.contig),
            "window_start": win.window_start + 1,  # 1-based
            "window_end": win.window_end,
            "window_length_bp": win.window_end - win.window_start,
            "n_ir_pairs": win.n_ir_pairs,
            "ir_coords": ir_coords_str,
            "n_recognition_sites": len(sites_sorted),
            "recognition_site_coords": site_coords_str,
            "core_motif": win.core_motif,
            "site_architecture": win.site_architecture,
            "n_invertible_segments": len(win.segments),
            "invertible_segment_coords": segment_coords_str,
        }

        if not win.cds_features:
            row = dict(base)
            row.update({
                "locus_tag": "",
                "cds_start": "",
                "cds_end": "",
                "strand": "",
                "product": "",
                "cds_source": "",
                "is_hmm_hit": False,
                "hmm_profiles": "",
                "gff_path": win.gff_path,
            })
            rows.append(row)
        else:
            for cds in win.cds_features:
                tag = cds.locus_tag
                hit_profiles = hmm_lookup.get(tag, "")
                row = dict(base)
                row.update({
                    "locus_tag": tag,
                    "cds_start": cds.start + 1,
                    "cds_end": cds.end,
                    "strand": cds.strand,
                    "product": cds.product,
                    "cds_source": cds.source,
                    "is_hmm_hit": bool(hit_profiles),
                    "hmm_profiles": hit_profiles,
                    "gff_path": win.gff_path,
                })
                rows.append(row)

    df = pd.DataFrame(rows)
    if not df.empty:
        df.to_csv(output_path, sep="\t", index=False)
    logger.info("Wrote shufflon window summary: %d rows -> %s", len(df), output_path)
    return df
