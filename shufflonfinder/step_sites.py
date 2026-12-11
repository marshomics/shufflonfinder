"""Recognition sites and shufflon architecture.

A multiple-inversion locus (shufflon) is a set of recombination sites
that share a conserved core, lie within a few kb of each other in both
orientations, and sit next to the gene of the recombinase that acts on
them.  This module

1. finds every exact motif of at least ``min_core`` bp that recurs in
   the DNA flanking a recombinase gene (``scan_core_clusters``),
2. tests whether the copies are arranged as a shufflon
   (``classify_architecture``), and
3. weighs the evidence that the copies are sites rather than chance
   matches or a dispersed repeat family (``chance_expectation``,
   ``count_core_copies``).

The search does not depend on pairwise alignments, so it has no limit
on the distance between two sites other than ``max_segment``, and it
gives the same result for a sequence and for its reverse complement.
"""

from __future__ import annotations

import logging
import math
from collections import Counter, defaultdict
from dataclasses import dataclass, field

import pandas as pd

logger = logging.getLogger(__name__)

_COMPLEMENT = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
_ACGT = frozenset("ACGT")
_FLIP = {"+": "-", "-": "+", ".": "."}

#: Window (bp) used for the chance expectation; see ``chance_expectation``.
CHANCE_WINDOW = 5000

# Recognition-site families that are known from characterised shufflons.
# A core belongs to a family when it contains one of the listed motifs on
# either strand.
#
# Rci: the sfx sites of the shufflon-specific tyrosine recombinase Rci.
# The octamer CAATCCGG is shared by the sites of every Rci-type shufflon
# examined during validation (R64, TP114 and five other IncI-type
# plasmids; the 14 loci outside IncI plasmids listed by Katalinic et
# al., ACS Synth. Biol., doi:10.1021/acssynbio.4c00790).  The exact core
# of a locus can end inside the octamer when one site differs there, so
# its first six or its last seven bases are sufficient.
KNOWN_SITE_FAMILIES: dict[str, tuple[str, ...]] = {
    "Rci": ("CAATCC", "AATCCGG"),
}

# Distinct sites needed when the core is not of a known family.
NOVEL_MIN_SITES = 4

SITE_COLUMNS = [
    "sample_id", "IR_Chr", "cluster_id", "site_index",
    "SiteStart", "SiteStop", "Strand", "SiteSequence",
    "core_motif", "shufflon_class", "call",
]

CLUSTER_COLUMNS = [
    "sample_id", "IR_Chr", "cluster_id", "start", "end", "wraps_origin",
    "n_sites", "n_distinct_sites", "core_motif", "core_length", "site_strands",
    "site_architecture", "shufflon_class", "site_family", "complete",
    "chance_expectation", "n_core_copies_elsewhere",
    "longest_shared_repeat", "recombinase_distance", "distance_to_contig_end",
    "call", "reason",
]


def reverse_complement(seq: str) -> str:
    """Return the reverse complement of a DNA sequence."""
    return seq[::-1].translate(_COMPLEMENT)


def canonical(kmer: str) -> str:
    """Strand-independent representation of a k-mer."""
    rc = reverse_complement(kmer)
    return kmer if kmer <= rc else rc


# ---------------------------------------------------------------------------
# Exact occurrences of a core
# ---------------------------------------------------------------------------

def site_family(core: str) -> str:
    """Name of the known recognition-site family of ``core``, or ``""``."""
    core = core.upper()
    rc = reverse_complement(core)
    for name, motifs in KNOWN_SITE_FAMILIES.items():
        if any(m in core or m in rc for m in motifs):
            return name
    return ""


def find_core_occurrences(
    seq: str,
    core: str,
    region_start: int,
    region_end: int,
) -> list[tuple[int, int, str]]:
    """Find every exact occurrence of ``core`` (both strands) in a region.

    Returns ``(start, end, strand)`` tuples sorted by start, in 0-based
    half-open coordinates of ``seq``.  Occurrences of a palindromic core
    get strand ``"."``, as do sites in which a forward and a reverse
    occurrence overlap by at least half the core (a palindromic site).
    Overlapping occurrences on the same strand are collapsed to the
    first one.
    """
    region = seq[region_start:region_end].upper()
    core = core.upper()
    rc = reverse_complement(core)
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


def count_core_copies(seq: str, core: str) -> int:
    """Number of exact copies of ``core`` on either strand of ``seq``."""
    return len(find_core_occurrences(seq, core, 0, len(seq)))


# ---------------------------------------------------------------------------
# Architecture
# ---------------------------------------------------------------------------

@dataclass
class Architecture:
    """Result of :func:`classify_architecture`."""
    shufflon_class: str = ""        # "paired", "convergent" or ""
    reason: str = ""                # why the class is empty
    flip: bool = False              # True: reported strands are the reverse of the input
    complete: bool = False          # both outermost sites point into the locus
    kinds: list[str] = field(default_factory=list)   # "J", "S" or "x" per gap
    strands: list[str] = field(default_factory=list)  # reported orientation per site
    counted: list[bool] = field(default_factory=list)  # False for the outer site of a terminal junction

    @property
    def text(self) -> str:
        """Compact layout, e.g. ``+ S - J + S -``."""
        if not self.strands:
            return ""
        parts = [self.strands[0]]
        for kind, strand in zip(self.kinds, self.strands[1:]):
            parts.extend([kind, strand])
        return " ".join(parts)


def classify_architecture(
    sites: list[tuple[int, int, str]],
    min_sites: int = 3,
    junction_gap: int = 20,
    min_segment: int = 100,
    max_segment: int = 2500,
) -> Architecture:
    """Decide whether recognition sites are arranged as a shufflon.

    A recombinase inverts the DNA between two sites of opposite
    orientation.  Two layouts of sites are known to make a locus in
    which several segments can be inverted singly or in groups, and
    both are built from the same element, a *unit*: one or more sites
    in one orientation followed by one or more sites in the other
    (``+ S + S - S -``; ``S`` is an invertible segment), so that every
    site points into the unit.

    * ``convergent``: a single unit.  Any ``+`` site can recombine with
      any ``-`` site.
    * ``paired``: several units, each neighbouring pair joined by a
      junction of two sites back to back (``- J +``, 8 bp apart in
      plasmid R64).  The IncI1 / IncI2 shufflons are of this kind;
      most of their units are a single segment (``+ S -``).

    Inversion between any two sites of opposite orientation turns a
    series of units joined by junctions into another such series, so
    the test does not depend on the inversion state in which the locus
    was sequenced.  It is also independent of the strand of the input.

    Conditions (sites sorted by position; a gap is the distance between
    consecutive sites):

    1. at least ``min_sites`` sites;
    2. every gap is a junction (0..``junction_gap`` bp) or a segment
       (``min_segment``..``max_segment`` bp);
    3. the sites form units: with the core oriented so that sites at
       the left of a unit are ``+``, a ``-`` site followed by a ``+``
       site is always a junction and every other pair of neighbours is
       separated by a segment.  Copies of a transposable element, whose
       terminal inverted repeats read ``+ S - ... + S -`` with arbitrary
       spacers, fail this condition;
    4. an outermost site points into the locus, unless the locus ends
       in a junction (a shufflon cut by the end of a contig, or one
       whose next site has diverged).  The outer site of such a
       terminal junction borders no segment of the locus; it is
       reported but not counted in condition 1.  Only one end may be
       a junction: a series of back-to-back pairs with no single site
       at either end is an array of hairpins (repeated terminators,
       for instance), not a set of segments bounded by sites;
    5. ``paired``: at least one junction and at least two segments;
       ``convergent``: no junction, hence at least two segments, with
       both orientations present.

    Sites with a palindromic core have no orientation; they are
    accepted as ``paired`` when conditions 1, 2 and 5 hold and
    junctions outnumber the places where two segments meet at a single
    site, and never as ``convergent``.

    Args:
        sites: ``(start, end, strand)`` with 0-based half-open
            coordinates and strand ``+``, ``-`` or ``.``.

    Returns:
        :class:`Architecture`.  ``strands`` are oriented so that units
        read ``+ ... -`` when a class is assigned, and so that the
        leftmost site is ``+`` otherwise.
    """
    sites = sorted(sites)
    strands = [s[2] for s in sites]
    kinds = []
    for left, right in zip(sites, sites[1:]):
        gap = right[0] - left[1]
        if 0 <= gap <= junction_gap:
            kinds.append("J")
        elif min_segment <= gap <= max_segment:
            kinds.append("S")
        else:
            kinds.append("x")

    default_flip = bool(strands) and strands[0] == "-"
    result = Architecture(
        kinds=kinds, flip=default_flip,
        strands=[_FLIP[s] for s in strands] if default_flip else list(strands),
        counted=[True] * len(sites),
    )
    if len(sites) < min_sites:
        result.reason = f"fewer than {min_sites} sites"
        return result
    if "x" in kinds:
        bad = [r[0] - l[1] for l, r in zip(sites, sites[1:])
               if not (0 <= r[0] - l[1] <= junction_gap or min_segment <= r[0] - l[1] <= max_segment)]
        result.reason = f"gap of {bad[0]} bp is neither a junction nor a segment"
        return result
    n_junctions, n_segments = kinds.count("J"), kinds.count("S")

    if all(s == "." for s in strands):
        shared = sum(1 for a, b in zip(kinds, kinds[1:]) if a == "S" and b == "S")
        if n_junctions >= 1 and n_segments >= 2 and n_junctions > shared:
            result.shufflon_class = "paired"
            result.complete = kinds[0] == "S" and kinds[-1] == "S"
        else:
            result.reason = "palindromic sites without paired layout"
        return result
    if "." in strands:
        result.reason = "palindromic and oriented sites mixed"
        return result

    for first in ("+", "-"):                 # orientation of sites at the left of a unit
        second = _FLIP[first]
        if not all(
            (kind == "J") if (a, b) == (second, first) else (kind == "S")
            for a, b, kind in zip(strands, strands[1:], kinds)
        ):
            continue
        left_ok = strands[0] == first or kinds[0] == "J"
        right_ok = strands[-1] == second or kinds[-1] == "J"
        if not (left_ok and right_ok):
            continue
        result.flip = first == "-"
        result.strands = [_FLIP[s] for s in strands] if result.flip else list(strands)
        result.complete = strands[0] == first and strands[-1] == second
        if strands[0] != first:
            result.counted[0] = False
        if strands[-1] != second:
            result.counted[-1] = False
        if not result.counted[0] and not result.counted[-1]:
            result.reason = "back-to-back pairs with no single site at either end (an array of hairpins)"
        elif sum(result.counted) < min_sites:
            result.reason = (
                f"fewer than {min_sites} sites when the outer site of a terminal junction is set aside"
            )
        elif n_junctions >= 1:
            if n_segments >= 2:
                result.shufflon_class = "paired"
            else:
                result.reason = "a single segment"
        elif len(set(strands)) == 2:
            result.shufflon_class = "convergent"
        else:
            result.reason = "all sites in one orientation"
        return result

    result.reason = (
        "all sites in one orientation" if len(set(strands)) == 1
        else "site orientations do not form units"
    )
    return result


# ---------------------------------------------------------------------------
# Evidence
# ---------------------------------------------------------------------------

def base_frequencies(seq: str) -> dict[str, float]:
    """Frequencies of A, C, G, T in ``seq`` (strand-symmetrised)."""
    counts = Counter(seq.upper())
    at = counts.get("A", 0) + counts.get("T", 0) + 2
    gc = counts.get("C", 0) + counts.get("G", 0) + 2
    total = at + gc
    return {"A": at / (2 * total), "T": at / (2 * total),
            "C": gc / (2 * total), "G": gc / (2 * total)}


def chance_expectation(
    core: str,
    n_sites: int,
    freqs: dict[str, float] | None = None,
    window: int = CHANCE_WINDOW,
) -> float:
    """Expected number of chance clusters like this one per search window.

    In random DNA with base frequencies ``freqs``, a given motif of the
    composition of ``core`` starts at a given position, on a given
    strand, with probability ``p`` (the product of its base
    frequencies).  Every position of a window of ``window`` bp could be
    the first copy of a recurring motif, and the number of further
    copies on either strand in the same window is approximately Poisson
    with mean ``2 * window * p``.  The expected number of motifs with
    at least ``n_sites`` copies in the window is therefore about::

        window * (2 * window * p) ** (n_sites - 1) / n_sites!

    This ignores the arrangement of the copies, so it is an upper bound
    for random DNA; it is not a bound for real DNA, which contains
    repeats.  It is used to demand more copies or a longer core when
    either is small (three copies of a 10-mer are expected by chance
    about once per 13 windows; three copies of a 13-mer once per
    50,000).
    """
    if not core or n_sites < 2:
        return float("inf")
    freqs = freqs or {b: 0.25 for b in "ACGT"}
    p = 1.0
    for base in core.upper():
        p *= freqs.get(base, 0.25)
    log_e = (
        math.log(window) + (n_sites - 1) * math.log(2 * window * p)
        - math.lgamma(n_sites + 1)
    )
    return math.exp(log_e) if log_e < 700 else float("inf")


# ---------------------------------------------------------------------------
# Recurring cores
# ---------------------------------------------------------------------------

@dataclass
class CoreCluster:
    """Copies of one exact core that lie within ``max_segment`` of each other."""
    core: str                                   # in the orientation of ``sites``
    sites: list[tuple[int, int, str]]           # 0-based half-open, sorted
    long_repeat: bool = False                   # copies are identical beyond max_core

    @property
    def start(self) -> int:
        return self.sites[0][0]

    @property
    def end(self) -> int:
        return max(s[1] for s in self.sites)


def _collapse(occ: list[tuple[int, str]], k: int) -> list[tuple[int, str]]:
    """Drop same-strand overlaps; merge opposite-strand overlaps into '.'."""
    by_strand: dict[str, list[int]] = defaultdict(list)
    for pos, strand in sorted(occ):
        if by_strand[strand] and pos < by_strand[strand][-1] + k:
            continue
        by_strand[strand].append(pos)
    flat = sorted((p, s) for s, ps in by_strand.items() for p in ps)
    merged: list[tuple[int, str]] = []
    for pos, strand in flat:
        if merged and strand != merged[-1][1] and (merged[-1][0] + k - pos) * 2 >= k:
            merged[-1] = (merged[-1][0], ".")
            continue
        merged.append((pos, strand))
    return merged


def _extend(seq: str, occ: list[tuple[int, str]], k: int, limit: int) -> tuple[int, int]:
    """Extend a k-mer shared by all occurrences while every copy agrees.

    ``occ`` holds ``(start, strand)``; for ``+`` the k-mer is
    ``seq[start:start + k]``, for ``-`` its reverse complement is.
    Returns ``(left, right)``: bases added on each side in the
    orientation of the k-mer.  Extension stops before two neighbouring
    copies would overlap, and at ``limit`` bases in total.
    """
    n = len(seq)
    comp = {"A": "T", "C": "G", "G": "C", "T": "A"}

    def char(pos: int, strand: str, offset: int, side: str):
        # base at ``offset`` (1-based) beyond the k-mer on ``side``, read in k-mer orientation
        # the left side of the k-mer is to the left on the genome for a "+"
        # copy and to the right for a "-" copy
        if (side == "L") == (strand == "+"):
            p = pos - offset
        else:
            p = pos + k - 1 + offset
        if p < 0 or p >= n:
            return None
        base = seq[p]
        if base not in _ACGT:
            return None
        return base if strand == "+" else comp[base]

    def overlaps(left: int, right: int) -> bool:
        prev_end = -1
        for pos, strand in occ:
            lo = pos - (left if strand == "+" else right)
            hi = pos + k + (right if strand == "+" else left)
            if lo < prev_end:
                return True
            prev_end = hi
        return False

    left = right = 0
    grew = True
    while grew and k + left + right < limit:
        grew = False
        for side in ("L", "R"):
            if k + left + right >= limit:
                break
            offset = (left if side == "L" else right) + 1
            chars = {char(pos, strand, offset, side) for pos, strand in occ}
            if len(chars) != 1 or None in chars:
                continue
            new_left, new_right = (left + 1, right) if side == "L" else (left, right + 1)
            if overlaps(new_left, new_right):
                continue
            left, right = new_left, new_right
            grew = True
    return left, right


def scan_core_clusters(
    seq: str,
    regions: list[tuple[int, int]],
    min_core: int = 10,
    min_sites: int = 3,
    max_segment: int = 2500,
    max_core: int = 105,
) -> list[list[CoreCluster]]:
    """Find recurring exact cores in ``regions`` of ``seq``.

    Every k-mer (k = ``min_core``) that occurs at least ``min_sites``
    times within a region, on both strands unless it is palindromic,
    with consecutive copies no more than ``max_segment`` apart, seeds a
    cluster.  The k-mer is extended in both directions for as long as
    all copies agree; the result is the core of the cluster.  Clusters
    whose copies are identical over more than ``max_core`` bp are
    duplicated sequence (copies of an insertion sequence, paralogous
    genes), not recognition sites, and are flagged ``long_repeat``.

    Different k-mers of one site family can have different numbers of
    copies (a site that differs from the others in part of the core
    lacks some k-mers).  Clusters that share a site are therefore
    returned together as one *family*, ordered by the number of sites
    and then by core length, longest first.  The caller chooses the
    first member of a family whose sites are arranged as a shufflon.

    Args:
        seq: Contig sequence (upper case).
        regions: 0-based half-open ``(start, end)`` intervals to search.

    Returns:
        A list of families; each family is a list of :class:`CoreCluster`.
    """
    k = min_core
    merged_regions: list[list[int]] = []
    for lo, hi in sorted(regions):
        lo, hi = max(0, lo), min(len(seq), hi)
        if merged_regions and lo <= merged_regions[-1][1]:
            merged_regions[-1][1] = max(merged_regions[-1][1], hi)
        elif hi - lo >= k:
            merged_regions.append([lo, hi])

    clusters: list[CoreCluster] = []
    seen: set[tuple] = set()
    cover: dict[int, tuple[int, int]] = {}      # position -> (cluster index, site index)

    for lo, hi in merged_regions:
        index: dict[str, list[tuple[int, str]]] = defaultdict(list)
        region = seq[lo:hi]
        for i in range(len(region) - k + 1):
            kmer = region[i:i + k]
            if len(set(kmer)) < 3 or not _ACGT.issuperset(kmer):
                continue
            rc = reverse_complement(kmer)
            if kmer == rc:
                index[kmer].append((lo + i, "."))
            elif kmer < rc:
                index[kmer].append((lo + i, "+"))
            else:
                index[rc].append((lo + i, "-"))

        candidates = sorted(
            ((kmer, occ) for kmer, occ in index.items() if len(occ) >= min_sites),
            key=lambda item: (-len(item[1]), item[1][0][0]),
        )
        for kmer, occ in candidates:
            occ = _collapse(occ, k)
            chain: list[tuple[int, str]] = []
            chains = []
            for pos, strand in occ:
                if chain and pos - (chain[-1][0] + k) > max_segment:
                    chains.append(chain)
                    chain = []
                chain.append((pos, strand))
            if chain:
                chains.append(chain)
            for chain in chains:
                strands = {s for _, s in chain}
                if len(chain) < min_sites:
                    continue
                if strands not in ({"."}, {"+", "-"}):
                    continue        # one orientation only, or palindromic sites mixed with oriented ones
                # already contained, copy for copy, in a cluster found from another k-mer?
                owners = {cover.get(pos) for pos, _ in chain} | {cover.get(pos + k - 1) for pos, _ in chain}
                if None not in owners:
                    ids = {o[0] for o in owners}
                    if len(ids) == 1:
                        ci = next(iter(ids))
                        if len(clusters[ci].sites) == len(chain) and len({o[1] for o in owners}) == len(chain):
                            continue
                if strands == {"."}:
                    left = right = 0
                else:
                    left, right = _extend(seq, chain, k, limit=20000)
                sites = []
                for pos, strand in chain:
                    s_lo = pos - (left if strand in "+." else right)
                    s_hi = pos + k + (right if strand in "+." else left)
                    sites.append((s_lo, s_hi, strand))
                key = tuple(sites)
                if key in seen:
                    continue
                seen.add(key)
                first_pos, first_strand = chain[0]
                core = seq[sites[0][0]:sites[0][1]]
                if first_strand == "-":
                    core = reverse_complement(core)
                cluster = CoreCluster(core=core, sites=sites, long_repeat=len(core) > max_core)
                clusters.append(cluster)
                ci = len(clusters) - 1
                for si, (s_lo, s_hi, _) in enumerate(sites):
                    for p in range(s_lo, s_hi):
                        cover.setdefault(p, (ci, si))

    # families: clusters that share a site position
    parent = list(range(len(clusters)))

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    intervals = sorted(
        (s_lo, s_hi, ci) for ci, c in enumerate(clusters) for s_lo, s_hi, _ in c.sites
    )
    active_end, active = -1, -1
    for s_lo, s_hi, ci in intervals:
        if s_lo < active_end:
            parent[find(ci)] = find(active)
            active_end = max(active_end, s_hi)
        else:
            active_end, active = s_hi, ci
    families: dict[int, list[CoreCluster]] = defaultdict(list)
    for ci, cluster in enumerate(clusters):
        families[find(ci)].append(cluster)
    out = []
    for members in families.values():
        members.sort(key=lambda c: (-len(c.sites), -len(c.core), c.start))
        out.append(members)
    out.sort(key=lambda fam: fam[0].start)
    return out


def distinct_sites(
    seq: str,
    sites: list[tuple[int, int, str]],
    max_core: int = 105,
    limit: int = 1000,
) -> tuple[list[int], int]:
    """Group sites that are copies of one duplicated sequence.

    Recognition sites share the core and little else.  Two copies of a
    duplicated sequence (an insertion sequence, a duplicated shufflon
    segment, a paralogous gene) are identical far beyond any short
    motif they contain, and the second copy is not independent evidence
    for a site family.  Two sites are put in one group when the stretch
    that contains the core and is identical in both, read in the
    orientation of the sites, is longer than ``max_core`` bp.

    Returns ``(group, longest)``: a group index for every site, and the
    longest identical stretch found between any two sites (capped at
    ``limit``).  Sites without orientation each form their own group.
    """
    n = len(sites)
    parent = list(range(n))

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    oriented = [i for i in range(n) if sites[i][2] in "+-"]
    longest = max((s[1] - s[0] for s in sites), default=0)
    if oriented:
        k = min(sites[i][1] - sites[i][0] for i in oriented)
        for a_i, i in enumerate(oriented):
            for j in oriented[a_i + 1:]:
                pair = sorted(
                    ((lo if strand == "+" else hi - k), strand)
                    for lo, hi, strand in (sites[i], sites[j])
                )
                left, right = _extend(seq, pair, k, limit=limit)
                shared = k + left + right
                longest = max(longest, shared)
                if shared > max_core:
                    parent[find(i)] = find(j)
    roots: dict[int, int] = {}
    groups = [roots.setdefault(find(i), len(roots)) for i in range(n)]
    return groups, longest


def chain_sites(
    seq: str,
    core: str,
    start: int,
    end: int,
    max_segment: int = 2500,
    max_span: int | None = None,
) -> list[tuple[int, int, str]]:
    """All copies of ``core`` reachable from ``start..end`` in steps of at most ``max_segment``.

    The span is searched with a margin of ``max_segment`` on each side;
    whenever a copy is found beyond the span, the span is extended to
    it and searched again, so that a locus is followed outward from
    the part of it that lies near the recombinase gene.  ``max_span``
    limits the result to that many bp from its first site (used for
    circular sequences, which are searched on a doubled copy).
    """
    span_lo, span_hi = start, end
    hits: list[tuple[int, int, str]] = []
    for _ in range(500):
        hits = find_core_occurrences(
            seq, core, max(0, span_lo - max_segment), min(len(seq), span_hi + max_segment),
        )
        if not hits:
            break
        new_lo, new_hi = min(span_lo, hits[0][0]), max(span_hi, max(h[1] for h in hits))
        if (new_lo, new_hi) == (span_lo, span_hi):
            break
        span_lo, span_hi = new_lo, new_hi
        if max_span is not None and span_hi - span_lo >= max_span:
            break
    if max_span is not None and hits:
        first = hits[0][0]
        hits = [h for h in hits if h[1] <= first + max_span]
    return hits


# ---------------------------------------------------------------------------
# Calling
# ---------------------------------------------------------------------------

def call_recognition_sites(
    flanking_regions: list,
    sequences: dict[str, dict[str, str]],
    min_core: int = 10,
    min_sites: int = 3,
    junction_gap: int = 20,
    min_segment: int = 100,
    max_segment: int = 2500,
    max_core: int = 105,
    max_chance: float = 1e-4,
    max_elsewhere_ratio: float = 2.0,
    max_recombinase_distance: int = 1000,
    max_gene_overlap: int = 100,
    max_family_members: int = 25,
    masked: dict[tuple[str, str], list[tuple[int, int]]] | None = None,
    circular: bool = False,
    flank_bp: int = 5000,
    novel_cores: bool = False,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Call recognition sites and shufflon-like loci near recombinase genes.

    For every contig, the flanking regions of its recombinase genes are
    searched for recurring cores (:func:`scan_core_clusters`).  For each
    family of clusters, members are tried in order (most sites first)
    and the first that meets all of the following is called:

    * the sites are arranged as a shufflon (:func:`classify_architecture`);
    * at least ``min_sites`` of the counted sites are distinct
      (:func:`distinct_sites`): sites that are identical over more than
      ``max_core`` bp are copies of one duplicated sequence and count
      once;
    * the chance expectation of that many copies of the core is at most
      ``max_chance`` (:func:`chance_expectation`);
    * the core is concentrated in the locus: the copies of the core on
      the rest of the contig, beyond the number expected by chance,
      are at most ``max_elsewhere_ratio`` times the sites of the locus.
      Dispersed repeat families (REP elements, DNA-uptake sequences,
      insertion-sequence ends) share a core in both orientations but
      have most of their copies elsewhere;
    * fewer than half of the sites lie in ``masked`` intervals
      (annotated RNA genes: copies of a tRNA or rRNA gene share long
      exact motifs for structural reasons);
    * a recombinase gene lies beside the site array, at most
      ``max_recombinase_distance`` bp from its outermost site (the
      gene may overlap the array by up to ``max_gene_overlap`` bp).  A
      recombinase gene located between the sites does not count: that
      is the layout of a transposon that carries a resolvase or
      invertase gene between its terminal inverted repeats;
    * the core is of a known recognition-site family
      (:func:`site_family`).  Replication iterons, partition sites,
      resolution sites and the ends of mobile elements can meet every
      condition above; in 4,000 plasmids chosen at random most loci
      that did so with another core were of these kinds.  With
      ``novel_cores=True`` a locus with another core is called when it
      has at least ``NOVEL_MIN_SITES`` distinct sites; such calls are
      candidates.

    A member with fewer sites than the largest one is an alternative
    only if it drops at most one of its sites.  This lets a single
    chance copy of a short core be set aside without allowing a
    convenient subset of copies to be picked.

    Of several called loci that overlap, only the one with the most
    distinct sites is kept: the segments of a shufflon are often
    related to each other, so other motifs recur inside it.

    When no member qualifies, the first member is reported uncalled
    with the reason, so that near misses can be inspected.

    With ``circular=True`` every contig is treated as a circular
    replicon: the region around a recombinase gene within ``flank_bp``
    of a contig end continues at the other end, and a locus may span
    the first base.  Its sites are still reported at their positions
    on the linear sequence; the cluster table gives ``start`` greater
    than ``end`` and ``wraps_origin`` is true.  The same regions are
    also read without crossing the first base, so a locus that is
    called on the linear sequence is not lost when the two ends of the
    sequence do not join cleanly (a contig that is not a complete
    replicon, or an assembly whose ends overlap).

    ``distance_to_contig_end`` is the number of bases between a locus
    and the nearer end of its contig (0 for a locus that spans the
    first base).  A locus that ends within ``max_segment`` bp of a
    contig end may continue beyond it.

    Args:
        flanking_regions: ``FlankingRegion`` objects (1-based inclusive
            ``flank_start``/``flank_end``, ``cds_start``/``cds_end``).
        sequences: ``{sample_id: {contig_id: sequence}}``.
        masked: ``{(sample_id, contig_id): [(start, end), ...]}``,
            0-based half-open.

    Returns:
        ``(sites_df, clusters_df)`` with columns ``SITE_COLUMNS`` and
        ``CLUSTER_COLUMNS``; coordinates 0-based half-open.
    """
    by_contig: dict[tuple[str, str], list] = defaultdict(list)
    for region in flanking_regions:
        by_contig[(region.sample_id, region.contig)].append(region)
    masked = masked or {}

    site_rows, cluster_rows = [], []
    counters: dict[str, int] = defaultdict(int)
    for (sample_id, contig), regions in sorted(by_contig.items()):
        seq = sequences.get(sample_id, {}).get(contig, "")
        if not seq:
            logger.warning(
                "No sequence for contig '%s' of sample '%s'; skipping site search",
                contig, sample_id,
            )
            continue
        seq = seq.upper()
        length = len(seq)
        freqs = base_frequencies(seq)
        mask = sorted(masked.get((sample_id, contig), []))
        genes = sorted({(int(r.cds_start) - 1, int(r.cds_end)) for r in regions})
        wrap = circular and length > 2 * max_segment
        if wrap:
            # Search a doubled copy of the sequence; positions >= length
            # are the same bases again.
            work = seq + seq
            spans = []
            for g_lo, g_hi in genes:
                lo, hi = g_lo - flank_bp, g_hi + flank_bp
                if hi - lo >= length:                   # the region is the whole replicon
                    spans.extend([(0, length), (length // 2, length // 2 + length)])
                elif lo < 0:
                    spans.append((lo + length, hi + length))
                else:
                    spans.append((lo, hi))
            # The same regions without crossing the first base.
            pieces = []
            for lo, hi in spans:
                if hi - lo >= length:
                    pieces.append((0, length))
                elif hi > length:
                    pieces.extend([(lo, length), (0, hi - length)])
                else:
                    pieces.append((lo, hi))
            genes = sorted(
                {(a + shift, b + shift) for a, b in genes for shift in (-length, 0, length)}
            )
            searches = [(work, spans, length), (seq, pieces, None)]
        else:
            work = seq
            spans = [(int(r.flank_start) - 1, int(r.flank_end)) for r in regions]
            searches = [(seq, spans, None)]

        def is_masked(site: tuple[int, int, str]) -> bool:
            lo = site[0] % length
            hi = lo + site[1] - site[0]
            return any(m_lo < hi and m_hi > lo for m_lo, m_hi in mask)

        def evaluate(member: CoreCluster, source: str, max_span: int | None) -> dict:
            sites = chain_sites(source, member.core, member.start, member.end, max_segment, max_span)
            arch = classify_architecture(
                sites, min_sites=min_sites, junction_gap=junction_gap,
                min_segment=min_segment, max_segment=max_segment,
            )
            groups, shared = distinct_sites(source, sites, max_core=max_core)
            n_distinct = len({g for g, counted in zip(groups, arch.counted) if counted})
            chance = chance_expectation(member.core, n_distinct, freqs)
            p_core = 1.0
            for base in member.core:
                p_core *= freqs.get(base, 0.25)
            elsewhere = max(0, count_core_copies(seq, member.core) - len(sites))
            lo, hi = sites[0][0], max(s[1] for s in sites)
            # Signed distance of each recombinase gene from the site array:
            # positive when the gene lies beside it, minus the overlap when
            # the gene overlaps it or lies inside it.
            gaps = [
                max(g_lo - hi, lo - g_hi) if (g_lo >= hi or g_hi <= lo)
                else -(min(g_hi, hi) - max(g_lo, lo))
                for g_lo, g_hi in genes
            ]
            flanking = [g for g in gaps if -max_gene_overlap <= g <= max_recombinase_distance]
            if flanking:
                distance = min(flanking, key=abs)
            else:
                distance = min(gaps, key=abs) if gaps else None
            n_masked = sum(1 for site in sites if is_masked(site))
            reason = arch.reason
            if not reason and n_distinct < min_sites:
                reason = (
                    f"{n_distinct} distinct sites: the others are copies of duplicated "
                    f"sequence (identical over more than {max_core} bp)"
                )
            if not reason and chance > max_chance:
                reason = (
                    f"chance expectation {chance:.1e} exceeds {max_chance:.0e} "
                    f"({n_distinct} distinct copies of a {len(member.core)}-bp core)"
                )
            if not reason and elsewhere - 2 * length * p_core > max_elsewhere_ratio * len(sites):
                reason = f"core is a dispersed repeat: {elsewhere} further copies on the contig"
            if not reason and 2 * n_masked >= len(sites):
                reason = f"{n_masked} of {len(sites)} sites lie in annotated RNA genes"
            if not reason and not flanking:
                if distance is not None and distance < 0:
                    reason = "the recombinase gene lies within the site array, not beside it"
                else:
                    reason = (
                        f"no recombinase gene within {max_recombinase_distance} bp of the "
                        f"site array (nearest: {distance} bp)"
                    )
            family = site_family(member.core)
            if not reason and not family:
                if not novel_cores:
                    reason = (
                        "the core is not of a known recognition-site family "
                        "(--novel-cores calls such loci)"
                    )
                elif n_distinct < max(min_sites, NOVEL_MIN_SITES):
                    reason = (
                        f"{n_distinct} distinct sites: a core that is not of a known "
                        f"recognition-site family needs {max(min_sites, NOVEL_MIN_SITES)}"
                    )
            return dict(
                sites=sites, core=member.core, arch=arch, chance=chance,
                elsewhere=elsewhere, shared=shared, n_distinct=n_distinct,
                distance=distance, lo=lo, hi=hi, call=not reason, reason=reason,
                family=family,
            )

        records = []
        for source, search_spans, max_span in searches:
            families = scan_core_clusters(
                source, search_spans, min_core=min_core, min_sites=min_sites,
                max_segment=max_segment, max_core=max_core,
            )
            for family in families:
                chosen = first = None
                reference: set | None = None      # sites of the largest cluster of the family
                for member in family[:max_family_members]:
                    if member.long_repeat:
                        if first is None:
                            first = dict(
                                sites=member.sites, core=member.core,
                                arch=Architecture(
                                    kinds=[], strands=[s[2] for s in member.sites],
                                    counted=[True] * len(member.sites),
                                ),
                                chance=float("nan"), elsewhere=-1, shared=len(member.core),
                                n_distinct=1, distance=None, family=site_family(member.core),
                                lo=member.start, hi=member.end, call=False,
                                reason=f"copies identical over more than {max_core} bp (duplicated sequence)",
                            )
                        continue
                    record = evaluate(member, source, max_span)
                    if reference is None:
                        reference = {(s[0], s[1]) for s in record["sites"]}
                        first = record
                    else:
                        # A cluster with fewer sites is an alternative only if it
                        # drops at most one site of the largest cluster.
                        lost = sum(
                            1 for r_lo, r_hi in reference
                            if not any(s[0] < r_hi and s[1] > r_lo for s in record["sites"])
                        )
                        if lost > 1:
                            continue
                    if record["call"]:
                        chosen = record
                        break
                if chosen or first:
                    records.append(chosen or first)

        def overlap(a: dict, b: dict) -> bool:
            shifts = (-length, 0, length) if wrap else (0,)
            return any(a["lo"] < b["hi"] + d and a["hi"] > b["lo"] + d for d in shifts)

        # The same sites can be reached from two families (a locus longer
        # than one flanking region) or, on a circular sequence, from both
        # copies.  Keep called loci first (a known site family before
        # another core), then the larger cluster.
        records.sort(key=lambda r: (
            not r["call"], not r["family"], -r["n_distinct"], -len(r["sites"]), r["lo"],
        ))
        kept, taken = [], set()
        for record in records:
            positions = {(s[0] % length, s[1] - s[0]) for s in record["sites"]}
            if positions & taken:
                continue
            taken |= positions
            kept.append(record)

        # Of overlapping called loci keep the one of a known site family,
        # then the one with the most distinct sites.
        accepted: list[dict] = []
        for record in kept:                     # in the order of the sort above
            if not record["call"]:
                continue
            if any(overlap(record, other) for other in accepted):
                record["call"] = False
                record["reason"] = "overlaps a called locus that takes precedence"
            else:
                accepted.append(record)
        kept.sort(key=lambda r: (r["lo"] % length, r["lo"]))

        for record in kept:
            arch = record["arch"]
            core = record["core"]
            sites = sorted(record["sites"])
            strands = arch.strands if len(arch.strands) == len(sites) else [s[2] for s in sites]
            if arch.flip:
                core = reverse_complement(core)
            counters[sample_id] += 1
            cluster_id = f"{sample_id}_sites_{counters[sample_id]}"
            shufflon_class = arch.shufflon_class if record["call"] else ""
            span = record["hi"] - record["lo"]
            start = record["lo"] % length
            wraps = start + span > length
            cluster_rows.append({
                "sample_id": sample_id, "IR_Chr": contig, "cluster_id": cluster_id,
                "start": start, "end": (start + span - 1) % length + 1,
                "wraps_origin": wraps,
                "n_sites": len(sites),
                "n_distinct_sites": record["n_distinct"],
                "core_motif": core, "core_length": len(core),
                "site_strands": "".join(strands),
                "site_architecture": arch.text,
                "shufflon_class": shufflon_class,
                "site_family": record["family"] or "novel",
                "complete": bool(arch.complete),
                "chance_expectation": record["chance"],
                "n_core_copies_elsewhere": record["elsewhere"],
                "longest_shared_repeat": record["shared"],
                "recombinase_distance": record["distance"],
                "distance_to_contig_end": 0 if wraps else min(start, length - start - span),
                "call": bool(record["call"]),
                "reason": record["reason"],
            })
            for index, ((s_lo, s_hi, _), strand) in enumerate(zip(sites, strands), start=1):
                site_start = s_lo % length
                site_rows.append({
                    "sample_id": sample_id, "IR_Chr": contig, "cluster_id": cluster_id,
                    "site_index": index,
                    "SiteStart": site_start, "SiteStop": site_start + s_hi - s_lo,
                    "Strand": strand,
                    "SiteSequence": work[s_lo:s_hi],
                    "core_motif": core,
                    "shufflon_class": shufflon_class,
                    "call": bool(record["call"]),
                })
            if record["call"]:
                logger.info(
                    "%s: %s shufflon-like locus on %s at %d-%d: %d sites, core %s, %s",
                    sample_id, shufflon_class, contig, start + 1, (start + span - 1) % length + 1,
                    len(sites), core, arch.text,
                )
                if not wrap and min(start, length - start - span) < max_segment:
                    logger.warning(
                        "%s: the locus at %d-%d lies %d bp from an end of %s and may continue "
                        "beyond it. If the sequence is a complete circular replicon, run with "
                        "--circular.",
                        sample_id, start + 1, start + span, min(start, length - start - span), contig,
                    )

    sites_df = pd.DataFrame(site_rows, columns=SITE_COLUMNS)
    clusters_df = pd.DataFrame(cluster_rows, columns=CLUSTER_COLUMNS)
    for frame, columns in ((sites_df, ["call"]), (clusters_df, ["call", "complete", "wraps_origin"])):
        for column in columns:
            frame[column] = frame[column].astype(bool)
    logger.info(
        "Recognition sites: %d cluster(s) of recurring cores, %d called shufflon-like",
        len(clusters_df), int(clusters_df["call"].sum()),
    )
    return sites_df, clusters_df
