"""Tests of recognition-site discovery and the shufflon-like call (step_sites)."""

import random
from types import SimpleNamespace
import pytest
from shufflonfinder import step_sites as ss

CORE = "GTGCCAATCCGGT"


def _rand(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def build_locus(layout, rng, core=CORE, flank=3000):
    """layout: list of site strands and gap lengths, e.g. ['+', 500, '-', 8, '+', ...]."""
    parts = [_rand(rng, flank)]
    for item in layout:
        if isinstance(item, int):
            parts.append(_rand(rng, item))
        else:
            parts.append(core if item == "+" else ss.reverse_complement(core))
    parts.append(_rand(rng, flank))
    return "".join(parts)


def call(seq, gene=None, **kw):
    """Run the caller with a recombinase gene 60 bp to the right of a locus built by build_locus."""
    if gene is None:
        gene = (len(seq) - 3000 + 61, len(seq) - 1800)
    region = SimpleNamespace(sample_id="s", contig="c", cds_start=gene[0], cds_end=gene[1], flank_start=1, flank_end=len(seq))
    sites, clusters = ss.call_recognition_sites([region], {"s": {"c": seq}}, **kw)
    return sites, clusters


def sites_of(layout_strands, gaps, k=13):
    out, pos = [], 1000
    for i, st in enumerate(layout_strands):
        out.append((pos, pos + k, st))
        if i < len(gaps):
            pos += k + gaps[i]
    return out


@pytest.mark.parametrize("strands,gaps,expected", [
    ("+-+-+-+-", [560, 8, 550, 8, 474, 8, 510], "paired"),          # TP114
    ("+-+-++-", [500, 8, 470, 8, 330, 540], "paired"),              # R64
    ("-+-+--+", [540, 330, 8, 470, 8, 500, 8], ""),                 # not units in either orientation
    ("+++-----", [366, 512, 873, 272, 367, 1319, 322], "convergent"),  # CP085531.1
    ("++-", [254, 575], "convergent"),
    ("+--", [575, 254], "convergent"),
    ("+-+-+-", [793, 231, 792, 834, 793], ""),                      # three IS26 copies
    ("+-+", [500, 300], ""),
    ("+++", [300, 300], ""),                                        # direct repeats
    ("---", [300, 300], ""),
    ("++-", [50, 575], ""),                                         # gap neither junction nor segment
    ("+-+", [500, 8], ""),                                          # one segment only
    ("-+-+-", [8, 500, 8, 500], "paired"),                          # cut at a junction on the left
    ("++-+-", [300, 500, 8, 500], "paired"),
    ("+-++-+-++-+-+", [137, 12, 300, 12, 229, 400, 844, 5, 321, 9, 200, 150], ""),
])
def test_architecture(strands, gaps, expected):
    arch = ss.classify_architecture(sites_of(strands, gaps))
    assert arch.shufflon_class == expected, arch.reason


def test_architecture_is_strand_invariant():
    rng = random.Random(1)
    for _ in range(300):
        n = rng.randint(3, 9)
        strands = "".join(rng.choice("+-") for _ in range(n))
        gaps = [rng.choice([8, 12, 150, 400, 900, 60]) for _ in range(n - 1)]
        fwd = sites_of(strands, gaps)
        end = fwd[-1][1] + 1000
        rev = sorted((end - e, end - s, "+" if st == "-" else "-") for s, e, st in fwd)
        a, b = ss.classify_architecture(fwd), ss.classify_architecture(rev)
        assert a.shufflon_class == b.shufflon_class
        if a.shufflon_class:
            assert b.text == _mirror(a.text)


def _mirror(text):
    """Layout of the same locus read on the other strand."""
    flip = {"+": "-", "-": "+"}
    return " ".join(flip.get(tok, tok) for tok in reversed(text.split()))


def _invert(seq, sites, i, j):
    """Recombination between sites i < j of opposite orientation: reverse-complement the interval."""
    lo, hi = sites[i][0], sites[j][1]
    return seq[:lo] + ss.reverse_complement(seq[lo:hi]) + seq[hi:]


@pytest.mark.parametrize("layout,cls,n", [
    (["+", 520, "-", 8, "+", 480, "-", 8, "+", 330, "+", 560, "-"], "paired", 7),
    (["+", 560, "-", 8, "+", 550, "-", 8, "+", 470, "-", 8, "+", 510, "-"], "paired", 8),
    (["+", 366, "+", 512, "+", 873, "-", 272, "-", 367, "-", 600, "-", 322, "-"], "convergent", 8),
    (["+", 254, "+", 575, "-"], "convergent", 3),
])
def test_every_inversion_state_is_called(layout, cls, n):
    rng = random.Random(7)
    seq = build_locus(layout, rng)
    for step in range(40):
        sites, clusters = call(seq)
        called = clusters[clusters["call"]]
        assert len(called) == 1, (step, clusters[["site_architecture", "reason"]].to_dict("records"))
        row = called.iloc[0]
        assert row["shufflon_class"] == cls and row["n_sites"] == n, (step, row["site_architecture"])
        found = ss.find_core_occurrences(seq, CORE, 0, len(seq))
        pairs = [(i, j) for i in range(len(found)) for j in range(i + 1, len(found)) if found[i][2] != found[j][2]]
        i, j = rng.choice(pairs)
        seq = _invert(seq, found, i, j)


def test_call_is_identical_on_the_reverse_complement():
    rng = random.Random(3)
    for layout in (["+", 520, "-", 8, "+", 480, "-", 8, "+", 330, "+", 560, "-"],
                   ["+", 366, "+", 512, "+", 873, "-", 272, "-", 367, "-"]):
        seq = build_locus(layout, rng)
        _, a = call(seq)
        _, b = call(ss.reverse_complement(seq), gene=(1801, 2940))
        a, b = a[a["call"]].iloc[0], b[b["call"]].iloc[0]
        assert (a["shufflon_class"], a["n_sites"], a["core_motif"]) == (b["shufflon_class"], b["n_sites"], b["core_motif"])
        assert b["site_architecture"] == _mirror(a["site_architecture"])
        assert a["start"] == len(seq) - b["end"]


def test_core_is_the_longest_motif_shared_by_all_sites():
    rng = random.Random(5)
    core = "TTGCCAATCCGGTGTGTGG"
    seq = build_locus(["+", 400, "+", 300, "-", 350, "-"], rng, core=core)
    _, clusters = call(seq)
    row = clusters[clusters["call"]].iloc[0]
    assert core in row["core_motif"] and len(row["core_motif"]) <= len(core) + 3


def test_site_with_a_shorter_match_is_still_found():
    rng = random.Random(11)
    seq = build_locus(["+", 520, "-", 8, "+", 480, "-", 8, "+", 500, "-"], rng)
    occ = ss.find_core_occurrences(seq, CORE, 0, len(seq))
    last = occ[-1]                                   # '-' site: change the last 2 bases of the core
    seq = seq[:last[0]] + "TT" + seq[last[0] + 2:last[1]] + seq[last[1]:]
    _, clusters = call(seq)
    row = clusters[clusters["call"]].iloc[0]
    assert row["n_sites"] == 6 and len(row["core_motif"]) == 11


def test_three_copies_of_a_10mer_are_not_enough():
    rng = random.Random(13)
    seq = build_locus(["+", 400, "+", 300, "-"], rng, core="GCCAATCCGG")
    _, clusters = call(seq)
    assert not clusters["call"].any()
    row = clusters[clusters["core_motif"].str.contains("GCCAATCCGG|CCGGATTGGC")].iloc[0]
    assert "chance" in row["reason"]
    assert 0.02 < ss.chance_expectation("ACGTACGTAC", 3) < 0.2
    assert ss.chance_expectation("ACGTACGTACGTA", 3) < 1e-4


def test_dispersed_repeat_is_not_called():
    rng = random.Random(17)
    core = "ATGCCGTCTGAAGG"
    seq = build_locus(["+", 400, "+", 300, "-", 350, "-"], rng, core=core)
    _, clusters = call(seq, novel_cores=True)
    assert clusters["call"].any()
    extra = "".join(_rand(rng, 4000) + (core if i % 2 else ss.reverse_complement(core)) for i in range(12))
    _, clusters = call(seq + extra, gene=(len(seq) - 2939, len(seq) - 1800), novel_cores=True)
    assert not clusters["call"].any()
    assert clusters["reason"].str.contains("dispersed").any()


def test_copies_of_a_long_duplicated_element_are_not_sites():
    rng = random.Random(19)
    element = _rand(rng, 400)
    seq = _rand(rng, 2000) + element + _rand(rng, 500) + element + _rand(rng, 600) + ss.reverse_complement(element) + _rand(rng, 2000)
    _, clusters = call(seq, gene=(len(seq) - 1939, len(seq) - 800))
    assert not clusters["call"].any()
    assert clusters["reason"].str.contains("duplicated").any()


def test_transposon_like_ends_are_not_called():
    rng = random.Random(23)
    tir = "GGCACTGTTGCAAA"
    seq = build_locus(["+", 793, "-", 231, "+", 792, "-", 834, "+", 793, "-"], rng, core=tir)
    _, clusters = call(seq)
    assert not clusters["call"].any()


def test_palindromic_core_occurrences_have_no_strand():
    seq = "A" * 50 + "GGATCGATCC" + "T" * 50
    assert ss.find_core_occurrences(seq, "GGATCGATCC", 0, len(seq)) == [(50, 60, ".")]


def test_duplicated_segments_do_not_hide_a_shufflon():
    """Two segments of a shufflon can be copies of each other; the sites still count once each."""
    rng = random.Random(29)
    rc = ss.reverse_complement
    seg_a, seg_b = _rand(rng, 400), _rand(rng, 450)
    seq = (_rand(rng, 3000) + CORE + seg_a + rc(CORE) + _rand(rng, 8) + CORE + seg_a + rc(CORE)
           + _rand(rng, 8) + CORE + seg_b + rc(CORE) + _rand(rng, 3000))
    _, clusters = call(seq)
    row = clusters[clusters["call"]].iloc[0]
    assert row["shufflon_class"] == "paired" and row["n_sites"] == 6
    assert row["n_distinct_sites"] == 4 and row["longest_shared_repeat"] > 105


def test_recombinase_gene_must_flank_the_site_array():
    rng = random.Random(31)
    seq = build_locus(["+", 400, "+", 500, "-", 350, "-"], rng)
    end = len(seq) - 3000
    assert call(seq)[1]["call"].any()
    _, far = call(seq, gene=(end + 1501, end + 2600))
    assert not far["call"].any() and "no recombinase gene within" in far.iloc[0]["reason"]
    _, inside = call(seq, gene=(3200, 3900))
    assert not inside["call"].any() and "within the site array" in inside.iloc[0]["reason"]
    _, edge = call(seq, gene=(end - 29, end + 1100))        # gene overlaps the last site by 30 bp
    assert edge["call"].any()


def test_outer_site_of_a_terminal_junction_is_not_counted():
    arch = ss.classify_architecture(sites_of("-+-+", [8, 500, 8]))       # hairpin, segment, hairpin
    assert arch.shufflon_class == "" and arch.counted == [False, True, True, False]
    arch = ss.classify_architecture(sites_of("+-+", [500, 8]))           # one segment and half a junction
    assert arch.shufflon_class == "" and arch.counted == [True, True, False]
    arch = ss.classify_architecture(sites_of("-+-+-", [8, 500, 8, 500]))
    assert arch.shufflon_class == "paired" and arch.counted == [False, True, True, True, True]
    # four hairpins 900 bp apart (plasmid TP114, core TGACCTATTAT): junctions at both ends
    arch = ss.classify_architecture(sites_of("-+-+-+-+", [8, 900, 8, 900, 8, 900, 8]))
    assert arch.shufflon_class == "" and "hairpins" in arch.reason


def test_overlapping_calls_are_reported_once():
    """Related segments make further motifs recur inside a shufflon; only the main locus is called."""
    rng = random.Random(37)
    rc = ss.reverse_complement
    other = "AGGCTGGGATAATGGC"
    seg = lambda n: _rand(rng, n) + other + _rand(rng, n)
    seq = (_rand(rng, 3000) + CORE + seg(150) + CORE + seg(170) + rc(CORE) + rc(seg(160)) + rc(CORE)
           + _rand(rng, 3000))
    _, clusters = call(seq)
    assert clusters["call"].sum() == 1
    assert clusters[clusters["call"]].iloc[0]["core_motif"].find("GCCAATCCGG") >= 0 or \
        clusters[clusters["call"]].iloc[0]["n_sites"] == 4


def _rotate(seq, cut):
    return seq[cut:] + seq[:cut]


@pytest.mark.parametrize("layout,cls,n", [
    (["+", 520, "-", 8, "+", 480, "-", 8, "+", 330, "+", 560, "-"], "paired", 7),
    (["+", 366, "+", 512, "+", 873, "-", 272, "-", 367, "-"], "convergent", 6),
])
def test_locus_split_by_the_start_of_a_circular_sequence(layout, cls, n):
    rng = random.Random(41)
    seq = build_locus(layout, rng, flank=6000)
    length = len(seq)
    gene = (length - 6000 + 61, length - 4800)                # 1-based, 60 bp right of the locus
    truth = ss.find_core_occurrences(seq, CORE, 0, length)
    for cut in (truth[2][0] + 5, truth[1][1] + 100, truth[-1][1] + 20, 6000 - 300):
        rot = _rotate(seq, cut)
        shifted = sorted(((a - cut) % length, st) for a, b, st in truth)
        g = ((gene[0] - 1 - cut) % length + 1, (gene[1] - 1 - cut) % length + 1)
        if g[0] > g[1]:
            continue                                           # gene itself split: not testable
        sites, clusters = call(rot, gene=g, circular=True)
        row = clusters[clusters["call"]].iloc[0]
        assert (row["shufflon_class"], row["n_sites"]) == (cls, n), (cut, row["site_architecture"])
        called = sites[sites["call"]]
        assert sorted(called["SiteStart"] % length) == [p for p, _ in shifted]
        expect_wrap = any(a > b for a, b in zip(called["SiteStart"], called["SiteStart"][1:]))
        assert bool(row["wraps_origin"]) == expect_wrap
        if expect_wrap:
            assert row["start"] > row["end"]
            assert row["distance_to_contig_end"] == 0
            _, linear = call(rot, gene=g)
            assert not (linear["call"] & (linear["n_sites"] == n)).any()


def test_circular_search_reports_each_locus_once():
    rng = random.Random(43)
    seq = build_locus(["+", 400, "+", 500, "-", 350, "-"], rng, flank=4000)
    gene = (len(seq) - 4000 + 61, len(seq) - 2800)
    a = call(seq, gene=gene)[1]
    b = call(seq, gene=gene, circular=True)[1]
    assert a["call"].sum() == b["call"].sum() == 1
    assert a[a["call"]].iloc[0]["start"] == b[b["call"]].iloc[0]["start"]
    assert not b[b["call"]].iloc[0]["wraps_origin"]


def test_circular_search_keeps_a_locus_called_on_the_linear_sequence():
    """Overlapping ends of an assembly put a second copy of the last site across the first base."""
    rng = random.Random(59)
    locus = build_locus(["+", 520, "-", 8, "+", 480, "-"], rng, flank=0)
    seq = locus[-13:] + _rand(rng, 6000) + locus + _rand(rng, 8)
    lo = 13 + 6000                                             # 0-based start of the locus
    gene = (lo - 60 - 1100 + 1, lo - 60)                       # 60 bp left of the locus
    linear = call(seq, gene=gene)[1]
    circular = call(seq, gene=gene, circular=True)[1]
    for table in (linear, circular):
        row = table[table["call"]].iloc[0]
        assert (row["start"], row["n_sites"], row["site_architecture"]) == (lo, 4, "+ S - J + S -")
        assert not row["wraps_origin"] and row["distance_to_contig_end"] == 8
    assert circular["call"].sum() == 1


def test_default_distance_to_the_recombinase_gene():
    rng = random.Random(53)
    seq = build_locus(["+", 400, "+", 500, "-", 350, "-"], rng)
    end = len(seq) - 3000
    assert call(seq, gene=(end + 951, end + 2000))[1]["call"].any()
    _, far = call(seq, gene=(end + 1101, end + 2200))
    assert not far["call"].any() and "within 1000 bp" in far.iloc[0]["reason"]
    _, strict = call(seq, gene=(end + 601, end + 1700), max_recombinase_distance=500)
    assert not strict["call"].any() and "within 500 bp" in strict.iloc[0]["reason"]


@pytest.mark.parametrize("core,family", [
    ("GTGCCAATCCGGT", "Rci"),            # R64, TP114
    ("ACCGGATTGGCAC", "Rci"),            # the same on the other strand
    ("TTGTCAATCCGG", "Rci"),
    ("TTGCCAATCC", "Rci"),               # CP085531.1: the sites differ after CAATCC
    ("AATCCGGTAC", "Rci"),               # a site differs before AATCCGG
    ("TTAATCCGAACAA", ""),               # end of an IS30 copy
    ("CATACCGCAGTCAA", ""),              # RepFIB iteron
    ("GGCACTGTTGCAAA", ""),              # IS26 terminal repeat
])
def test_site_family(core, family):
    assert ss.site_family(core) == family


def test_core_of_no_known_family_is_called_only_on_request():
    rng = random.Random(61)
    iteron = "CATACCGCAGTCAA"
    three = build_locus(["+", 400, "+", 1000, "-"], rng, core=iteron)
    _, clusters = call(three)
    assert not clusters["call"].any() and "known recognition-site family" in clusters.iloc[0]["reason"]
    assert clusters.iloc[0]["site_family"] == "novel"
    _, clusters = call(three, novel_cores=True)
    assert not clusters["call"].any() and "needs 4" in clusters.iloc[0]["reason"]
    four = build_locus(["+", 400, "+", 500, "-", 350, "-"], rng, core=iteron)
    assert not call(four)[1]["call"].any()
    _, clusters = call(four, novel_cores=True)
    row = clusters[clusters["call"]].iloc[0]
    assert (row["n_sites"], row["shufflon_class"], row["site_family"]) == (4, "convergent", "novel")
    # the same layouts with an Rci core are called without the option
    for layout, n in ((["+", 400, "+", 1000, "-"], 3), (["+", 400, "+", 500, "-", 350, "-"], 4)):
        _, clusters = call(build_locus(layout, rng))
        row = clusters[clusters["call"]].iloc[0]
        assert (row["n_sites"], row["site_family"]) == (n, "Rci")


def test_sites_in_rna_genes_are_not_called():
    rng = random.Random(47)
    seq = build_locus(["+", 400, "+", 500, "-", 350, "-"], rng, core="GCTCTCCCAACTGAGCTA")
    assert call(seq, novel_cores=True)[1]["call"].any()
    occ = ss.find_core_occurrences(seq, "GCTCTCCCAACTGAGCTA", 0, len(seq))
    mask = {("s", "c"): [(a - 30, b + 30) for a, b, _ in occ]}
    _, clusters = call(seq, masked=mask, novel_cores=True)
    assert not clusters["call"].any() and "RNA genes" in clusters.iloc[0]["reason"]


def test_palindromic_site_is_reported_once():
    # the 14-bp palindrome TTTCGTATACGAAA contains TTTCGTATACGAA on both strands
    filler = "GCGCGGCCAGTCAGTCCGGA"
    seq = filler * 3 + "TTTCGTATACGAAA" + filler * 10 + "TTTCGTATACGAAA" + filler * 3
    hits = ss.find_core_occurrences(seq, "TTTCGTATACGAA", 0, len(seq))
    assert [(e - s, st) for s, e, st in hits] == [(14, "."), (14, ".")]


def test_sequences_are_looked_up_per_sample():
    """Two samples with the same contig name must not read each other's sequence."""
    rng = random.Random(53)
    with_locus = build_locus(["+", 400, "+", 500, "-", 350, "-"], rng)
    without = _rand(rng, len(with_locus))
    gene = (len(with_locus) - 3000 + 61, len(with_locus) - 1800)
    regions = [SimpleNamespace(sample_id=sid, contig="c", cds_start=gene[0], cds_end=gene[1],
                               flank_start=1, flank_end=len(with_locus)) for sid in ("A", "B")]
    _, clusters = ss.call_recognition_sites(regions, {"A": {"c": with_locus}, "B": {"c": without}})
    assert set(clusters[clusters["call"]]["sample_id"]) == {"A"}
