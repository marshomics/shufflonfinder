"""Unit tests for coordinate handling, core-motif derivation, recognition-site
calling and window classification.  No external tools are needed."""
import random

import pandas as pd
import pytest

from shufflonfinder import step_gff, step_phava
from shufflonfinder.step_gff import Feature
from shufflonfinder.step_hmmsearch import parse_hmmsearch_tblout

RC = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s[::-1].translate(RC)


# The seven 19-bp sfx repeats of R64 (GenBank AP005147.1), on their own strand
R64_SITES = [
    ("GTGCCAATCCGGTACCTGG", "+"), ("GTGCCAATCCGGTACCTGG", "-"),
    ("GTGCCAATCCGGTCGGTGG", "+"), ("GTGCCAATCCGGTACCTGG", "-"),
    ("GTGCCAATCCGGTACTTGG", "+"), ("GTGCCAATCCGGTACGTGG", "+"),
    ("GTGCCAATCCGGTACGTGG", "-"),
]
CORE = "GTGCCAATCCGGT"


def synthetic_shufflon(seed=1, flank=600, spacers=(506, 8, 474, 8, 310, 536)):
    """Random DNA carrying the R64 site layout (+ - + - + + -)."""
    rng = random.Random(seed)

    def rnd(n):
        while True:
            s = "".join(rng.choice("ACGT") for _ in range(n))
            if "GTGCCAATCC" not in s and "GGATTGGCAC" not in s:
                return s

    seq = rnd(flank)
    sites = []
    for i, (site, strand) in enumerate(R64_SITES):
        start = len(seq)
        seq += site if strand == "+" else rc(site)
        sites.append((start, start + 19, strand))
        if i < len(spacers):
            seq += rnd(spacers[i])
    seq += rnd(flank)
    return seq, sites


def pair_row(seq, left, right, cluster="S_cluster_1", sample="S", contig="c1"):
    (ls, le), (rs, re_) = left, right
    return {
        "IR_Chr": contig, "LeftIRStart": ls, "LeftIRStop": le,
        "RightIRStart": rs, "RightIRStop": re_,
        "LeftIRSequence": seq[ls:le], "RightIRSequence": seq[rs:re_],
        "InvertibleSequence": seq[le:rs], "PercentIdentity": 100.0,
        "sample_id": sample, "cluster_id": cluster,
    }


# --------------------------------------------------------------------------
# einverted parsing and coordinate conventions
# --------------------------------------------------------------------------

def test_parse_einverted_outfile(tmp_path):
    out = tmp_path / "e.outfile"
    out.write_text(
        "\n"
        "S__LOC_1: Score 95: 19/19 (100%) matches, 0 gaps\n"
        "      11 gtgccaatccggtacctgg 29      \n"
        "         |||||||||||||||||||\n"
        "     560 cacggttaggccatggacc 542     \n"
        "\n"
        "odd:name__LOC_2: Score 56: 13/14 ( 92%) matches, 0 gaps\n"
        "    2189 tcggcggaacggtc 2202    \n"
        "         ||||||||| ||||\n"
        "    2507 agccgcctttccag 2494    \n"
    )
    irs = step_phava._parse_einverted_outfile(str(out))
    assert irs == [
        ("S__LOC_1", 10, 29, 541, 560),
        ("odd:name__LOC_2", 2188, 2202, 2493, 2507),
    ]


def test_arm_length_filter_is_exact():
    def df(arm):
        return pd.DataFrame([{
            "LeftIRStart": 100, "LeftIRStop": 100 + arm,
            "RightIRStart": 500, "RightIRStop": 500 + arm, "PercentIdentity": 100.0,
        }])
    assert len(step_phava.filter_ir_table(df(13), min_arm_length=13)) == 1
    assert len(step_phava.filter_ir_table(df(12), min_arm_length=13)) == 0
    assert len(step_phava.filter_ir_table(df(35), max_arm_length=35)) == 1
    assert len(step_phava.filter_ir_table(df(36), max_arm_length=35)) == 0


def test_ir_gff_is_one_based_and_round_trips(tmp_path):
    seq, sites = synthetic_shufflon()
    row = pair_row(seq, sites[0][:2], sites[1][:2])
    files = step_gff.ir_to_gff(pd.DataFrame([row]), str(tmp_path))
    lines = [l.rstrip("\n").split("\t") for l in open(files["S"])]
    assert all("\r" not in "".join(l) for l in lines)
    # GFF start is 1-based: 0-based start + 1; end unchanged
    assert (int(lines[0][3]), int(lines[0][4])) == (sites[0][0] + 1, sites[0][1])
    assert (int(lines[1][3]), int(lines[1][4])) == (sites[1][0] + 1, sites[1][1])
    # the GFF coordinates address exactly the arm sequence
    assert seq[int(lines[0][3]) - 1:int(lines[0][4])] == row["LeftIRSequence"]
    # round trip through the merged-GFF parser restores 0-based half-open
    merged = tmp_path / "m.gff"
    merged.write_text("".join("\t".join(l) + "\n" for l in lines) + "##FASTA\n>c1\n" + seq + "\n")
    ir_by, _, _, _, seqs = step_gff.parse_gff_with_fasta(str(merged))
    f = ir_by["c1"][0]
    assert (f.start, f.end) == sites[0][:2]
    assert seqs["c1"][f.start:f.end] == row["LeftIRSequence"]


def test_hmm_cds_containment_uses_matching_coordinates():
    from shufflonfinder.step_flanking import FlankingRegion
    region = FlankingRegion("S__P1", "S", ["PF00589"], "P1", "c1", 101, 400, 1, 900, "")
    def df(ls):
        return pd.DataFrame([{
            "sample_id": "S", "IR_Chr": "c1", "LeftIRStart": ls, "LeftIRStop": ls + 15,
            "RightIRStart": 600, "RightIRStop": 615,
        }])
    # CDS 101..400 (1-based) == [100, 400) 0-based: an arm starting at 100 is inside
    assert len(step_phava.filter_irs_in_hmm_hits(df(100), [region])) == 0
    assert len(step_phava.filter_irs_in_hmm_hits(df(99), [region])) == 1


def test_feature_overlap_is_half_open():
    a = Feature("c", ".", "x", 0, 10, "+", "")
    b = Feature("c", ".", "x", 10, 20, "+", "")
    c = Feature("c", ".", "x", 9, 20, "+", "")
    assert not a.overlaps(b) and a.distance_to(b) == 0
    assert a.overlaps(c)
    assert a.distance_to(Feature("c", ".", "x", 15, 20, "+", "")) == 5


def test_tblout_profile_name_with_double_underscore_in_sample(tmp_path):
    p = tmp_path / "my__sample__PF00589.tblout"
    p.write_text("# comment\n")
    assert list(parse_hmmsearch_tblout(str(p), "my__sample")["hmm_profile"]) == []
    p.write_text(
        "prot1 - Phage_integrase PF00589.28 1e-30 100.0 0.0 1e-30 99.0 0.0 1.0 1 0 0 1 1 1 1 some description\n"
    )
    df = parse_hmmsearch_tblout(str(p), "my__sample")
    assert list(df["hmm_profile"]) == ["PF00589"]


def test_hmm_profiles_survive_gff_round_trip(tmp_path):
    """All matching profiles must reach the summary table (';' is the GFF3
    attribute separator, so a ';'-joined list was truncated to its first item)."""
    from shufflonfinder.sample_sheet import Sample
    gff = tmp_path / "s.gff"
    gff.write_text("c1\tProdigal\tCDS\t101\t400\t.\t+\t0\tID=P1;product=recombinase\n")
    hits = pd.DataFrame({
        "target_name": ["P1", "P1", "P1"], "genome": ["S"] * 3,
        "hmm_profile": ["PF00589", "SSF56349", "G3DSA_1.10.443.10"],
    })
    files = step_gff.hmm_hits_to_gff(hits, [Sample("S", gff_path=str(gff))], str(tmp_path / "out"))
    attrs = open(files["S"]).read().rstrip("\n").split("\t")[8]
    parsed = step_gff._parse_gff_attributes(attrs)
    assert parsed["hmm_profiles"] == "G3DSA_1.10.443.10,PF00589,SSF56349"
    assert all("=" in part for part in attrs.split(";"))
    feat = Feature("c1", "shufflonfinder", "hmm_hit", 100, 400, "+", attrs)
    cds = Feature("c1", "Prodigal", "CDS", 100, 400, "+", "ID=P1;product=recombinase")
    win = step_gff.ShufflonWindow("S", "w1", "c1", 0, 500, 1, cds_features=[cds], hmm_hit_features=[feat])
    df = step_gff.shufflon_windows_to_tsv([win], str(tmp_path / "summary.tsv"))
    assert df.loc[0, "hmm_profiles"] == "G3DSA_1.10.443.10;PF00589;SSF56349"
    assert bool(df.loc[0, "is_hmm_hit"])


def test_contig_names_are_mapped_back(tmp_path):
    from shufflonfinder.step_prokka import map_contig_names
    orig = tmp_path / "in.fa"
    orig.write_text(">tiny\n" + "A" * 150 + "\n>plasmid_A some description\n" + "ACGT" * 100 + "\n>chrB\n" + "AC" * 300 + "\n")
    prok = tmp_path / "out.fna"
    prok.write_text(">gnl|Prokka|X_1\n" + "ACGT" * 100 + "\n>gnl|Prokka|X_2\n" + "AC" * 300 + "\n")
    assert map_contig_names(str(orig), str(prok)) == {
        "gnl|Prokka|X_1": "plasmid_A", "gnl|Prokka|X_2": "chrB",
    }
    # lengths that do not agree give no mapping rather than a wrong one
    prok.write_text(">gnl|Prokka|X_1\n" + "ACGT" * 99 + "\n>gnl|Prokka|X_2\n" + "AC" * 300 + "\n")
    assert map_contig_names(str(orig), str(prok)) == {}


# --------------------------------------------------------------------------
# core motif
# --------------------------------------------------------------------------

def test_core_from_r64_pairs():
    pairs = [
        ("GTGCCAATCCGGTACCTGGA", "TCCAGGTACCGGATTGGCAC"),
        ("TGGCCTACGTGCCAATCCGGT", "ACCGGATTGGCACGTAGGCCA"),
        ("CGTGCCAATCCGGTACGTGG", "CCACGTACCGGATTGGCACG"),
    ]
    core, support = step_phava._derive_core_motif(pairs)
    assert step_phava._canonical(core) == step_phava._canonical(CORE)
    assert support == 3


def test_core_is_strand_independent_and_tolerates_outliers():
    # R621a: one pair has its left arm on the + site, two on - sites,
    # plus an unrelated chance IR pair in the same cluster.
    pairs = [
        ("CGTGCCAATCCGGTACCTGGA", "TCCAGGTACCGGATTGGCACG"),
        ("CCAGGTACCGGATTGGCACGTAGGCCAG", "CTGGCCTACGTGCCAATCCGGTACCTGG"),
        ("CCAAGTACCGGATTGGCAC", "GTGCCAATCCGGTACGTGG"),
        ("TTTTCCGTTTACGCTG", "CAGCGTTAAAGGAAAA"),
    ]
    core, support = step_phava._derive_core_motif(pairs)
    # These three pairs happen to share 15 bp (core + "AC"); trimming to the
    # motif common to ALL sites is done later by _maximise_site_count.
    assert CORE in core or CORE in step_phava._reverse_complement(core)
    assert support == 3


def test_core_is_trimmed_to_motif_shared_by_most_sites():
    seq, sites = synthetic_shufflon()
    start, end = sites[0][0] - 100, sites[-1][1] + 100
    # a 15-bp core shared by only some sites must shrink to the 13-bp core
    trimmed = step_phava._maximise_site_count(seq, "GTGCCAATCCGGTAC", start, end, min_core=10)
    assert trimmed == CORE
    assert len(step_phava._find_core_occurrences(seq, trimmed, start, end)) == 7
    # a core that already matches every site is left alone
    assert step_phava._maximise_site_count(seq, CORE, start, end, min_core=10) == CORE


def test_no_core_for_unrelated_pairs():
    pairs = [
        ("CCGACGTCGGTAA", "TTATCGACGTCGG"),
        ("TTTTCCGTTTACGCTG", "CAGCGTTAAAGGAAAA"),
        ("AGAAGTGTTGGTGATAATGA", "TCATTATCCCCAGAACTTCT"),
    ]
    assert step_phava._derive_core_motif(pairs) == ("", 0)


# --------------------------------------------------------------------------
# recognition sites
# --------------------------------------------------------------------------

def test_all_sites_recovered_from_three_pairs():
    seq, sites = synthetic_shufflon()
    # pairs as einverted reports them for R64: (1,2), (3,4), (6,7); site 5 unpaired
    rows = [pair_row(seq, sites[a][:2], sites[b][:2]) for a, b in ((0, 1), (2, 3), (5, 6))]
    ir_df, sites_df = step_phava.refine_sfx_sites(pd.DataFrame(rows), {"S": {"c1": seq}})
    assert len(ir_df) == 3
    got = [(r.SiteStart, r.SiteStop, r.Strand) for r in sites_df.sort_values("SiteStart").itertuples()]
    expected = [
        (s, s + len(CORE), st) if st == "+" else (e - len(CORE), e, st)
        for s, e, st in sites
    ]
    assert got == expected
    assert set(sites_df["core_motif"]) == {CORE}
    assert list(sites_df.sort_values("SiteStart")["in_einverted_arm"]) == [True, True, True, True, False, True, True]


def test_core_orientation_follows_leftmost_site():
    seq, sites = synthetic_shufflon()
    # use only pairs whose LEFT arm is a (-) site: (2,3) and (4,6)
    rows = [pair_row(seq, sites[a][:2], sites[b][:2]) for a, b in ((1, 2), (3, 5))]
    _, sites_df = step_phava.refine_sfx_sites(pd.DataFrame(rows), {"S": {"c1": seq}})
    sites_df = sites_df.sort_values("SiteStart")
    assert list(sites_df["Strand"]) == [st for _, _, st in sites]
    assert set(sites_df["core_motif"]) == {CORE}


def test_palindromic_site_is_reported_once():
    # the 14-bp palindrome TTTCGTATACGAAA contains TTTCGTATACGAA on both strands
    filler = "GCGCGGCCAGTCAGTCCGGA"
    seq = filler * 3 + "TTTCGTATACGAAA" + filler * 10 + "TTTCGTATACGAAA" + filler * 3
    hits = step_phava._find_core_occurrences(seq, "TTTCGTATACGAA", 0, len(seq))
    assert [(e - s, st) for s, e, st in hits] == [(14, "."), (14, ".")]
    assert all(seq[s:e] == "TTTCGTATACGAAA" for s, e, _ in hits)


def test_empty_ir_table_round_trips(tmp_path):
    """A sample with a recombinase hit but no inverted repeat must not crash."""
    df = step_phava.irs_to_dataframe([])
    assert list(df.columns) == step_phava.IR_COLUMNS and df.empty
    step_phava.export_irs_tsv(df, str(tmp_path))
    assert step_phava.load_ir_table(str(tmp_path)).empty
    # an entirely empty file, as written by earlier versions
    (tmp_path / "data" / "IRs.tsv").write_text("\n")
    assert step_phava.load_ir_table(str(tmp_path)).empty
    out = tmp_path / "IRs_remapped.tsv"
    combined = step_phava.combine_ir_tables([(str(tmp_path), "S", [])], str(out))
    assert combined.empty and "sample_id" in combined.columns
    assert pd.read_csv(out, sep="\t").empty


def test_seed_only_pairs_seed_the_core_but_are_not_reported():
    seq, sites = synthetic_shufflon()
    # one ordinary pair (sites 6,7) plus one long pair bridging sites 2-3 / 4-5,
    # as einverted reports for the reverse complement of R64
    rows = [pair_row(seq, sites[5][:2], sites[6][:2])]
    bridge = pair_row(seq, (sites[1][0], sites[2][1]), (sites[3][0], sites[4][1]))
    rows.append(bridge)
    df = pd.DataFrame(rows)
    df["seed_only"] = [False, True]
    ir_df, sites_df = step_phava.refine_sfx_sites(df, {"S": {"c1": seq}})
    assert len(ir_df) == 1 and "seed_only" not in ir_df.columns
    assert len(sites_df) == 7
    assert list(sites_df.sort_values("SiteStart")["Strand"]) == [st for _, _, st in sites]


def test_clusters_resolving_to_the_same_sites_are_merged():
    seq, sites = synthetic_shufflon()
    rows = [
        pair_row(seq, sites[0][:2], sites[1][:2], cluster="S_cluster_1"),
        pair_row(seq, (sites[0][0], sites[0][0] + 13), (sites[1][1] - 13, sites[1][1]), cluster="S_cluster_1"),
        pair_row(seq, sites[5][:2], sites[6][:2], cluster="S_cluster_2"),
        pair_row(seq, (sites[5][0], sites[5][0] + 13), (sites[6][1] - 13, sites[6][1]), cluster="S_cluster_2"),
    ]
    ir_df, sites_df = step_phava.refine_sfx_sites(pd.DataFrame(rows), {"S": {"c1": seq}})
    assert set(ir_df["cluster_id"]) == {"S_cluster_1"}
    assert set(sites_df["cluster_id"]) == {"S_cluster_1"}
    assert len(sites_df) == 7
    assert sites_df[["SiteStart", "SiteStop"]].drop_duplicates().shape[0] == 7
    # sites covered by arms of either original cluster are flagged
    flags = list(sites_df.sort_values("SiteStart")["in_einverted_arm"])
    assert flags == [True, True, False, False, False, True, True]


def test_sequences_are_looked_up_per_sample():
    seq_a, sites_a = synthetic_shufflon(seed=1)
    seq_b, sites_b = synthetic_shufflon(seed=2, flank=900)
    rows = [pair_row(seq_a, sites_a[a][:2], sites_a[b][:2], cluster="A_cluster_1", sample="A") for a, b in ((0, 1), (2, 3))]
    rows += [pair_row(seq_b, sites_b[a][:2], sites_b[b][:2], cluster="B_cluster_1", sample="B") for a, b in ((0, 1), (2, 3))]
    # both samples use the same contig name
    _, sites_df = step_phava.refine_sfx_sites(
        pd.DataFrame(rows), {"A": {"c1": seq_a}, "B": {"c1": seq_b}},
    )
    assert sites_df.groupby("sample_id").size().to_dict() == {"A": 7, "B": 7}
    for sample, seq in (("A", seq_a), ("B", seq_b)):
        sub = sites_df[sites_df["sample_id"] == sample]
        for r in sub.itertuples():
            assert seq[r.SiteStart:r.SiteStop] in (CORE, rc(CORE))
    # a sequence that does not match the IR table is an error, not a silent wrong answer
    with pytest.raises(ValueError):
        step_phava.refine_sfx_sites(pd.DataFrame(rows), {"A": {"c1": seq_b}, "B": {"c1": seq_b}})


# --------------------------------------------------------------------------
# classification and segments
# --------------------------------------------------------------------------

def site_features(layout):
    return [
        Feature("c1", "motif_search", "recognition_site", s, e, st,
                f"ID=recognition_site_{i:02d};core_motif={CORE};cluster_id=S_cluster_1")
        for i, (s, e, st) in enumerate(layout, start=1)
    ]


def test_segments_match_r64_annotation():
    # curated R64 19-bp repeats, reduced to the 13-bp core (0-based half-open)
    layout = [(103207, 103220, "+"), (103719, 103732, "-"), (103740, 103753, "+"),
              (104220, 104233, "-"), (104241, 104254, "+"), (104570, 104583, "+"),
              (105131, 105144, "-")]
    segs = step_gff._segments_from_sites(site_features(layout))
    # GenBank: B 103208..103732, C 103741..104233, D 104242..104589, A 104571..105144
    assert [(a + 1, b) for a, b in segs] == [
        (103208, 103732), (103741, 104233), (104242, 104583), (104571, 105144),
    ]


def layout_from(pattern):
    """Build site coordinates from a pattern such as '+ 500 - 8 + 500 -'."""
    tokens = pattern.split()
    pos, out = 0, []
    for i in range(0, len(tokens), 2):
        out.append((pos, pos + 13, tokens[i]))
        pos += 13 + (int(tokens[i + 1]) if i + 1 < len(tokens) else 0)
    return out


@pytest.mark.parametrize("pattern,expected", [
    ("+ 548 - 8 + 543 - 8 + 467 - 8 + 516 -", "sites"),   # TP114
    ("+ 499 - 8 + 467 - 8 + 316 + 548 -", "sites"),       # R64
    ("+ 495 - 314 - 8 + 467 - 8 + 548 -", "sites"),       # R621a
    ("+ 548 - 8 + 543 -", "sites"),                       # pHNSHP45 (two segments)
    ("+ 8 - 467 + 8 - 516 +", "sites"),                   # shufflon cut at a contig end
    ("+ 560 -", ""),                                      # a single inverton
    ("+ 560 - 300 +", ""),                                # no junction
    ("+ 560 + 8 + 560 +", ""),                            # direct repeats
    ("+ 500 - 8 + 500 +", ""),                            # right end points outward
    ("+ 4 - 454 + 524 -", ""),                            # hairpin pair + 2 copies (Neisseria DUS)
    ("+ 47 - 8 + 46 - 84 +", ""),                         # short interspersed repeats
    ("+ 500 - 8 + 500 - 8 - 500 -", ""),                  # junction of two same-strand sites
    ("+ 500 - 8 +", ""),                                  # one segment only
    # twelve dispersed DNA-uptake sequences with one hairpin pair (N. meningitidis MC58)
    ("+ 8 - 454 + 528 - 1334 + 458 - 1396 + 1071 + 490 - 244 + 637 - 199 +", ""),
    ("+ 500 - 8 + 500 + 500 + 500 -", ""),                # two single-site boundaries, one junction
])
def test_site_based_classification(pattern, expected):
    assert step_gff._shufflon_evidence([], site_features(layout_from(pattern))) == expected


def test_classification_is_strand_invariant():
    for pattern in ("+ 548 - 8 + 543 - 8 + 467 - 8 + 516 -", "+ 499 - 8 + 467 - 8 + 316 + 548 -",
                    "+ 8 - 467 + 8 - 516 +", "+ 4 - 454 + 524 -", "+ 500 - 8 + 500 +",
                    "+ 8 - 454 + 528 - 1334 + 458 - 1396 + 1071 + 490 - 244 + 637 - 199 +"):
        layout = layout_from(pattern)
        total = layout[-1][1]
        flipped = sorted((total - e, total - s, "+" if st == "-" else "-") for s, e, st in layout)
        # also under a global relabelling of the core orientation
        relabelled = [(s, e, "+" if st == "-" else "-") for s, e, st in layout]
        ref = step_gff._shufflon_evidence([], site_features(layout))
        assert step_gff._shufflon_evidence([], site_features(flipped)) == ref
        assert step_gff._shufflon_evidence([], site_features(relabelled)) == ref


def test_no_shared_core_is_never_shufflon_like():
    arms = [Feature("c1", "einverted", "inverted_repeat", p, p + 15, "+" if i % 2 == 0 else "-",
                    f"ID=inverted_repeat_{i // 2 + 1:02d}_{'FOR' if i % 2 == 0 else 'REV'};"
                    f"Name=inverted_repeat_{i // 2 + 1:02d}_{'FOR' if i % 2 == 0 else 'REV'}")
            for i, p in enumerate((0, 500, 520, 1000, 1020, 1500, 1520, 2000))]
    assert step_gff._shufflon_evidence(arms, []) == ""


def test_sites_are_followed_beyond_the_seed_pairs():
    # segments longer than 500 bp; both seed pairs lie on sites 3 and 4 only
    seq, sites = synthetic_shufflon(spacers=(720, 8, 700, 8, 650, 720))
    rows = [
        pair_row(seq, sites[2][:2], sites[3][:2]),
        pair_row(seq, (sites[2][0], sites[2][0] + 13), (sites[3][1] - 13, sites[3][1])),
    ]
    _, sites_df = step_phava.refine_sfx_sites(pd.DataFrame(rows), {"S": {"c1": seq}})
    assert len(sites_df) == 7


# --------------------------------------------------------------------------
# einverted-dependent test (skipped when EMBOSS is not installed)
# --------------------------------------------------------------------------

@pytest.mark.skipif(__import__("shutil").which("einverted") is None, reason="einverted not installed")
def test_detection_is_identical_on_both_strands(tmp_path):
    """The same sites must be found on a sequence and on its reverse complement."""
    seq, sites = synthetic_shufflon(seed=7)
    results = {}
    for name, s in (("fwd", seq), ("rev", rc(seq))):
        fa = tmp_path / f"{name}.fa"
        fa.write_text(f">S__x\n{s}\n")
        raw = step_phava.einverted_both_orientations(str(fa), str(tmp_path / name), cpus=2)
        irs = step_phava.annotate_ir_sequences(raw, {"S__x": s})
        df = step_phava.irs_to_dataframe(irs)
        df = step_phava.filter_ir_table(df, min_arm_length=13, min_identity=85.0)
        df["IR_Chr"] = "c1"
        df["sample_id"] = "S"
        df["cluster_id"] = "S_cluster_1"
        _, sites_df = step_phava.refine_sfx_sites(df, {"S": {"c1": s}})
        results[name] = sorted((r.SiteStart, r.SiteStop, r.Strand) for r in sites_df.itertuples())
    expected_fwd = sorted(
        (s_, s_ + len(CORE), st) if st == "+" else (e_ - len(CORE), e_, st) for s_, e_, st in sites
    )
    L = len(seq)
    expected_rev = sorted((L - e_, L - s_, "+" if st == "-" else "-") for s_, e_, st in expected_fwd)
    assert results["fwd"] == expected_fwd
    assert results["rev"] == expected_rev
