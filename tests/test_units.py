"""Unit tests for coordinate handling, core-motif derivation, recognition-site
calling and window classification.  No external tools are needed."""
import random

import pandas as pd
import pytest

from shufflonfinder import step_gff, step_phava, step_sites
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
# recognition sites
# --------------------------------------------------------------------------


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
    ("+ 548 - 8 + 543 - 8 + 467 - 8 + 516 -", "paired"),      # TP114
    ("+ 499 - 8 + 467 - 8 + 316 + 548 -", "paired"),          # R64
    ("+ 495 - 314 - 8 + 467 - 8 + 548 -", "paired"),          # R621a
    ("+ 548 - 8 + 543 -", "paired"),                          # pHNSHP45 (two segments)
    ("+ 8 - 467 + 8 - 516 +", "paired"),                      # shufflon cut at a contig end
    ("+ 8 - 467 + 8 - 516 + 8 -", ""),                        # hairpins only: junctions at both ends
    ("+ 500 - 8 + 500 + 500 + 500 -", "paired"),              # units of one and three segments
    ("+ 366 + 512 + 873 - 272 - 367 - 1319 - 322 -", "convergent"),   # CP085531.1
    ("+ 455 - 273 -", "convergent"),                          # CP008900.1
    ("+ 560 -", ""),                                          # a single inverton
    ("+ 560 - 300 +", ""),                                    # not units
    ("+ 560 + 8 + 560 +", ""),                                # direct repeats
    ("+ 500 - 8 + 500 +", ""),                                # right end points outward
    ("+ 4 - 454 + 524 -", ""),                                # hairpin pair + 2 copies (Neisseria DUS)
    ("+ 47 - 8 + 46 - 84 +", ""),                             # short interspersed repeats
    ("+ 500 - 8 + 500 - 8 - 500 -", ""),                      # junction of two same-strand sites
    ("+ 500 - 8 +", ""),                                      # one segment only
    ("+ 793 - 231 + 792 - 834 + 793 -", ""),                  # three copies of IS26 (terminal inverted repeats)
    # twelve dispersed DNA-uptake sequences with one hairpin pair (N. meningitidis MC58)
    ("+ 8 - 454 + 528 - 1334 + 458 - 1396 + 1071 + 490 - 244 + 637 - 199 +", ""),
])
def test_site_architecture(pattern, expected):
    arch = step_sites.classify_architecture(layout_from(pattern))
    assert arch.shufflon_class == expected, arch.reason


def test_architecture_does_not_depend_on_strand_or_core_orientation():
    for pattern in ("+ 548 - 8 + 543 - 8 + 467 - 8 + 516 -", "+ 499 - 8 + 467 - 8 + 316 + 548 -",
                    "+ 8 - 467 + 8 - 516 +", "+ 4 - 454 + 524 -", "+ 500 - 8 + 500 +",
                    "+ 366 + 512 + 873 - 272 - 367 -", "+ 455 - 273 -", "+ 793 - 231 + 792 -",
                    "+ 8 - 454 + 528 - 1334 + 458 - 1396 + 1071 + 490 - 244 + 637 - 199 +"):
        layout = layout_from(pattern)
        total = layout[-1][1]
        flipped = sorted((total - e, total - s, "+" if st == "-" else "-") for s, e, st in layout)
        relabelled = [(s, e, "+" if st == "-" else "-") for s, e, st in layout]
        ref = step_sites.classify_architecture(layout)
        assert step_sites.classify_architecture(flipped).shufflon_class == ref.shufflon_class
        other = step_sites.classify_architecture(relabelled)
        assert other.shufflon_class == ref.shufflon_class
        if ref.shufflon_class:
            assert other.text == ref.text          # reported orientation is fixed by the layout


def test_site_gff_round_trip_and_window(tmp_path):
    """Called sites written to GFF come back as one shufflon-like window with segments."""
    seq, sites = synthetic_shufflon()
    region = type("R", (), dict(sample_id="S", contig="c1", cds_start=len(seq) - 540, cds_end=len(seq) - 10,
                                flank_start=1, flank_end=len(seq)))()
    sites_df, clusters_df = step_sites.call_recognition_sites([region], {"S": {"c1": seq}})
    assert clusters_df["call"].sum() == 1 and (sites_df["call"]).sum() == 7
    gff = step_gff.ir_to_gff(pd.DataFrame(), str(tmp_path / "ir"), sites_df=sites_df)["S"]
    merged = tmp_path / "S.gff"
    merged.write_text(open(gff).read() + "##FASTA\n>c1\n" + seq + "\n")
    info = {row["cluster_id"]: row for row in clusters_df.to_dict("records")}
    shuf, inv = step_gff.extract_shufflon_windows(
        str(merged), str(tmp_path / "s"), str(tmp_path / "i"), sample_id="S", site_clusters=info,
    )
    assert len(shuf) == 1 and not inv
    win = shuf[0]
    assert win.shufflon_class == "paired" and len(win.segments) == 4
    assert win.site_architecture == "+ S - J + S - J + S + S -"
    assert [(f.start, f.strand) for f in win.site_features] == [(s, st) if st == "+" else (e - 13, st) for s, e, st in sites]
    df = step_gff.shufflon_windows_to_tsv(shuf, str(tmp_path / "summary.tsv"))
    assert df["shufflon_class"].iloc[0] == "paired" and df["n_recognition_sites"].iloc[0] == 7


def test_window_of_a_locus_spanning_the_origin(tmp_path):
    seq, sites = synthetic_shufflon(flank=3000)
    cut = sites[3][0] + 200                      # inside the second segment... of the linear layout
    length = len(seq)
    rot = seq[cut:] + seq[:cut]
    gene = (sites[-1][1] + 60 - cut, sites[-1][1] + 1200 - cut)          # 0-based, right of the locus
    region = type("R", (), dict(sample_id="S", contig="c1", cds_start=gene[0] + 1, cds_end=gene[1],
                                flank_start=max(1, gene[0] - 5000), flank_end=min(length, gene[1] + 5000)))()
    sites_df, clusters_df = step_sites.call_recognition_sites([region], {"S": {"c1": rot}}, circular=True)
    row = clusters_df[clusters_df["call"]].iloc[0]
    assert row["n_sites"] == 7 and row["wraps_origin"] and row["start"] > row["end"]
    gff = step_gff.ir_to_gff(pd.DataFrame(), str(tmp_path / "ir"), sites_df=sites_df)["S"]
    merged = tmp_path / "S.gff"
    merged.write_text(open(gff).read() + "##FASTA\n>c1\n" + rot + "\n")
    info = {r["cluster_id"]: r for r in clusters_df.to_dict("records")}
    shuf, _ = step_gff.extract_shufflon_windows(
        str(merged), str(tmp_path / "s"), str(tmp_path / "i"), sample_id="S", site_clusters=info,
    )
    win = shuf[0]
    assert win.window_start > win.window_end and len(win.segments) == 4
    assert win.site_architecture == "+ S - J + S - J + S + S -"
    # the window sequence is the locus as one piece: it contains all seven sites in order
    text = open(win.gff_path).read()
    window_seq = text.split("##FASTA\n")[1].split("\n")[1]
    assert window_seq == (rot + rot)[win.window_start:win.window_start + win.window_length]
    assert len(step_sites.find_core_occurrences(window_seq, CORE, 0, len(window_seq))) == 7
    df = step_gff.shufflon_windows_to_tsv(shuf, str(tmp_path / "summary.tsv"))
    assert bool(df["wraps_origin"].iloc[0])


def test_rna_gene_intervals_from_gff(tmp_path):
    gff = tmp_path / "a.gff"
    gff.write_text("##gff-version 3\nc1\tAragorn\ttRNA\t101\t176\t.\t+\t.\tID=t1\n"
                   "c1\tProdigal\tCDS\t500\t900\t.\t+\t0\tID=c\nc2\tbarrnap\trRNA\t1\t1500\t.\t-\t.\tID=r\n##FASTA\n>c1\nACGT\n")
    assert dict(step_gff.parse_rna_genes_from_gff(str(gff))) == {"c1": [(100, 176)], "c2": [(0, 1500)]}


@pytest.mark.skipif(__import__("shutil").which("einverted") is None, reason="einverted not installed")
def test_inverted_repeats_are_identical_on_both_strands(tmp_path):
    """Pooling einverted runs on both orientations gives the same pairs for a sequence and its reverse complement."""
    seq, _ = synthetic_shufflon(seed=7)
    results = {}
    for name, s in (("fwd", seq), ("rev", rc(seq))):
        fa = tmp_path / f"{name}.fa"
        fa.write_text(f">S__x\n{s}\n")
        raw = step_phava.einverted_both_orientations(str(fa), str(tmp_path / name), cpus=2)
        results[name] = sorted(tuple(r[1:]) for r in raw)
    L = len(seq)
    mirrored = sorted((L - r_e, L - r_s, L - l_e, L - l_s) for l_s, l_e, r_s, r_e in results["rev"])
    assert results["fwd"] == mirrored


def test_sample_without_proteins_is_not_a_failure(tmp_path):
    """An empty protein FASTA (a short contig with no CDS) gives no hits instead of an hmmsearch error."""
    from types import SimpleNamespace
    from shufflonfinder import step_hmmsearch
    faa = tmp_path / "empty.faa"
    faa.write_text("")
    sample = SimpleNamespace(sample_id="s", faa_path=str(faa))
    assert step_hmmsearch.run_hmmsearch_all_profiles(sample, ["missing.hmm"], str(tmp_path / "out")) == []
    faa.write_text(">p1\nMKT\n")
    assert step_hmmsearch._has_sequences(str(faa))
