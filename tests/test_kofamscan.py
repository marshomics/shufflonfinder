"""Tests of the KOfamscan step with a stand-in for exec_annotation."""

import os

import pandas as pd
import pytest

from shufflonfinder import step_kofamscan as sk
from shufflonfinder.step_gff import Feature, ShufflonWindow


def _window(sample_id, tags):
    """A window whose CDS (one per tag) each overlap an inverted repeat."""
    cds = [Feature("c1", "Prodigal", "CDS", 100 * i, 100 * i + 90, "+", f"ID={t};product=protein {t}")
           for i, t in enumerate(tags)]
    irs = [Feature("c1", "einverted", "inverted_repeat", 100 * i + 10, 100 * i + 30, "+", "ID=ir")
           for i in range(len(tags))]
    return ShufflonWindow(sample_id=sample_id, window_id=f"{sample_id}_w1", contig="c1",
                          window_start=0, window_end=1000, n_ir_pairs=1,
                          ir_features=irs, cds_features=cds)


def _sample(tmp_path, sample_id, proteins):
    faa = tmp_path / f"{sample_id}.faa"
    faa.write_text("".join(f">{tag}\n{seq}\n" for tag, seq in proteins.items()))
    outdir = tmp_path / sample_id / "07_shufflon_windows"
    return dict(sample_id=sample_id, faa_path=str(faa), shufflon_windows=[],
                inverton_windows=[_window(sample_id, list(proteins))], outdir=str(outdir))


def _ko(seq):
    """KO assigned by the stand-in: a function of the protein sequence only."""
    return f"K{sum(map(ord, seq)) % 100000:05d}"


def _fake_exec_annotation(calls, fail=lambda query: False):
    def run(cmd, description=""):
        calls.append(cmd)
        query, out = cmd[-1], cmd[cmd.index("-o") + 1]
        if fail(query):
            raise RuntimeError("exec_annotation failed")
        records, name = {}, None
        for line in open(query):
            if line.startswith(">"):
                name = line[1:].split()[0]
            else:
                records[name] = line.strip()
        with open(out, "w") as fh:
            fh.write("#  gene name           KO     thrshld  score   E-value KO definition\n")
            fh.write("#- ------------------- ------ ------- ------ --------- ---------------------\n")
            for name, seq in records.items():
                fh.write(f"* {name:<19} {_ko(seq)}  100.00  150.0   1.2e-40 assigned\n")
                fh.write(f"  {name:<19} K99999  200.00   20.0       0.5 below threshold\n")
    return run


PROTEINS_A = {"x_00001": "MKTAYIAKQR", "x_00002": "MSLLEEKRGG"}
PROTEINS_B = {"x_00001": "MPEPTIDEWW"}          # same locus tag as in sample A, other protein


def test_one_run_for_all_samples_and_results_split_back(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(sk, "run_cmd", _fake_exec_annotation(calls))
    jobs = [_sample(tmp_path, "A", PROTEINS_A), _sample(tmp_path, "B", PROTEINS_B)]
    tables = sk.run_ir_cds_kofamscan_batch(jobs, "ko_db", str(tmp_path))
    assert len(calls) == 1
    for job, proteins in zip(jobs, (PROTEINS_A, PROTEINS_B)):
        sid = job["sample_id"]
        table = pd.read_csv(os.path.join(job["outdir"], f"{sid}_ir_cds_ko.tsv"), sep="\t")
        assert dict(zip(table["locus_tag"], table["ko_accession"])) == {t: _ko(s) for t, s in proteins.items()}
        assert tables[sid]["ko_accession"].tolist() == table["ko_accession"].tolist()
        raw = open(os.path.join(job["outdir"], f"{sid}_ir_cds_kofamscan.txt")).read()
        assert "q000000" not in raw and raw.startswith("#  gene name")
        assert raw.count("\n* ") + raw.startswith("* ") == len(proteins)
    assert not [d for d in os.listdir(tmp_path) if d.startswith(".kofamscan_")]     # temporary directory removed


def test_batch_and_per_sample_runs_give_the_same_tables(tmp_path, monkeypatch):
    monkeypatch.setattr(sk, "run_cmd", _fake_exec_annotation([]))
    (tmp_path / "batch").mkdir()
    jobs = [_sample(tmp_path / "batch", "A", PROTEINS_A), _sample(tmp_path / "batch", "B", PROTEINS_B)]
    batch = sk.run_ir_cds_kofamscan_batch(jobs, "ko_db", str(tmp_path / "batch"))
    for job in jobs:
        single = sk.run_ir_cds_kofamscan(job["sample_id"], job["faa_path"], [], job["inverton_windows"],
                                         "ko_db", str(tmp_path / "single" / job["sample_id"]))
        pd.testing.assert_frame_equal(batch[job["sample_id"]].reset_index(drop=True), single.reset_index(drop=True))


@pytest.mark.parametrize("scale,expected", [(1.0, None), (0.75, "0.75")])
def test_threshold_scale_is_passed_to_exec_annotation(tmp_path, monkeypatch, scale, expected):
    calls = []
    monkeypatch.setattr(sk, "run_cmd", _fake_exec_annotation(calls))
    sk.run_ir_cds_kofamscan_batch([_sample(tmp_path, "A", PROTEINS_A)], "ko_db", str(tmp_path),
                                  threshold_scale=scale)
    cmd = calls[0]
    assert (cmd[cmd.index("-T") + 1] if "-T" in cmd else None) == expected


def test_failed_combined_run_falls_back_to_one_run_per_sample(tmp_path, monkeypatch):
    calls = []
    fail = lambda query: ".kofamscan_" in query or os.path.basename(query).startswith("B_")
    monkeypatch.setattr(sk, "run_cmd", _fake_exec_annotation(calls, fail))
    jobs = [_sample(tmp_path, "A", PROTEINS_A), _sample(tmp_path, "B", PROTEINS_B)]
    failures = sk.run_kofamscan_for_samples(jobs, "ko_db", str(tmp_path), threshold_scale=0.75)
    assert set(failures) == {"B"} and len(calls) == 3
    table = pd.read_csv(os.path.join(jobs[0]["outdir"], "A_ir_cds_ko.tsv"), sep="\t")
    assert set(table["ko_accession"]) == {_ko(s) for s in PROTEINS_A.values()}
    assert all("-T" in cmd for cmd in calls)


def test_sample_without_ir_overlapping_cds(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(sk, "run_cmd", _fake_exec_annotation(calls))
    job = _sample(tmp_path, "A", PROTEINS_A)
    job["inverton_windows"][0].ir_features = []
    tables = sk.run_ir_cds_kofamscan_batch([job], "ko_db", str(tmp_path))
    assert calls == [] and tables["A"].empty
    assert os.path.isfile(os.path.join(job["outdir"], "A_ir_cds_ko.tsv"))
