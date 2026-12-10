#!/usr/bin/env python3
"""Check a shufflonfinder result against a table of curated recognition sites.

    python tests/validate_reference.py <outdir>/<sample_id> tests/data/TP114_MF521836.2_sites.tsv

Passes (exit 0) when every curated site is represented by exactly one
``recognition_site`` feature in a shufflon-like window, on the correct
strand, with the conserved core starting at the 5' end of the curated
repeat, and no additional recognition sites are reported.
"""
import glob
import os
import sys

import pandas as pd


def main(sample_dir: str, truth_tsv: str) -> int:
    truth = pd.read_csv(truth_tsv, sep="\t", comment="#")
    summ_path = os.path.join(sample_dir, "07_shufflon_windows", "shufflon_like_summary.tsv")
    if not os.path.isfile(summ_path):
        print("FAIL: no shufflon-like window reported")
        return 1
    summ = pd.read_csv(summ_path, sep="\t").drop_duplicates("window_id")

    called = []
    for _, win in summ.iterrows():
        if not isinstance(win["recognition_site_coords"], str):
            continue
        for part in win["recognition_site_coords"].split("; "):
            coords, strand = part[:-3], part[-2]
            start, end = (int(x) for x in coords.split("-"))
            called.append((start, end, strand))

    ok = True
    used = set()
    for _, t in truth.iterrows():
        hits = [c for c in called if c[0] <= t["end"] and c[1] >= t["start"]]
        good = (
            len(hits) == 1
            and hits[0][2] == t["strand"]
            and hits[0][0] >= t["start"] and hits[0][1] <= t["end"]
            and ((hits[0][0] == t["start"]) if t["strand"] == "+" else (hits[0][1] == t["end"]))
        )
        used.update(hits)
        print(f"{'ok  ' if good else 'FAIL'} {t['site']}: curated {t['start']}-{t['end']}({t['strand']}) called {hits}")
        ok &= good
    extra = [c for c in called if c not in used]
    if extra:
        print(f"FAIL: recognition sites not in the curated set: {extra}")
        ok = False
    n_seg = int(summ["n_invertible_segments"].sum())
    print(f"windows={len(summ)} recognition_sites={len(called)} invertible_segments={n_seg}")
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2]))
