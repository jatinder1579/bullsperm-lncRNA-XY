#!/usr/bin/env python3
"""build_T2_mixture.py - Table 4: r for X- and Y-restricted mRNAs and lncRNAs (files at >= 5 counts only)."""

import sys, os, glob
import numpy as np, pandas as pd

ROOT = sys.argv[1] if len(sys.argv) > 1 else "."
RARE = os.path.join(ROOT, "qc_report", "rarefaction_check")
OUT  = os.path.join(ROOT, "tables")
WIN_LO, WIN_HI = 0.30, 0.75

files = sorted(glob.glob(os.path.join(RARE, "*_ct5_*_unsorted_dilution_check.tsv")))
assert files, f"no CT>=5 dilution files under {RARE}"
print(f"reading {len(files)} CT>=5 files (expect 12)")

pool, strata = {}, []
for f in files:
    b = os.path.basename(f)
    mol = "lncRNA" if "lncRNA" in b else "mRNA"
    d = pd.read_csv(f, sep="\t")
    for dirn, flag in (("X", "orig_X_exclusive"), ("Y", "orig_Y_exclusive")):
        r = d.loc[d[flag] == True, "unsorted_ratio"].values
        if len(r) == 0:
            continue
        pool.setdefault((mol, dirn), []).append(r)
        strata.append((mol, dirn, b, len(r), float(np.median(r))))

rows = []
for (mol, dirn), chunks in sorted(pool.items()):
    r = np.concatenate(chunks)
    med = [m for (mm, dd, _, _, m) in strata if mm == mol and dd == dirn]
    rows.append(dict(
        molecule=mol, direction=f"{dirn}-restricted", n=len(r),
        median_r=round(float(np.median(r)), 2),
        pct_in_window=round(100 * float(np.mean((r >= WIN_LO) & (r <= WIN_HI)))),
        pct_above=round(100 * float(np.mean(r > WIN_HI))),
        pct_below=round(100 * float(np.mean(r < WIN_LO))),
        n_strata=len(med),
        per_stratum_median_min=round(min(med), 2),
        per_stratum_median_max=round(max(med), 2)))

tab = pd.DataFrame(rows)
os.makedirs(OUT, exist_ok=True)
dest = os.path.join(OUT, "T2_mixture.tsv")
tab.to_csv(dest, sep="\t", index=False)
print(f"\nwrote {dest}\n")
print(tab.to_string(index=False))

EXPECT = {("lncRNA", "X-restricted"): (355, 1.51, 17, 72, 10),
          ("lncRNA", "Y-restricted"): (135, 0.24, 25, 17, 58),
          ("mRNA",   "X-restricted"): (1350, 1.57, 16, 77, 7),
          ("mRNA",   "Y-restricted"): (152, 0.32, 28, 24, 47)}
print()
ok = True
for _, r in tab.iterrows():
    e = EXPECT.get((r.molecule, r.direction))
    got = (r.n, r.median_r, r.pct_in_window, r.pct_above, r.pct_below)
    good = e is not None and got == e
    ok &= good
    print(f"  CHECK {r.molecule:6} {r.direction:14} {'PASS' if good else 'FAIL'}"
          + ("" if good else f"   got {got} expected {e}"))
if not ok:
    print("\n  Counts roughly double the expected => CT>=10 files were pooled in.")
