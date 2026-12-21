#!/usr/bin/env python3
"""r6_rarefaction_summary.py - summary of the depth-thinning results: share of robust (>= 0.90) X- and
Y-restricted calls and median r per stratum (Table S22).
Usage: python3 r6_rarefaction_summary.py <rarefaction_check_dir> <out.tsv>"""

import sys, os, glob
import numpy as np, pandas as pd

RARE, OUT = sys.argv[1:3]
rows, strata = [], []
for dil in sorted(glob.glob(os.path.join(RARE, "*_unsorted_dilution_check.tsv"))):
    b = os.path.basename(dil)
    ct = b.split("_ct")[1].split("_")[0]
    mol = "lncRNA" if "_lncRNA_" in b else "mRNA"
    d = pd.read_csv(dil, sep="\t")
    r = pd.read_csv(dil.replace("unsorted_dilution_check", "rarefaction_summary"), sep="\t")
    d = d.merge(r[["id", "robustness_rate_if_X_exclusive", "robustness_rate_if_Y_exclusive"]],
                on="id", how="left")
    for k in ("X", "Y"):
        s = d[d[f"orig_{k}_exclusive"] == True]
        rows.append(dict(ct=int(ct), molecule=mol, combo=b.split(f"_{mol}_")[0], dirn=k,
                         n=len(s), robust=int((s[f"robustness_rate_if_{k}_exclusive"] >= 0.90).sum())))
        if ct == "5" and len(s):
            strata.append(dict(molecule=mol, dirn=k, combo=b.split(f"_{mol}_")[0], n=len(s),
                               median_r=float(np.median(s.unsorted_ratio)),
                               n_r_gt2=int((s.unsorted_ratio > 2).sum())))
t = pd.DataFrame(rows)
t.to_csv(OUT, sep="\t", index=False)
for ct, g in t.groupby("ct"):
    out = [f"CT>={ct}:"]
    for k in ("X", "Y"):
        l = g[(g.molecule == "lncRNA") & (g.dirn == k)]
        a = g[g.dirn == k]
        out.append(f"{k} lncRNA {100*l.robust.sum()/max(l.n.sum(),1):.1f}% ({l.robust.sum()}/{l.n.sum()}),"
                   f" all-12 {100*a.robust.sum()/max(a.n.sum(),1):.1f}% ({a.robust.sum()}/{a.n.sum()})")
    print("  ".join(out))
s = pd.DataFrame(strata)
for (mol, k), g in s.groupby(["molecule", "dirn"]):
    print(f"CT>=5 {mol:6} {k}-restricted: strata {len(g)}, median r range "
          f"{g.median_r.min():.2f}-{g.median_r.max():.2f}, r>2 {g.n_r_gt2.sum()}/{g.n.sum()} "
          f"({100*g.n_r_gt2.sum()/g.n.sum():.0f}%)")
