#!/usr/bin/env python3
"""figS1_pca.py - Supplementary Figure S1: PCA of the vst counts (500 most variable features), as DESeq2 plotPCA."""

import sys
sys.dont_write_bytecode = True
import os
import numpy as np
import pandas as pd
import paths as P
import figstyle as S
from matplotlib.lines import Line2D

log_lines = []
def log(s=""):
    print(s); log_lines.append(s)

cond = P.read_conditions()
STY = {"Y_sperm": dict(c=S.C_Y, marker="o", label="Y-sperm"), "X_sperm": dict(c=S.C_X, marker="s", label="X-sperm"),
       "unsorted": dict(c=S.C_UNS, marker="^", label="Unsorted")}
OUTLIER = "SRR24754570"
ROWS = [("mRNA", "multi", "mRNA", (33, 40)), ("lncRNA", "multi", "Multi-exonic lncRNA", (20, 26)),
        ("lncRNA", "mono", "Mono-exonic lncRNA", (79, 82))]
COLS = [(ref, ml) for ref in P.REFS for ml in P.MLS]

def pca(path):
    m = P.read_matrix(path)
    X = m.values
    top = np.argsort(-X.var(axis=1, ddof=1))[:500]
    Z = X[top].T - X[top].T.mean(axis=0)
    U, s, _ = np.linalg.svd(Z, full_matrices=False)
    pc = U[:, :2] * s[:2]; pct = s ** 2 / (s ** 2).sum() * 100
    samples = list(m.columns)
    y = [i for i, sm in enumerate(samples) if cond[sm] == "Y_sperm"]
    if pc[y, 0].mean() < 0: pc[:, 0] *= -1
    if pc[samples.index(OUTLIER), 1] > 0: pc[:, 1] *= -1
    return samples, pc, pct

fig = S.figure(S.COL2_MM, 150)
L, R, B, T = 0.04, 0.995, 0.02, 0.935
cw, rh = (R - L) / 4, (T - B) / 3
out, bad = [], 0
for i, (mol, arm, rlab, (lo, hi)) in enumerate(ROWS):
    pcs = []
    for j, (ref, ml) in enumerate(COLS):
        ax = fig.add_axes([L + j * cw + 0.05, T - (i + 1) * rh + 0.06, cw - 0.06, rh - 0.09])
        samples, pc, pct = pca(P.vst_counts(ref, mol, arm, ml))
        pcs.append(pct[0])
        ax.axhline(0, color=S.GRID, lw=0.5, zorder=0); ax.axvline(0, color=S.GRID, lw=0.5, zorder=0)
        for k, sm in enumerate(samples):
            st = STY[cond[sm]]
            ax.scatter(pc[k, 0], pc[k, 1], s=16, c=st["c"], marker=st["marker"], edgecolors="white", linewidths=0.4, zorder=3)
            out.append(dict(set=rlab, ref=ref, minlen=ml, sample=sm, condition=cond[sm], PC1=pc[k, 0], PC2=pc[k, 1],
                            PC1_pct=pct[0], PC2_pct=pct[1]))
        k = samples.index(OUTLIER)
        ax.scatter(pc[k, 0], pc[k, 1], s=70, facecolors="none", edgecolors=S.INK, linewidths=0.6, zorder=4)
        lo_, hi_ = pc.min(axis=0), pc.max(axis=0); span = (hi_ - lo_).max() * 1.3; mid = (lo_ + hi_) / 2
        ax.set_xlim(mid[0] - span / 2, mid[0] + span / 2); ax.set_ylim(mid[1] - span / 2, mid[1] + span / 2)
        ax.set_aspect("equal", adjustable="box")
        below = (pc[k, 1] - (mid[1] - span / 2)) / span > 0.2
        ax.annotate("570", (pc[k, 0], pc[k, 1]), xytext=(0, -6.5) if below else (-6.5, 0), textcoords="offset points",
                    fontsize=5.5, color=S.INK, ha="center" if below else "right", va="top" if below else "center")
        ax.set_xlabel(f"PC1 ({pct[0]:.0f}%)", labelpad=1); ax.set_ylabel(f"PC2 ({pct[1]:.0f}%)", labelpad=1)
        ax.tick_params(labelsize=5.5, pad=1)
        ax.locator_params(nbins=4)
        if i == 0:
            ax.set_title(f"{ref}, {ml} nt minimum", pad=4)
    fig.text(0.008, T - (i + 0.5) * rh + 0.02, rlab, rotation=90, ha="left", va="center", fontsize=7, fontweight="bold")
    got = (round(min(pcs)), round(max(pcs)))
    ok = got == (lo, hi)
    bad += not ok
    log(f"  {'PASS' if ok else 'FAIL'} {rlab:20} PC1 {', '.join(f'{p:.1f}' for p in pcs)}%  -> {got[0]}-{got[1]} (Section 3.1: {lo}-{hi})")
if bad:
    raise SystemExit("PC1 ranges do not match Section 3.1 - figure not saved")
handles = [Line2D([], [], ls="", marker=STY[c]["marker"], color=STY[c]["c"], markeredgecolor="white", markersize=5,
                  label=STY[c]["label"]) for c in ("X_sperm", "Y_sperm", "unsorted")]
handles.append(Line2D([], [], ls="", marker="o", markerfacecolor="none", markeredgecolor=S.INK, markersize=7.5,
                      label="SRR24754570 (X-sperm; QC outlier)"))
fig.legend(handles=handles, loc="upper center", ncol=4, bbox_to_anchor=(0.53, 1.0), handletextpad=0.3, columnspacing=1.6,
           fontsize=6.5)
pd.DataFrame(out).to_csv(os.path.join(P.SRC, "FigureS1_pca_coordinates.tsv"), sep="\t", index=False, float_format="%.6g")
S.save(fig, P.OUT, "FigureS1_pca", log=log)
open(os.path.join(P.LOGS, "FigureS1_pca.log"), "w").write("\n".join(log_lines) + "\n")
