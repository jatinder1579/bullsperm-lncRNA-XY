#!/usr/bin/env python3
"""fig3_mixture.py - Figure 3: (A) r of restricted transcripts, (B) transcripts left after each selection step,
(C) the candidates of Table 5. Also writes source_data/Figure3AB_restricted_features.tsv for sequence_matching/."""

import sys
sys.dont_write_bytecode = True
import os
import numpy as np
import pandas as pd
import paths as P
import figstyle as S
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D

LO, HI, ROBUST = 0.30, 0.75, 0.90
log_lines = []
def log(s=""):
    print(s); log_lines.append(s)

COMBOS = [("mRNA", "multi", ref, ml) for ref in P.REFS for ml in P.MLS] + \
         [("lncRNA", arm, ref, ml) for arm in ("multi", "mono") for ref in P.REFS for ml in P.MLS]
pairs = pd.read_csv(P.CIS_PAIRS, sep="\t", dtype={"minlen": str})
if pairs.duplicated(["ref", "arm", "minlen", "lnc_transcript"]).any():
    raise SystemExit("a lncRNA has more than one partner row in cis_pair_concordance.tsv")
locus_of = {(r.ref, r.arm, r.minlen, r.lnc_transcript): r.partner_gene for r in pairs.itertuples()}

rows = []
for mol, arm, ref, ml in COMBOS:
    d = pd.read_csv(P.dilution(ref, mol, arm, ml), sep="\t")
    rr = pd.read_csv(P.rarefaction(ref, mol, arm, ml), sep="\t")
    d = d.merge(rr[["id", "robustness_rate_if_X_exclusive", "robustness_rate_if_Y_exclusive"]], on="id", how="left")
    for dirn in ("X", "Y"):
        x = d[d[f"orig_{dirn}_exclusive"] == True].copy()
        x["robustness"] = x[f"robustness_rate_if_{dirn}_exclusive"]
        x["label"] = x["id"] if mol == "mRNA" else [locus_of.get((ref, arm, ml, t)) for t in x["id"]]
        rows.append(x.assign(molecule=mol, arm=arm, ref=ref, minlen=ml, direction=dirn,
                             combination=f"{ref}_{arm}_min{ml}" if mol == "lncRNA" else f"{ref}_min{ml}"))
R = pd.concat(rows, ignore_index=True)
R["in_window"] = R.unsorted_ratio.between(LO, HI)
R["passes"] = R.in_window & (R.robustness >= ROBUST)

t2 = pd.read_csv(P.T2_MIXTURE, sep="\t")
log("Panel A check against Table 4 (T2_mixture.tsv):")
GROUPS = [("mRNA", "X"), ("lncRNA", "X"), ("mRNA", "Y"), ("lncRNA", "Y")]
bad = 0
for mol, dirn in GROUPS:
    v = R[(R.molecule == mol) & (R.direction == dirn)].unsorted_ratio.values
    t = t2[(t2.molecule == mol) & (t2.direction == f"{dirn}-restricted")].iloc[0]
    got = dict(n=len(v), med=np.median(v), win=100 * np.mean((v >= LO) & (v <= HI)), above=100 * np.mean(v > HI),
               below=100 * np.mean(v < LO))
    ok = (got["n"] == t.n and abs(got["med"] - t.median_r) <= 0.005 and abs(got["win"] - t.pct_in_window) <= 0.5
          and abs(got["above"] - t.pct_above) <= 0.5 and abs(got["below"] - t.pct_below) <= 0.5)
    bad += not ok
    log(f"  {'PASS' if ok else 'FAIL'} {dirn}-restricted {mol:6}: n {got['n']} ({t.n}), median {got['med']:.4f} ({t.median_r}), "
        f"in window {got['win']:.1f}% ({t.pct_in_window}), above {got['above']:.1f}% ({t.pct_above}), below {got['below']:.1f}% "
        f"({t.pct_below}); r = 0: {np.sum(v == 0)}; r > 2: {100 * np.mean(v > 2):.1f}%")
if bad:
    raise SystemExit("Table 4 not reproduced - figure not drawn")

for dirn in ("X", "Y"):
    p3 = R[(R.molecule == "lncRNA") & (R.direction == dirn) & R.passes]
    log(f"  {dirn}-restricted lncRNA passing steps 1-3: {len(p3)}; without a FEELnc cis-partner (cannot be matched "
        f"between references): {int(p3.label.isna().sum())}")
steps, panel = {}, {}
t1 = pd.read_csv(P.T1_PANEL, sep="\t")
T5 = pd.read_csv(P.SEQ_T5, sep="\t")
log("\nPrevious name rule recomputed (gene symbol / cis-partner) against the previous Table 5 (T1_panel.tsv):")
for mol, dirn in GROUPS:
    g = R[(R.molecule == mol) & (R.direction == dirn)]
    p = g[g.passes & g.label.notna()]
    per_ref = [set(p[p.ref == ref].label) for ref in P.REFS]
    named = sorted(per_ref[0] & per_ref[1])
    want = sorted(t1[(t1.molecule == mol) & (t1.direction == f"{dirn}_sperm")].id)
    ok = want == named
    bad += not ok
    t5 = T5[(T5.molecule == mol) & (T5.restricted_to == f"{dirn}_sperm")]
    panel[(mol, dirn)] = list(t5.table_name)
    steps[(mol, dirn)] = [len(g), int(g.in_window.sum()), int(g.passes.sum()), len(t5)]
    log(f"  {'PASS' if ok else 'FAIL'} {dirn}-restricted {mol:6}: name rule {', '.join(named) or '-'}")
cur = T5[T5.in_current_table5]
ok = len(cur) == len(t1) and sorted(cur.names_ARSUCD2) == sorted(t1.id)
bad += not ok
log(f"  {'PASS' if ok else 'FAIL'} all {len(t1)} previous members are in the sequence matched panel")
log("\nPanel B steps (restricted / in window / robust / recurring in both references, sequence matched):")
for mol, dirn in GROUPS:
    log(f"  {dirn}-restricted {mol:6}: {steps[(mol, dirn)]}  {'; '.join(panel[(mol, dirn)]) or '-'}")
if bad:
    raise SystemExit("checks failed - figure not drawn")

R["member"] = [i if m == "mRNA" else f"min{ml}|{i}" for m, ml, i in zip(R.molecule, R.minlen, R.id)]
def fig_name(t):
    if t.molecule == "mRNA":
        return t.names_ARSUCD2
    a, b = t.names_ARSUCD2, t.names_brahmanY
    if a != "-":
        return f"lncRNA near {a}"
    if b != "-":
        return f"lncRNA near {b}"
    mb = int(t.coords_ARSUCD2.split(":")[1].split("-")[0]) / 1e6
    return f"lncRNA chr{t.chr_ARSUCD2} {mb:.2f} Mb"
T5["_grp"] = T5.molecule.map({"mRNA": 0, "lncRNA": 1}) * 2 + T5.restricted_to.map({"X_sperm": 0, "Y_sperm": 1})
T5["_named"] = [0 if c else (1 if (a != "-" or b != "-") else 2) for c, a, b in zip(T5.in_current_table5, T5.names_ARSUCD2, T5.names_brahmanY)]
T5 = T5.sort_values(["_grp", "_named", "table_name"], kind="stable")
cand = []
for t in T5.itertuples():
    dirn = t.restricted_to[0]
    sb, sa = set(t.members_brahmanY.split(";")), set(t.members_ARSUCD2.split(";"))
    h = R[(R.molecule == t.molecule) & (R.direction == dirn) & R.passes &
          (((R.ref == "brahmanY") & R.member.isin(sb)) | ((R.ref == "ARSUCD2") & R.member.isin(sa)))]
    c = dict(molecule=t.molecule, direction=dirn, id=t.table_name, fig_name=fig_name(t), n_combinations=h.combination.nunique(),
             n_entries=len(h), combinations=";".join(h.combination),
             mean_X=h.mean_norm_X.mean(), mean_Y=h.mean_norm_Y.mean(), mean_unsorted=h.mean_norm_unsorted.mean(),
             r_mean=h.unsorted_ratio.mean(), r_min=h.unsorted_ratio.min(), r_max=h.unsorted_ratio.max(),
             per_combination_X=";".join(f"{v:.4f}" for v in h.mean_norm_X),
             per_combination_Y=";".join(f"{v:.4f}" for v in h.mean_norm_Y),
             per_combination_unsorted=";".join(f"{v:.4f}" for v in h.mean_norm_unsorted),
             per_combination_r=";".join(f"{v:.6f}" for v in h.unsorted_ratio))
    close = lambda a, b: abs(a - b) <= 1e-4 * max(1.0, abs(b))
    ok = (c["n_entries"] == t.n_entries and c["n_combinations"] == t.n_combinations and close(c["mean_X"], t.mean_X)
          and close(c["mean_Y"], t.mean_Y) and close(c["mean_unsorted"], t.mean_U) and close(c["r_mean"], t.r_mean))
    bad += not ok
    cand.append(c)
log("\nPanel C values (unrounded; Table 5 shows these rounded) - checked against the sequence matched Table 5:")
for c in cand:
    log(f"  {c['fig_name']:24} {c['molecule']:6} {c['direction']} combos {c['n_combinations']}  X {c['mean_X']:.4f}  "
        f"Y {c['mean_Y']:.4f}  unsorted {c['mean_unsorted']:.4f}  r {c['r_mean']:.6f} ({c['r_min']:.6f}-{c['r_max']:.6f})")
if bad:
    raise SystemExit("Table 5 values not reproduced - figure not drawn")

H_MM = 216
fig = S.figure(S.COL2_MM, H_MM)
fy = lambda mm_from_top: 1 - mm_from_top / H_MM
STY = {("mRNA", "X"): (S.C_X, "-"), ("lncRNA", "X"): (S.C_X, (0, (4, 1.6))),
       ("mRNA", "Y"): (S.C_Y, "-"), ("lncRNA", "Y"): (S.C_Y, (0, (4, 1.6)))}

axA = fig.add_axes([0.075, fy(62.05), 0.385, 53.55 / H_MM])
axA.axvspan(LO, HI, ymax=0.86, color=S.BAND, lw=0, zorder=0)
axA.axvline(0.5, ymax=0.86, color=S.MUTED, lw=0.7, ls=(0, (3, 2)), zorder=1)
grid = np.linspace(np.log10(0.002), np.log10(20), 600)
ymax = 0
for mol, dirn in GROUPS:
    v = R[(R.molecule == mol) & (R.direction == dirn)].unsorted_ratio.values
    x = np.log10(v[v > 0])
    bw = x.std(ddof=1) * len(x) ** (-1 / 5)
    dens = np.exp(-0.5 * ((grid[:, None] - x[None, :]) / bw) ** 2).sum(1) / (len(x) * bw * np.sqrt(2 * np.pi))
    col, ls = STY[(mol, dirn)]
    axA.plot(10 ** grid, dens, color=col, ls=ls, lw=1.2, zorder=3)
    ymax = max(ymax, dens.max())
axA.set_xscale("log")
axA.set_xlim(0.002, 20)
axA.set_ylim(0, ymax * 1.3)
axA.set_xticks([0.01, 0.1, 0.3, 0.75, 2, 10])
axA.set_xticklabels(["0.01", "0.1", "0.3", "0.75", "2", "10"])
axA.minorticks_off()
axA.set_xlabel("r = unsorted / restricted sorted fraction (log scale)", labelpad=2)
axA.set_ylabel(r"Density of $\log_{10}$ r", labelpad=2)
axA.text(np.sqrt(LO * HI), ymax * 1.29, "selection window\n0.30-0.75", ha="center", va="top", fontsize=5.5,
         color=S.MUTED, linespacing=1.1)
NAMES = {("mRNA", "X"): "X-restricted mRNA genes", ("lncRNA", "X"): "X-restricted lncRNAs",
         ("mRNA", "Y"): "Y-restricted mRNA genes", ("lncRNA", "Y"): "Y-restricted lncRNAs"}
handles = []
for mol, dirn in GROUPS:
    v = R[(R.molecule == mol) & (R.direction == dirn)].unsorted_ratio.values
    col, ls = STY[(mol, dirn)]
    z = int(np.sum(v == 0))
    handles.append(Line2D([], [], color=col, ls=ls, lw=1.2,
                          label=f"{NAMES[(mol, dirn)]}: n = {len(v):,}, median {np.median(v):.2f}" + (f" ({z} with r = 0)" if z else "")))
handles.append(Line2D([], [], color=S.MUTED, ls=(0, (3, 2)), lw=0.7, label="r = 0.5 (50/50 mixture expectation)"))
axA.legend(handles=handles, loc="upper left", bbox_to_anchor=(-0.02, -0.19), fontsize=5.5, handlelength=2.6,
           labelspacing=0.3, borderaxespad=0)
S.panel_label(fig, axA, "A", dx_mm=-11, dy_mm=2)

axB = fig.add_axes([0.645, fy(76.0), 0.32, 60.0 / H_MM])
ROWS = ["Restricted, ≥5 counts", f"r within {LO:.2f}-{HI:.2f}", f"Depth thinning\nrobustness ≥{ROBUST:.2f}",
        "Recurring in both\nreferences (Table 5)"]
COLS = [("mRNA", "X", "X-restricted\nmRNA"), ("mRNA", "Y", "Y-restricted\nmRNA"),
        ("lncRNA", "X", "X-restricted\nlncRNA"), ("lncRNA", "Y", "Y-restricted\nlncRNA")]
for j, (mol, dirn, _) in enumerate(COLS):
    col = S.C_X if dirn == "X" else S.C_Y
    top = steps[(mol, dirn)][0]
    for i, n in enumerate(steps[(mol, dirn)]):
        y = len(ROWS) - 1 - i
        a = 0 if n == 0 else 0.12 + 0.6 * np.log10(n + 1) / np.log10(top + 1)
        axB.add_patch(Rectangle((j, y), 1, 1, facecolor=col, alpha=a, edgecolor="none"))
        axB.text(j + 0.5, y + 0.5, f"{n:,}", ha="center", va="center", fontsize=6.5 if i < 3 else 7.5,
                 fontweight="bold" if i == 3 else "normal", color=S.INK)
for k in range(len(COLS) + 1):
    axB.axvline(k, color="white", lw=1.5)
for k in range(len(ROWS) + 1):
    axB.axhline(k, color="white", lw=1.5)
axB.axhline(1, color=S.INK, lw=0.6)
axB.set_xlim(0, len(COLS)); axB.set_ylim(0, len(ROWS))
axB.set_xticks(np.arange(len(COLS)) + 0.5); axB.set_xticklabels([c[2] for c in COLS], fontsize=5.5, linespacing=1.1)
axB.xaxis.tick_top(); axB.tick_params(axis="x", length=0, pad=2)
axB.set_yticks(np.arange(len(ROWS)) + 0.5); axB.set_yticklabels(ROWS[::-1], fontsize=5.5, linespacing=1.1)
axB.tick_params(axis="y", length=0, pad=3)
for s in axB.spines.values():
    s.set_visible(False)
fig.text(0.53, fy(79.91), "Rows 1-3: features summed over combinations (mRNA 4, lncRNA 8).\n"
                      "Row 4: distinct genes or lncRNA loci, matched between references by sequence.",
         ha="left", va="top", fontsize=5.5, color=S.MUTED, linespacing=1.25)
S.panel_label(fig, (0.515, fy(6.5)), "B")

x0, x1, ncol = 0.075, 0.97, 7
cw, gap_x = (x1 - x0) / ncol, 0.03
CH_MM, GAP_MM, TOP_MM = 25.5, 14.45, 103.0
first = None
for k, c in enumerate(cand):
    rI, cI = divmod(k, ncol)
    top = TOP_MM + rI * (CH_MM + GAP_MM)
    ax = fig.add_axes([x0 + cI * cw + gap_x, fy(top + CH_MM), cw - gap_x - 0.008, CH_MM / H_MM])
    first = first or ax
    vals = [c["mean_X"], c["mean_unsorted"], c["mean_Y"]]
    ax.bar([0, 1, 2], vals, width=0.68, color=[S.C_X, S.C_UNS, S.C_Y], zorder=2)
    for xi, key in enumerate(("per_combination_X", "per_combination_unsorted", "per_combination_Y")):
        pts = [float(v) for v in c[key].split(";")]
        ax.scatter(np.full(len(pts), xi) + np.linspace(-0.12, 0.12, len(pts)), pts, s=3, color="white",
                   edgecolors=S.INK, linewidths=0.4, zorder=4)
    exp = 0.5 * (c["mean_X"] if c["direction"] == "X" else c["mean_Y"])
    ax.plot([0.62, 1.38], [exp, exp], color=S.INK, lw=1.0, ls=(0, (2.2, 1.2)), zorder=5)
    ymx = max(max(float(v) for v in c[k2].split(";")) for k2 in ("per_combination_X", "per_combination_unsorted",
                                                                  "per_combination_Y"))
    ax.set_ylim(0, ymx * 1.12)
    ax.set_xlim(-0.55, 2.55)
    ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["X", "U", "Y"], fontsize=6)
    ax.tick_params(axis="x", length=0, pad=2)
    ax.locator_params(axis="y", nbins=4)
    ax.set_title(f"{c['fig_name']}\nr = {c['r_mean']:.2f}  ({c['n_combinations']} comb.)", fontsize=5.5, pad=3,
                 linespacing=1.2)
    if cI == 0:
        ax.set_ylabel("Mean normalized count", labelpad=2)
S.panel_label(fig, first, "C", dx_mm=-11, dy_mm=5)
key = [Rectangle((0, 0), 1, 1, color=S.C_X, label="X-sorted (X)"), Rectangle((0, 0), 1, 1, color=S.C_UNS, label="Unsorted (U)"),
       Rectangle((0, 0), 1, 1, color=S.C_Y, label="Y-sorted (Y)"),
       Line2D([], [], ls="", marker="o", ms=2.6, mfc="white", mec=S.INK, mew=0.5, label="single combination"),
       Line2D([], [], color=S.INK, lw=1.0, ls=(0, (2.2, 1.2)), label="50/50 expectation (0.5 × restricted fraction)")]
fig.legend(handles=key, loc="center", bbox_to_anchor=(0.54, fy(95.25)), ncol=5, fontsize=5.5, handlelength=1.6,
           columnspacing=1.4, handletextpad=0.4)

os.makedirs(P.SRC, exist_ok=True)
R[["molecule", "arm", "ref", "minlen", "combination", "direction", "id", "label", "mean_norm_X", "mean_norm_Y",
   "mean_norm_unsorted", "unsorted_ratio", "robustness", "in_window", "passes"]].to_csv(
    os.path.join(P.SRC, "Figure3AB_restricted_features.tsv"), sep="\t", index=False, float_format="%.6g")
pd.DataFrame([dict(molecule=m, direction=d, restricted=s[0], in_window=s[1], robust=s[2], in_both_references=s[3],
                   names=",".join(panel[(m, d)])) for (m, d), s in steps.items()]).to_csv(
    os.path.join(P.SRC, "Figure3B_selection_steps.tsv"), sep="\t", index=False)
pd.DataFrame(cand).to_csv(os.path.join(P.SRC, "Figure3C_candidates.tsv"), sep="\t", index=False, float_format="%.6f")
S.save(fig, P.OUT, "Figure3_mixture", log=log)
open(os.path.join(P.LOGS, "Figure3_mixture.log"), "w").write("\n".join(log_lines) + "\n")
