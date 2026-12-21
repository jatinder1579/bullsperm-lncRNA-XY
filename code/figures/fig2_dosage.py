#!/usr/bin/env python3
"""fig2_dosage.py - Figure 2: log2((mean X_sperm + 1) / (mean Y_sperm + 1)) of every transcript passing the
pre-filter, for X-linked, autosomal and Y-linked transcripts (mRNA, multi- and mono-exonic lncRNA)."""

import sys
sys.dont_write_bytecode = True
import os
import numpy as np
import pandas as pd
import paths as P
import figstyle as S

log_lines = []
def log(s=""):
    print(s); log_lines.append(s)

cond = P.read_conditions()
XS = [a for a, c in cond.items() if c == "X_sperm"]; YS = [a for a, c in cond.items() if c == "Y_sperm"]
SETS = [("mRNA", "multi", "mRNA_multi", "mRNA"),
        ("lncRNA", "multi", "lncRNA_multi", "Multi-exonic lncRNA"),
        ("lncRNA", "mono", "lncRNA_mono", "Mono-exonic lncRNA")]

parts = []
for mol, arm, sname, _ in SETS:
    for ref in P.REFS:
        for ml in P.MLS:
            nc = P.read_matrix(P.normalized_counts(ref, mol, arm, ml))
            ch = (pd.read_csv(P.chromosome_map(ref, mol, arm, ml), sep="\t", header=None, names=["id", "seqid"])
                    .drop_duplicates("id").set_index("id")["seqid"]).reindex(nc.index)
            if ch.isna().any():
                raise SystemExit(f"{ref} {sname} {ml}: {ch.isna().sum()} features without a chromosome")
            cls = np.where(ch == P.XACC[ref], "X", np.where(ch == P.YACC[ref], "Y",
                           np.where(ch.isin(P.AUTOSOMES[ref]), "autosomal", "unplaced_or_MT")))
            mx, my = nc[XS].mean(axis=1), nc[YS].mean(axis=1)
            parts.append(pd.DataFrame({"set": sname, "ref": ref, "minlen": ml, "feature_id": nc.index, "seqid": ch.values,
                                       "class": cls, "mean_X_sperm": mx.values, "mean_Y_sperm": my.values,
                                       "log2_X_over_Y": np.log2((mx.values + 1) / (my.values + 1))}))
df = pd.concat(parts, ignore_index=True)

def summary(v, cl):
    r = v if cl != "Y" else -v
    nz = r[r != 0]
    return dict(n=len(r), median_ratio_predicted=2 ** np.median(r), pct_predicted_direction=100 * np.mean(nz > 0),
                ratio_of_means=np.nan)

rows = []
for (sname, ref, ml, cl), g in df[df["class"] != "unplaced_or_MT"].groupby(["set", "ref", "minlen", "class"], sort=False):
    s = summary(g["log2_X_over_Y"].values, cl)
    hi, lo = (g.mean_X_sperm, g.mean_Y_sperm) if cl != "Y" else (g.mean_Y_sperm, g.mean_X_sperm)
    s["ratio_of_means"] = hi.mean() / lo.mean()
    rows.append(dict(set=sname, ref=ref, minlen=ml, chrom_class=cl, **s))
summ = pd.DataFrame(rows)

s19 = pd.read_csv(P.S19, sep="\t", dtype={"track": str})
log("Check against S19_gradient.tsv (n, median ratio, % predicted direction, ratio of means):")
bad = 0
for _, t in s19.iterrows():
    m = summ[(summ.set == t.set) & (summ.ref == t.ref) & (summ.minlen == t.track) & (summ.chrom_class == t["class"])]
    if len(m) != 1:
        log(f"  MISSING {t.ref} {t.set} {t.track} {t['class']}"); bad += 1; continue
    m = m.iloc[0]
    ok = (m.n == t.n and abs(m.median_ratio_predicted - t.median_ratio) <= 0.005 + 1e-9
          and abs(m.pct_predicted_direction - t.pct_concordant) <= 0.05 + 1e-9 and abs(m.ratio_of_means - t.mean_ratio) <= 0.005 + 1e-9)
    bad += not ok
    log(f"  {'PASS' if ok else 'FAIL'} {t.ref:8} {t.set:12} {t.track} {t['class']}: n {m.n} ({t.n}), median {m.median_ratio_predicted:.4f} "
        f"({t.median_ratio}), % {m.pct_predicted_direction:.2f} ({t.pct_concordant}), mean ratio {m.ratio_of_means:.4f} ({t.mean_ratio})")
n_sex = len(summ[summ.chrom_class != "autosomal"])
log(f"  {len(s19) - bad}/{len(s19)} S19 rows reproduced; this script has {n_sex} X/Y rows")
if bad or n_sex != len(s19):
    raise SystemExit("S19 not reproduced - figure not drawn")

fig = S.figure(S.COL2_MM, 82)
L, R, B, T, GAP = 0.075, 0.995, 0.19, 0.86, 0.035
w = (R - L - 2 * GAP) / 3
order = [("X", "X-linked", S.C_X), ("autosomal", "Autosomal", S.C_AUT), ("Y", "Y-linked", S.C_Y)]
vals = df[df["class"] != "unplaced_or_MT"]
ylo, yhi = np.floor(vals.log2_X_over_Y.min()) - 0.5, np.ceil(vals.log2_X_over_Y.max()) + 1.6
ytxt = np.ceil(vals[vals["class"].isin(["X", "Y"])].log2_X_over_Y.max()) + 0.6
pooled = []
for i, (mol, arm, sname, title) in enumerate(SETS):
    ax = fig.add_axes([L + i * (w + GAP), B, w, T - B])
    ax.axhline(0, color=S.MUTED, lw=0.6, ls=(0, (3, 2)), zorder=1)
    ticks = []
    for j, (cl, lab, col) in enumerate(order):
        v = vals[(vals.set == sname) & (vals["class"] == cl)].log2_X_over_Y.values
        if len(v) == 0:
            continue
        vp = ax.violinplot([v], positions=[j], widths=0.78, showextrema=False, showmedians=False)
        for b in vp["bodies"]:
            b.set_facecolor(col); b.set_edgecolor("none"); b.set_alpha(1.0); b.set_zorder(2)
        med = np.median(v)
        ax.plot([j - 0.2, j + 0.2], [med, med], color=S.INK, lw=1.1, solid_capstyle="butt", zorder=3)
        combos = summ[(summ.set == sname) & (summ.chrom_class == cl)]
        refs = sorted(combos.ref.unique())
        note = "" if len(refs) == 2 else f"\n({refs[0]} only)"
        ticks.append((j, f"{lab}\nn = {len(v):,}{note}"))
        if cl in ("X", "Y"):
            lo_p, hi_p = combos.pct_predicted_direction.min(), combos.pct_predicted_direction.max()
            ax.text(j, ytxt, f"{lo_p:.1f}-{hi_p:.1f}%\nhigher in {cl}-sperm", ha="center", va="bottom", fontsize=5.5,
                    color=S.INK, linespacing=1.15)
        pooled.append(dict(set=sname, chrom_class=cl, n_pooled=len(v), median_log2_X_over_Y=med,
                           combinations=len(combos), references="+".join(refs)))
    ax.set_xticks([t[0] for t in ticks]); ax.set_xticklabels([t[1] for t in ticks], fontsize=6, linespacing=1.15)
    ax.tick_params(axis="x", length=0, pad=3)
    ax.set_xlim(-0.6, 2.6); ax.set_ylim(ylo, yhi)
    ax.set_yticks(np.arange(np.ceil(ylo / 4) * 4, yhi, 4))
    ax.set_title(title, fontsize=7, pad=4, color=S.INK, fontweight="bold")
    if i == 0:
        ax.set_ylabel(r"$\log_2$[(X-sperm + 1) / (Y-sperm + 1)]" + "\nper transcript", labelpad=2)
    else:
        ax.tick_params(axis="y", labelleft=False)
    S.panel_label(fig, ax, "ABC"[i], dx_mm=-9 if i == 0 else -3, dy_mm=3)

os.makedirs(P.SRC, exist_ok=True)
summ.to_csv(os.path.join(P.SRC, "Figure2_per_combination.tsv"), sep="\t", index=False, float_format="%.6g")
pd.DataFrame(pooled).to_csv(os.path.join(P.SRC, "Figure2_pooled.tsv"), sep="\t", index=False, float_format="%.6g")
vals.to_csv(os.path.join(P.SRC, "Figure2_values.tsv.gz"), sep="\t", index=False, float_format="%.6g")
log("\nPooled per panel (what the violins show):")
for p in pooled:
    log(f"  {p['set']:12} {p['chrom_class']:9} n {p['n_pooled']:>7,}  median log2 {p['median_log2_X_over_Y']:+.3f}  "
        f"({p['combinations']} combinations, {p['references']})")
log("\nPer combination, % in predicted direction (labels):")
for (sname, cl), g in summ[summ.chrom_class != "autosomal"].groupby(["set", "chrom_class"], sort=False):
    log(f"  {sname:12} {cl}: {g.pct_predicted_direction.min():.1f}-{g.pct_predicted_direction.max():.1f}%  "
        f"median ratio {g.median_ratio_predicted.min():.2f}-{g.median_ratio_predicted.max():.2f}x")
S.save(fig, P.OUT, "Figure2_dosage", log=log)
open(os.path.join(P.LOGS, "Figure2_dosage.log"), "w").write("\n".join(log_lines) + "\n")
