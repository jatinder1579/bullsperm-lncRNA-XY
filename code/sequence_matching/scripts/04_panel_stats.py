#!/usr/bin/env python3
"""04_panel_stats.py - step 4: Table 5 values (means over the passing entries) for every reciprocal same-class locus pair."""

import sys
sys.dont_write_bytecode = True
import os
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.dirname(HERE)
WORK, RES, LOGS = (os.path.join(BASE, d) for d in ("work", "results", "logs"))
T1 = os.path.join(os.environ["PROJECT_DIR"], "tables/T1_panel.tsv")

WINDOW = sys.argv[1] if len(sys.argv) > 1 else "0.30-0.75"
WLO, WHI = (float(x) for x in WINDOW.split("-"))
MAIN = WINDOW == "0.30-0.75"
if not MAIN:
    RES = os.path.join(RES, "sweep", WINDOW)
logf = open(os.path.join(LOGS, "04_panel_stats.log" if MAIN else f"04_panel_stats_{WINDOW}.log"), "w")
def log(s=""):
    print(s); logf.write(s + "\n"); logf.flush()

P = pd.read_csv(os.path.join(WORK, "passers.tsv"), sep="\t")
P["minlen"] = P.minlen.astype(int)
P = P[P.unsorted_ratio.between(WLO, WHI) & (P.robustness >= 0.90)].copy()
P["member"] = [i if m == "mRNA" else f"min{ml}|{i}" for m, ml, i in zip(P.molecule, P.minlen, P.id)]
LP = pd.read_csv(os.path.join(RES, "locus_pairs.tsv"), sep="\t")
prim = LP[(LP.link == "reciprocal") & LP.same_class].copy()
t1 = pd.read_csv(T1, sep="\t")

O = pd.read_csv(os.path.join(RES, "link_overlap_check.tsv"), sep="\t")
O["tmember"] = [t[5:] if t.startswith("gene|") else t for t in O.target]
def link_ok(qref, qmem, tmem):
    x = O[(O.ref == qref) & O.qmember.isin(qmem) & O.tmember.isin(tmem)]
    return (bool(x.best_landing.any()), x.frac_of_query_aligned.max() if len(x) else 0.0)
for col, qref, qcol, tcol in (("b_to_A", "brahmanY", "members_brahmanY", "members_ARSUCD2"),
                              ("A_to_b", "ARSUCD2", "members_ARSUCD2", "members_brahmanY")):
    res = [link_ok(qref, q.split(";"), t.split(";")) for q, t in zip(prim[qcol], prim[tcol])]
    prim[f"best_{col}"] = [a for a, _ in res]
    prim[f"frac_{col}"] = [b for _, b in res]
prim["overlap_ok"] = prim.best_b_to_A & prim.best_A_to_b
prim["old50_ok"] = (prim.frac_b_to_A >= 0.50) & (prim.frac_A_to_b >= 0.50)
log("Reciprocal pairs failing the best-landing check (not counted):")
for r in prim[~prim.overlap_ok].itertuples():
    log(f"  {r.members_brahmanY} (brahmanY) <-> {r.members_ARSUCD2} (ARSUCD2): best landing {r.best_b_to_A}/{r.best_A_to_b}; "
        f"share of query on target {100*r.frac_b_to_A:.1f}% / {100*r.frac_A_to_b:.1f}%")
dis = prim[prim.overlap_ok != prim.old50_ok]
log(f"Pairs where the best-landing rule and the earlier 50% rule disagree: {len(dis)}")
for r in dis.itertuples():
    log(f"  {r.members_brahmanY} <-> {r.members_ARSUCD2}: best-landing {'pass' if r.overlap_ok else 'fail'}, 50% rule "
        f"{'pass' if r.old50_ok else 'fail'} ({100*r.frac_b_to_A:.1f}% / {100*r.frac_A_to_b:.1f}%)")
prim = prim[prim.overlap_ok]

par = {}
def find(x):
    par.setdefault(x, x)
    while par[x] != x:
        par[x] = par[par[x]]; x = par[x]
    return x
for r in prim.itertuples():
    par[find(r.locus_brahmanY)] = find(r.locus_ARSUCD2)
prim["component"] = [find(x) for x in prim.locus_brahmanY]
agg = lambda s: ";".join(sorted(set(";".join(s).split(";"))))
labs = lambda s: ",".join(sorted(set(",".join(s).split(","))))
prim = prim.groupby("component").agg(direction=("direction", "first"), class_brahmanY=("class_brahmanY", "first"),
    labels_brahmanY=("labels_brahmanY", labs), labels_ARSUCD2=("labels_ARSUCD2", labs),
    coords_brahmanY=("coords_brahmanY", "first"), coords_ARSUCD2=("coords_ARSUCD2", "first"),
    members_brahmanY=("members_brahmanY", agg), members_ARSUCD2=("members_ARSUCD2", agg),
    frac_b_to_A=("frac_b_to_A", "min"), frac_A_to_b=("frac_A_to_b", "min")).reset_index(drop=True)
log(f"Recurring loci after the check and merging: {len(prim)}\n")

rows = []
for r in prim.itertuples():
    hits = []
    for ref, mem in (("brahmanY", r.members_brahmanY), ("ARSUCD2", r.members_ARSUCD2)):
        sel = P[(P.ref == ref) & (P.molecule == r.class_brahmanY) & (P.direction == r.direction) &
                P.member.isin(mem.split(";"))]
        hits.append(sel)
    h = pd.concat(hits)
    name_b, name_a = r.labels_brahmanY, r.labels_ARSUCD2
    shared = sorted(set(name_b.split(",")) & set(name_a.split(",")) - {"-"})
    rows.append(dict(
        molecule=r.class_brahmanY, direction=r.direction,
        name=(shared[0] if len(shared) == 1 else "/".join(shared)) if shared else f"{name_b} | {name_a}",
        in_current_table5=bool(shared) and any((t1.id == s).any() for s in shared),
        names_brahmanY=name_b, names_ARSUCD2=name_a,
        coords_brahmanY=r.coords_brahmanY, coords_ARSUCD2=r.coords_ARSUCD2,
        n_entries=len(h), n_combinations=h.combination.nunique(),
        combinations=";".join(sorted(h.combination.unique())),
        mean_norm_X=h.mean_norm_X.mean(), mean_norm_Y=h.mean_norm_Y.mean(), mean_norm_unsorted=h.mean_norm_unsorted.mean(),
        r_mean=h.unsorted_ratio.mean(), r_min=h.unsorted_ratio.min(), r_max=h.unsorted_ratio.max(),
        robustness_min=h.robustness.min(), robustness_max=h.robustness.max(),
        pct_query_on_target_min=round(100 * min(r.frac_b_to_A, r.frac_A_to_b), 1),
        members_brahmanY=r.members_brahmanY, members_ARSUCD2=r.members_ARSUCD2))
S = pd.DataFrame(rows).sort_values(["molecule", "direction", "in_current_table5", "name"], ascending=[True, True, False, True])
S.to_csv(os.path.join(RES, "proposed_panel.tsv"), sep="\t", index=False)

log("Check against the current Table 5 (values recomputed from the passing entries of the sequence-matched pair):")
for t in (t1.itertuples() if MAIN else []):
    s = S[(S.molecule == t.molecule) & (S.direction == t.direction[0]) & S.name.str.split("/").apply(lambda x: t.id in x)]
    if s.empty:
        log(f"  {t.id:8} not recovered as a reciprocal pair")
        continue
    s = s.iloc[0]
    same = (s.n_entries == t.n_combinations and abs(s.mean_norm_X - t.mean_norm_X) < 0.006 and
            abs(s.mean_norm_Y - t.mean_norm_Y) < 0.006 and abs(s.mean_norm_unsorted - t.mean_norm_unsorted) < 0.006 and
            abs(s.r_mean - t.unsorted_ratio) < 0.0006)
    log(f"  {t.id:8} {'SAME as Table 5' if same else 'DIFFERS'}: entries {s.n_entries} ({t.n_combinations}), "
        f"X {s.mean_norm_X:.2f} ({t.mean_norm_X}), Y {s.mean_norm_Y:.2f} ({t.mean_norm_Y}), "
        f"U {s.mean_norm_unsorted:.2f} ({t.mean_norm_unsorted}), r {s.r_mean:.3f} ({t.unsorted_ratio})")
log("\nAll reciprocal same-class pairs:")
for s in S.itertuples():
    log(f"  {s.direction}-restricted {s.molecule:6} {s.name:30} {'(Table 5)' if s.in_current_table5 else 'NEW':9} "
        f"comb {s.n_combinations} (entries {s.n_entries}); X {s.mean_norm_X:.1f} Y {s.mean_norm_Y:.1f} U {s.mean_norm_unsorted:.1f}; "
        f"r {s.r_mean:.3f} ({s.r_min:.3f}-{s.r_max:.3f}); {s.coords_ARSUCD2 or ''}")
log("done")
