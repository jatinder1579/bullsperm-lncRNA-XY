#!/usr/bin/env python3
"""06_sweep_and_table5.py - step 6: the sequence-matched panel at each r window and Table 5 (best padj, other
windows at which a member is retained, raw- vs normalized-count restriction)."""

import sys
sys.dont_write_bytecode = True
import os
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.dirname(HERE)
WORK, RES, LOGS = (os.path.join(BASE, d) for d in ("work", "results", "logs"))
PROJECT = os.environ["PROJECT_DIR"]
RR = f"{PROJECT}"
FEATURES = f"{PROJECT}/figures/source_data/Figure3AB_restricted_features.tsv"
SWEEP_NAME = f"{RR}/tables/T1_window_sweep.tsv"
RAREF = f"{RR}/qc_report/rarefaction_check"
MAIN = "0.30-0.75"
WINDOWS = ["0.30-0.75", "0.35-0.70", "0.40-0.60", "0.33-0.83", "0.25-1.00", "0.10-2.00"]
NARROWER = ["0.35-0.70", "0.40-0.60"]

logf = open(os.path.join(LOGS, "06_sweep_and_table5.log"), "w")
def log(s=""):
    print(s); logf.write(s + "\n"); logf.flush()

R = pd.read_csv(FEATURES, sep="\t")
R["minlen"] = R.minlen.astype(int)

nb = pd.read_csv(SWEEP_NAME, sep="\t").fillna({"ids": ""})
bad = 0
log("Name-based sweep recomputed from the feature table (check of the inputs at every window):")
for w in WINDOWS:
    lo, hi = (float(x) for x in w.split("-"))
    p = R[R.unsorted_ratio.between(lo, hi) & (R.robustness >= 0.90) & R.label.notna()]
    for mol in ("mRNA", "lncRNA"):
        for d in ("X", "Y"):
            g = p[(p.molecule == mol) & (p.direction == d)]
            ids = sorted(set(g[g.ref == "brahmanY"].label) & set(g[g.ref == "ARSUCD2"].label))
            want = nb[(nb.window == w) & (nb.molecule == mol) & (nb.direction == f"{d}_sperm")].ids.iloc[0]
            want = sorted(x for x in want.split(",") if x)
            ok = ids == want
            bad += not ok
            if not ok:
                log(f"  FAIL {w} {mol} {d}: {ids} vs {want}")
log(f"  {'all 24 window x molecule x direction sets reproduced' if not bad else f'{bad} sets differ'}")
if bad:
    raise SystemExit("inputs do not reproduce the name-based sweep")

def panel(w):
    d = RES if w == MAIN else os.path.join(RES, "sweep", w)
    s = pd.read_csv(os.path.join(d, "proposed_panel.tsv"), sep="\t")
    s["set_b"] = s.members_brahmanY.str.split(";").apply(set)
    s["set_a"] = s.members_ARSUCD2.str.split(";").apply(set)
    return s
PAN = {w: panel(w) for w in WINDOWS}
main = PAN[MAIN].reset_index(drop=True)

def same_locus(row, other):
    return other[(other.molecule == row.molecule) & (other.direction == row.direction) &
                 other.set_b.apply(lambda s: bool(s & row.set_b)) & other.set_a.apply(lambda s: bool(s & row.set_a))]

rows = []
log("\nSequence-matched panel size per window (name-based in brackets):")
for w in WINDOWS:
    s = PAN[w]
    for mol in ("mRNA", "lncRNA"):
        for d in ("X", "Y"):
            g = s[(s.molecule == mol) & (s.direction == d)]
            nbn = nb[(nb.window == w) & (nb.molecule == mol) & (nb.direction == f"{d}_sperm")].n.iloc[0]
            added = [r.name for r in g.itertuples() if w != MAIN and same_locus(r, main).empty]
            rows.append(dict(window=w, molecule=mol, direction=d, n_sequence=len(g), n_name=int(nbn),
                             names=",".join(sorted(g.name)), not_in_main=",".join(sorted(added))))
            log(f"  {w} {mol:6} {d}: {len(g):3d} ({nbn:3d})" + (f"   not in main panel: {', '.join(sorted(added))}" if added else ""))
SW = pd.DataFrame(rows)
SW.to_csv(os.path.join(RES, "window_sweep_sequence_matched.tsv"), sep="\t", index=False)

log("\nMain-window members lost at wider windows (should be none):")
for w in ("0.33-0.83", "0.25-1.00", "0.10-2.00"):
    lost = [r.name for r in main.itertuples() if same_locus(r, PAN[w]).empty]
    log(f"  {w}: {', '.join(lost) if lost else 'none'}")

_cache = {}
def raref(ref, mol, arm, ml):
    pre = f"{ref}_{arm}_min{ml}" if mol == "lncRNA" else f"{ref}_min{ml}"
    f = f"{RAREF}/{pre}_{mol}_ct5_nit1000_seed42_rarefaction_summary.tsv"
    if f not in _cache:
        _cache[f] = pd.read_csv(f, sep="\t").drop_duplicates("id").set_index("id")
    return _cache[f]

P = R[R.unsorted_ratio.between(0.30, 0.75) & (R.robustness >= 0.90)].copy()
P["member"] = [i if m == "mRNA" else f"min{ml}|{i}" for m, ml, i in zip(P.molecule, P.minlen, P.id)]
CHR = {**{f"NC_{37327 + n:06d}.1": str(n) for n in range(1, 30)}, "NC_037357.1": "X", "NC_082638.1": "Y", "NC_006853.1": "MT"}
CHRB = {**{f"NC_{40075 + n:06d}.1": str(n) for n in range(1, 30)}, "NC_040105.1": "X", "CM011803.1": "Y (graft)"}
TA = pd.read_csv(os.path.join(WORK, "targets_ARSUCD2.tsv.gz"), sep="\t", dtype=str)
TA = TA[TA.source == "annotation"]
TB = pd.read_csv(os.path.join(WORK, "targets_brahmanY.tsv.gz"), sep="\t", dtype=str)
TB = TB[TB.source == "annotation"]
def gene_chr(T, genes, table):
    c = sorted(set(T[T.gene.isin(genes)].chrom))
    return ",".join(table.get(x, "unplaced") for x in c)

t5 = []
for r in main.itertuples():
    e = P[(P.molecule == r.molecule) & (P.direction == r.direction) &
          (((P.ref == "brahmanY") & P.member.isin(r.set_b)) | ((P.ref == "ARSUCD2") & P.member.isin(r.set_a)))]
    st = []
    for x in e.itertuples():
        rs = raref(x.ref, x.molecule, x.arm, x.minlen).loc[x.id]
        st.append(dict(padj=rs.DE_padj, lfc=rs.DE_log2FoldChange_shrunk,
                       raw=str(rs[f"orig_{x.direction}_exclusive_RAW"]).upper() == "TRUE",
                       norm=str(rs[f"orig_{x.direction}_exclusive_NORMALIZED"]).upper() == "TRUE",
                       combo=x.combination))
    st = pd.DataFrame(st)
    if r.molecule == "mRNA":
        chr_a = gene_chr(TA, r.set_a, CHR); chr_b = gene_chr(TB, r.set_b, CHRB)
    else:
        chr_a = CHR.get(r.coords_ARSUCD2.split(":")[0], "unplaced"); chr_b = CHRB.get(r.coords_brahmanY.split(":")[0], "unplaced")
    kept = [w for w in NARROWER if not same_locus(r, PAN[w]).empty]
    wider = [w for w in ("0.33-0.83", "0.25-1.00") if not same_locus(r, PAN[w]).empty]
    t5.append(dict(molecule=r.molecule, restricted_to=f"{r.direction}_sperm", name=r.name, in_current_table5=r.in_current_table5,
                   names_brahmanY=r.names_brahmanY, names_ARSUCD2=r.names_ARSUCD2, chr_ARSUCD2=chr_a, chr_brahmanY=chr_b,
                   coords_ARSUCD2=r.coords_ARSUCD2 if isinstance(r.coords_ARSUCD2, str) else "",
                   coords_brahmanY=r.coords_brahmanY if isinstance(r.coords_brahmanY, str) else "",
                   n_combinations=r.n_combinations, n_entries=r.n_entries, combinations=r.combinations,
                   mean_X=r.mean_norm_X, mean_Y=r.mean_norm_Y, mean_U=r.mean_norm_unsorted,
                   r_mean=r.r_mean, r_min=r.r_min, r_max=r.r_max, best_padj=st.padj.min(),
                   lfc_signs="+".join(sorted({"neg" if v < 0 else "pos" for v in st.lfc})),
                   entries_raw_restricted=int(st.raw.sum()), entries_normalized_restricted=int(st.norm.sum()),
                   normalized_fails=";".join(st[~st.norm].combo),
                   also_retained_at=", ".join(kept) if kept else "none", retained_wider=", ".join(wider),
                   pct_query_on_target_min=r.pct_query_on_target_min,
                   members_brahmanY=r.members_brahmanY, members_ARSUCD2=r.members_ARSUCD2))
T5 = pd.DataFrame(t5)

import re
def products(ref, genes):
    pat, out = re.compile(r'gene "([^"]+)".*?product "([^"]+)"'), {}
    for line in open(f"{os.environ['PROJECT_DIR']}/reference_local/{ref}/annotation_stringtie.gtf"):
        if "\ttranscript\t" in line:
            m = pat.search(line)
            if m and m.group(1) in genes and m.group(1) not in out:
                out[m.group(1)] = re.sub(r", transcript variant .*$", "", m.group(2))
    return out
gb = set(T5.names_brahmanY.str.split(",").sum()) - {"-"}
ga = set(T5.names_ARSUCD2.str.split(",").sum()) - {"-"}
PRB, PRA = products("brahmanY", gb), products("ARSUCD2", ga)
def mb(coords):
    return f"{int(coords.split(':')[1].split('-')[0]) / 1e6:.2f} Mb"
tab, line1, line2 = [], [], []
for t in T5.itertuples():
    b, a = t.names_brahmanY, t.names_ARSUCD2
    if t.molecule == "mRNA":
        tn = a if a == b else f"{a} (brahmanY {b})"
        l1, l2 = a, ("" if a == b else PRA.get(a, ""))
    elif a != "-" and a == b:
        tn, l1, l2 = a, "lncRNA", f"near {a}"
    elif a != "-":
        tn, l1, l2 = f"{a} (brahmanY {b}, {PRB.get(b, '')})", "lncRNA", f"near {a}"
    elif b != "-":
        tn, l1, l2 = f"{b} (brahmanY only)", "lncRNA", f"near {b}"
    else:
        tn, l1, l2 = f"none ({mb(t.coords_ARSUCD2)})", "lncRNA", f"chr {t.chr_ARSUCD2}, {mb(t.coords_ARSUCD2)}"
    tab.append(tn); line1.append(l1); line2.append(l2)
T5["table_name"], T5["fig_line1"], T5["fig_line2"] = tab, line1, line2
T5["products_ARSUCD2"] = [",".join(PRA.get(g, "") for g in a.split(",") if g != "-") for a in T5.names_ARSUCD2]
T5["products_brahmanY"] = [",".join(PRB.get(g, "") for g in b.split(",") if g != "-") for b in T5.names_brahmanY]
T5["order"] = T5.molecule.map({"mRNA": 0, "lncRNA": 1})
T5 = T5.sort_values(["order", "restricted_to", "in_current_table5", "name"], ascending=[True, True, False, True]).drop(columns="order")
T5.to_csv(os.path.join(RES, "Table5_sequence_matched.tsv"), sep="\t", index=False)

CUR = {"BGN": (2.4e-4, "0.35-0.70, 0.40-0.60"), "GATA1": (3.8e-4, "0.35-0.70"), "HDAC6": (2.7e-2, "0.35-0.70, 0.40-0.60"),
       "NAP1L3": (3.3e-3, "0.35-0.70, 0.40-0.60"), "PDHA1": (1.4e-3, "0.35-0.70"), "PRRG3": (1.9e-3, "0.35-0.70, 0.40-0.60"),
       "SYP": (3.7e-5, "none"), "WAS": (6.5e-4, "0.35-0.70"), "IGF2BP2": (4.9e-2, "0.35-0.70"), "NLRP3": (3.4e-3, "none"),
       "SLC4A3": (3.1e-2, "0.35-0.70, 0.40-0.60"), "TMTC2": (2.6e-2, "0.35-0.70")}
log("\nCurrent Table 5 members: best padj and 'Also retained at' (current values in brackets):")
for t in T5[T5.in_current_table5].itertuples():
    cp, ca = CUR[t.name]
    ok = float(f"{t.best_padj:.1e}") == cp and t.also_retained_at == ca
    bad += not ok
    log(f"  {'OK  ' if ok else 'DIFF'} {t.name:8} padj {t.best_padj:.1e} ({cp:.1e}); retained at {t.also_retained_at} ({ca})")
log("\nAll members (main window):")
for t in T5.itertuples():
    log(f"  {t.restricted_to} {t.molecule:6} {t.table_name:50} {'' if t.in_current_table5 else 'NEW'} chr {t.chr_ARSUCD2} (brahmanY {t.chr_brahmanY}); "
        f"comb {t.n_combinations}; {t.mean_X:.1f}/{t.mean_Y:.1f}/{t.mean_U:.1f}; r {t.r_mean:.2f} ({t.r_min:.2f}-{t.r_max:.2f}); "
        f"padj {t.best_padj:.1e}; lfc {t.lfc_signs}; also {t.also_retained_at}; wider {t.retained_wider}; "
        f"raw {t.entries_raw_restricted}/{t.n_entries}, normalized {t.entries_normalized_restricted}/{t.n_entries}"
        + (f" (normalized fails: {t.normalized_fails})" if t.normalized_fails else ""))
log("done" if not bad else f"done with {bad} differences")
