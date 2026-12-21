#!/usr/bin/env python3
"""r8_03_link.py - step 3: links tested lncRNA loci between the references by sequence (MAPQ >= 20, coverage >= 0.5,
identity >= 0.9; best landing = locus with the largest exon overlap, bedtools intersect)."""

import sys
sys.dont_write_bytecode = True
import os, re, subprocess
from collections import defaultdict
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
R8 = os.path.dirname(HERE)
WORK, RES, LOGS = (os.path.join(R8, d) for d in ("work", "results", "logs"))
os.makedirs(RES, exist_ok=True)
BEDTOOLS = "bedtools"
OTHER = {"brahmanY": "ARSUCD2", "ARSUCD2": "brahmanY"}
MAPQ_MIN, COV_MIN, ID_MIN = 20, 0.50, 0.90
logf = open(os.path.join(LOGS, "r8_03_link.log"), "w")
def log(s=""):
    print(s); logf.write(s + "\n"); logf.flush()

CIG = re.compile(r"(\d+)([MIDNSHP=X])")
def blocks(tstart, cigar):
    out, pos, bs = [], tstart, tstart
    for n, op in CIG.findall(cigar):
        n = int(n)
        if op in "M=XD":
            pos += n
        elif op == "N":
            out.append((bs, pos)); pos += n; bs = pos
    out.append((bs, pos))
    return out

TT = pd.read_csv(os.path.join(WORK, "tested.tsv"), sep="\t")
TT["locus"] = TT.ref + "|" + TT.arm + "|min" + TT.minlen.astype(str) + "|" + TT.gene_id
qid2locus = dict(zip(TT.qid, TT.locus))
L = TT.sort_values("padj").drop_duplicates("locus").set_index("locus")[["ref", "arm", "minlen", "gene_id", "transcript_id",
                                                                         "padj", "log2FoldChange_shrunk"]]
L["n_tested_tx"] = TT.groupby("locus").size()
L["DE"] = L.padj < 0.05
tested_gene = set(zip(TT.ref, TT.arm, TT.minlen, TT.gene_id))

place, bed_rows = [], {}
for q, t in OTHER.items():
    rows = []
    for line in open(os.path.join(WORK, f"{q}_to_{t}.paf")):
        f = line.rstrip("\n").split("\t")
        tags = dict((x[:2], x[5:]) for x in f[12:])
        if tags.get("tp") != "P":
            continue
        rows.append((f[0], int(f[1]), int(f[2]), int(f[3]), f[5], int(f[7]), int(f[9]), int(f[10]), int(f[11]), tags.get("cg", "")))
    paf = pd.DataFrame(rows, columns=["qid", "qlen", "qs", "qe", "chrom", "ts", "nmatch", "blen", "mapq", "cigar"])
    paf = paf.sort_values("nmatch", ascending=False).drop_duplicates("qid")
    qq = TT[TT.ref == q][["qid"]].merge(paf, on="qid", how="left")
    qq["cov"] = (qq.qe - qq.qs) / qq.qlen
    qq["identity"] = qq.nmatch / qq.blen
    qq["placement"] = np.select(
        [qq.chrom.isna(), qq["cov"] < COV_MIN, qq.identity < ID_MIN, qq.mapq < MAPQ_MIN],
        ["no alignment", "coverage < 0.5", "identity < 0.9", "MAPQ < 20 (multi-copy)"], "placed")
    qq["ref"] = q
    place.append(qq.drop(columns="cigar"))
    out = os.path.join(WORK, f"blocks_{q}_to_{t}.bed")
    with open(out, "w") as fh:
        for r in qq[qq.placement == "placed"].itertuples():
            for s, e in blocks(int(r.ts), r.cigar):
                fh.write(f"{r.chrom}\t{s}\t{e}\t{r.qid}\n")
    bed_rows[q] = out
PL = pd.concat(place, ignore_index=True)
PL["locus"] = PL.qid.map(qid2locus)
log("Placement of tested lncRNA transcripts (strict = MAPQ>=20, coverage>=0.5, identity>=0.9):")
log(PL.groupby(["ref", "placement"]).size().to_string())

links = []
for q, t in OTHER.items():
    res = subprocess.run([BEDTOOLS, "intersect", "-a", bed_rows[q], "-b", os.path.join(WORK, f"loci_{t}.bed"), "-wo"],
                         capture_output=True, text=True, check=True).stdout
    ov = pd.read_csv(pd.io.common.StringIO(res), sep="\t", header=None,
                     names=["c1", "s1", "e1", "qid", "c2", "s2", "e2", "tlocus", "bp"])
    ov = ov.groupby(["qid", "tlocus"]).bp.sum().reset_index()
    ov["q_ml"] = ov.qid.str.split("|").str[2]
    ov = ov[ov.tlocus.str.split("|").str[0] == ov.q_ml]
    mx = ov.groupby("qid").bp.transform("max")
    best = ov[ov.bp == mx].copy()
    best["arm"] = best.qid.str.split("|").str[1]
    best["ml"] = best.q_ml.str[3:].astype(int)
    best["t_gene"] = best.tlocus.str.split("|", n=1).str[1]
    best["tested_same_arm"] = [(t, a, m, g) in tested_gene for a, m, g in zip(best.arm, best.ml, best.t_gene)]
    best["q_locus"] = best.qid.map(qid2locus)
    best["t_locus"] = t + "|" + best.arm + "|min" + best.ml.astype(str) + "|" + best.t_gene
    best["qref"] = q
    links.append(best)
    nq = PL[(PL.ref == q) & (PL.placement == "placed")].qid.nunique()
    log(f"{q} -> {t}: placed {nq:,}; with any overlap at the same threshold {ov.qid.nunique():,}; best landing on a locus "
        f"tested in the same arm {best[best.tested_same_arm].qid.nunique():,}")
B = pd.concat(links, ignore_index=True)
B.to_csv(os.path.join(WORK, "best_landings.tsv.gz"), sep="\t", index=False, compression="gzip")

E = B[B.tested_same_arm][["q_locus", "t_locus"]].drop_duplicates()
directed = set(zip(E.q_locus, E.t_locus))
pairs = {(a, b) for a, b in directed if (b, a) in directed and a.startswith("brahmanY|")}
oneway = {(a, b) for a, b in directed if (b, a) not in directed}
par = {}
def find(x):
    par.setdefault(x, x)
    while par[x] != x:
        par[x] = par[par[x]]; x = par[x]
    return x
for a, b in pairs:
    par[find(a)] = find(b)
comp = defaultdict(lambda: {"brahmanY": set(), "ARSUCD2": set()})
for a, b in pairs:
    c = find(a); comp[c]["brahmanY"].add(a); comp[c]["ARSUCD2"].add(b)
rows = []
for c, sides in comp.items():
    r = dict()
    any_l = next(iter(sides["brahmanY"]))
    r["arm"], r["minlen"] = L.loc[any_l, "arm"], L.loc[any_l, "minlen"]
    for ref in ("brahmanY", "ARSUCD2"):
        s = L.loc[sorted(sides[ref])].sort_values("padj")
        top = s.iloc[0]
        r[f"loci_{ref}"] = ";".join(s.index.str.split("|").str[3])
        r[f"n_loci_{ref}"] = len(s)
        r[f"tx_{ref}"] = top.transcript_id
        r[f"padj_{ref}"] = top.padj
        r[f"lfc_{ref}"] = top.log2FoldChange_shrunk
        r[f"DE_{ref}"] = bool(top.padj < 0.05)
    rows.append(r)
C = pd.DataFrame(rows).sort_values(["arm", "minlen", "padj_brahmanY"], ascending=[False, False, True])
C.to_csv(os.path.join(RES, "matched_loci.tsv"), sep="\t", index=False)
log(f"\nReciprocal locus pairs: {len(pairs):,}; merged into {len(C):,} matched loci; one-way links {len(oneway):,}")
log(f"matched loci with >1 locus on a side: brahmanY {int((C.n_loci_brahmanY > 1).sum())}, ARSUCD2 {int((C.n_loci_ARSUCD2 > 1).sum())}")

matched = set().union(*[s["brahmanY"] | s["ARSUCD2"] for s in comp.values()]) if comp else set()
best_any = B.groupby("q_locus").tested_same_arm.any()
oneway_src = {a for a, b in oneway}
pl_locus = PL.groupby("locus").placement.apply(lambda s: "placed" if (s == "placed").any() else
                                               ("MAPQ < 20 (multi-copy)" if (s == "MAPQ < 20 (multi-copy)").any() else s.iloc[0]))
def reason(locus):
    if locus in matched:
        return "matched"
    p = pl_locus.get(locus, "no alignment")
    if p != "placed":
        return f"not placed: {p}"
    if locus not in best_any.index:
        return "placed, no assembled locus at that position"
    if not best_any[locus]:
        return "placed, lands on a locus not tested in this arm"
    return "one-way link only"
DEL = L[L.DE].copy()
DEL["status"] = [reason(x) for x in DEL.index]
DEL.reset_index().to_csv(os.path.join(RES, "DE_loci_status.tsv"), sep="\t", index=False)
log("\nDE loci by matching status:")
log(DEL.groupby(["ref", "arm", "minlen", "status"]).size().to_string())
log("done")
