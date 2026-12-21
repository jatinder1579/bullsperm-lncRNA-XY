#!/usr/bin/env python3
"""05_check_links.py - step 5: for each link, how much of the query's aligned sequence lies on the exons it landed on
(flags links carried by a short overlap). Report only."""

import sys
sys.dont_write_bytecode = True
import os, re
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.dirname(HERE)
WORK, RES, LOGS = (os.path.join(BASE, d) for d in ("work", "results", "logs"))
REFLOCAL = os.path.join(os.environ["PROJECT_DIR"], "reference_local")
OTHER = {"brahmanY": "ARSUCD2", "ARSUCD2": "brahmanY"}
CIG = re.compile(r"(\d+)([MIDNSHP=X])")
WINDOW = sys.argv[1] if len(sys.argv) > 1 else "0.30-0.75"
MAIN = WINDOW == "0.30-0.75"
if not MAIN:
    RES = os.path.join(RES, "sweep", WINDOW)

logf = open(os.path.join(LOGS, "05_check_links.log" if MAIN else f"05_check_links_{WINDOW}.log"), "w")
def log(s=""):
    print(s); logf.write(s + "\n"); logf.flush()

def blocks(tstart, cigar):
    out, pos, bs = [], tstart, tstart
    for n, op in CIG.findall(cigar):
        n = int(n)
        if op in "M=XD":
            pos += n
        elif op == "N":
            out.append((bs + 1, pos)); pos += n; bs = pos
    out.append((bs + 1, pos))
    return out

def merge(iv):
    iv = sorted(iv); out = []
    for s, e in iv:
        if out and s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out

def overlap(a, b):
    return sum(max(0, min(e1, e2) - max(s1, s2) + 1) for s1, e1 in a for s2, e2 in b)

paf = {}
for q in OTHER:
    for line in open(os.path.join(WORK, f"{q}_to_{OTHER[q]}.paf")):
        f = line.rstrip("\n").split("\t")
        tags = dict((t[:2], t[5:]) for t in f[12:])
        if tags.get("tp") == "P":
            if f[0] not in paf or int(f[9]) > paf[f[0]][2]:
                paf[f[0]] = (f[5], blocks(int(f[7]), tags["cg"]), int(f[9]))

L = pd.read_csv(os.path.join(RES, "landings.tsv"), sep="\t")
Lall = L[~L.relaxed_only]
L = Lall[Lall.feature_status == "passer"]
targets = {r: pd.read_csv(os.path.join(WORK, f"targets_{r}.tsv.gz"), sep="\t", dtype=str) for r in OTHER}
for r in OTHER:
    targets[r]["key"] = np.where(targets[r].source == "annotation", "gene|" + targets[r].gene.astype(str),
                                 "min" + targets[r].minlen.astype(str) + "|" + targets[r].transcript_id.astype(str))
    targets[r]["locus"] = np.where(targets[r].source == "annotation", "gene|" + targets[r].gene.astype(str),
                                   "min" + targets[r].minlen.astype(str) + "|" + targets[r].gene_id.astype(str))

def ov_of(qid, tref, keys, by_locus):
    chrom, bl, _ = paf[qid]
    T = targets[tref]
    ex = T[(T.chrom == chrom) & T.key.isin(keys)]
    qal = merge(bl)
    out = {}
    for k, g in ex.groupby("locus" if by_locus else "key"):
        out[k] = overlap(qal, merge([(int(a), int(b)) for a, b in zip(g.start, g.end)]))
    return out, sum(e - s + 1 for s, e in qal), ex

rows = []
for r in L.itertuples():
    T = targets[r.target_ref]
    ex1 = T[T.key == r.feature]
    chrom, bl, _ = paf[r.qid]
    ex1 = ex1[ex1.chrom == chrom]
    tex = merge([(int(a), int(b)) for a, b in zip(ex1.start, ex1.end)])
    qal = merge(bl)
    ov = overlap(qal, tex)
    aligned = sum(e - s + 1 for s, e in qal)
    target_len = sum(e - s + 1 for s, e in tex)
    land = Lall[Lall.qid == r.qid].feature
    if r.feature.startswith("gene|"):
        cand = [f for f in land if f.startswith("gene|")]
        per, _, _ = ov_of(r.qid, r.target_ref, cand, by_locus=False)
        tkey = r.feature
    else:
        ml = r.feature.split("|", 1)[0]
        cand = [f for f in land if f.startswith(ml + "|")]
        per, _, _ = ov_of(r.qid, r.target_ref, cand, by_locus=True)
        tkey = ex1.locus.iloc[0] if len(ex1) else None
    bestk = max(per, key=per.get) if per else None
    rows.append(dict(qid=r.qid, ref=r.ref, molecule=r.molecule, query=r.id,
                     qmember=r.id if r.molecule == "mRNA" else f"{r.qid.split('|')[2]}|{r.id}", target=r.feature,
                     overlap_bp=ov, frac_of_query_aligned=ov / aligned if aligned else 0,
                     frac_of_target_exons=ov / target_len if target_len else 0,
                     best_landing=bool(per) and per.get(tkey, 0) >= max(per.values()),
                     best_feature=bestk, best_overlap_bp=per.get(bestk, 0) if bestk else 0))
O = pd.DataFrame(rows)
anyb = O.groupby(["ref", "molecule", "qmember", "target"]).best_landing.any()
best = O.sort_values("overlap_bp", ascending=False).drop_duplicates(["ref", "molecule", "qmember", "target"]).copy()
best["best_landing"] = [anyb[(a, b, c, d)] for a, b, c, d in zip(best.ref, best.molecule, best.qmember, best.target)]
best.to_csv(os.path.join(RES, "link_overlap_check.tsv"), sep="\t", index=False)
pd.set_option("display.width", 250)
log("Passer-to-passer landings, best isoform per query/target (overlap of the aligned query with the target's exons;")
log("best_landing = the target is the gene/locus this query overlaps most):")
log(best.drop(columns=["qid", "qmember"]).sort_values(["molecule", "frac_of_query_aligned"]).to_string(index=False,
    formatters={"frac_of_query_aligned": "{:.3f}".format, "frac_of_target_exons": "{:.3f}".format}))

LP = pd.read_csv(os.path.join(RES, "locus_pairs.tsv"), sep="\t")
mr = LP[(LP.class_brahmanY == "mRNA") | (LP.class_ARSUCD2 == "mRNA")]
want = {"brahmanY": set(mr.members_brahmanY.str.split(";").sum()), "ARSUCD2": set(mr.members_ARSUCD2.str.split(";").sum())}
lnc = LP[LP.class_brahmanY == "lncRNA"]
want["brahmanY"] |= set(lnc.labels_brahmanY.str.split(",").sum()) - {"-"}
want["ARSUCD2"] |= set(lnc.labels_ARSUCD2.str.split(",").sum()) - {"-"}
log("\nNCBI product names:")
for ref, genes in want.items():
    seen = {}
    pat = re.compile(r'gene "([^"]+)".*?product "([^"]+)"')
    for line in open(f"{REFLOCAL}/{ref}/annotation_stringtie.gtf"):
        if "\ttranscript\t" not in line:
            continue
        m = pat.search(line)
        if m and m.group(1) in genes and m.group(1) not in seen:
            seen[m.group(1)] = (m.group(2), line.split("\t")[0], line.split("\t")[3])
    for g in sorted(genes):
        log(f"  {ref:8} {g:14} {seen.get(g, ('not found', '', ''))}")
log("done")
