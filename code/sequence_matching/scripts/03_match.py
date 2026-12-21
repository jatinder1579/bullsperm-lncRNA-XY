#!/usr/bin/env python3
"""03_match.py - sequence matching, step 3: place each passer on the other reference, find what it lands on, group
passers into loci and link loci between the two references.
Usage: PROJECT_DIR=<analysis folder> python 03_match.py [r window, default 0.30-0.75]
in : work/ (steps 1-2), tables/T1_panel.tsv, figures/source_data/Figure3AB_restricted_features.tsv
out: results/locus_pairs.tsv, placements.tsv, landings.tsv (other windows: results/sweep/<window>/)"""

import sys
sys.dont_write_bytecode = True
import os, re
from collections import defaultdict
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.dirname(HERE)
WORK, RES, LOGS = (os.path.join(BASE, d) for d in ("work", "results", "logs"))
WINDOW = sys.argv[1] if len(sys.argv) > 1 else "0.30-0.75"
WLO, WHI = (float(x) for x in WINDOW.split("-"))
MAIN = WINDOW == "0.30-0.75"
if not MAIN:
    RES = os.path.join(RES, "sweep", WINDOW)
os.makedirs(RES, exist_ok=True)
# restriction must persist in >= 90% of depth-thinning draws
ROBUST = 0.90
T1 = os.path.join(os.environ["PROJECT_DIR"], "tables/T1_panel.tsv")
REFS = ("brahmanY", "ARSUCD2")
OTHER = {"brahmanY": "ARSUCD2", "ARSUCD2": "brahmanY"}
# placed: MAPQ >= 20, query coverage >= 0.50, identity >= 0.90; MAPQ 1-19 kept as 'relaxed only'
MAPQ_MIN, COV_MIN, ID_MIN, MAPQ_RELAXED = 20, 0.50, 0.90, 1

logf = open(os.path.join(LOGS, "03_match.log" if MAIN else f"03_match_{WINDOW}.log"), "w")
def log(s=""):
    print(s); logf.write(s + "\n"); logf.flush()

Q = pd.read_csv(os.path.join(WORK, "queries.tsv"), sep="\t")
P = pd.read_csv(os.path.join(WORK, "passers.tsv"), sep="\t")
R = pd.read_csv(os.path.join(os.environ["PROJECT_DIR"], "figures/source_data/Figure3AB_restricted_features.tsv"), sep="\t")
P["minlen"] = P.minlen.astype(int); R["minlen"] = R.minlen.astype(int)
# passer = restricted, r inside the window and robustness >= 0.90
R["in_window"] = R.unsorted_ratio.between(WLO, WHI)
R["passes"] = R.in_window & (R.robustness >= ROBUST)
P = P[P.unsorted_ratio.between(WLO, WHI) & (P.robustness >= ROBUST)].copy()
Q["minlen"] = Q.minlen.astype(int)
keep = set(zip(P.ref, P.molecule, np.where(P.molecule == "lncRNA", P.minlen, 0), P.id))
Q = Q[[k in keep for k in zip(Q.ref, Q.molecule, Q.minlen, Q.id)]].copy()
log(f"Window {WINDOW}: passers {len(P)} entries, query sequences {len(Q)}")

# placement: primary minimap2 alignment (PAF) of each query
CIG = re.compile(r"(\d+)([MIDNSHP=X])")
# aligned blocks on the target, split at introns (N); 1-based, inclusive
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

def read_paf(path):
    rows = []
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        tags = dict((t[:2], t[5:]) for t in f[12:])
        rows.append(dict(qid=f[0], qlen=int(f[1]), qstart=int(f[2]), qend=int(f[3]), strand=f[4], chrom=f[5],
                         tstart=int(f[7]), tend=int(f[8]), nmatch=int(f[9]), blen=int(f[10]), mapq=int(f[11]),
                         tp=tags.get("tp", ""), cigar=tags.get("cg", "")))
    return pd.DataFrame(rows)

place = []
for q in REFS:
    t = OTHER[q]
    paf = read_paf(os.path.join(WORK, f"{q}_to_{t}.paf"))
    prim = paf[paf.tp == "P"].sort_values("nmatch", ascending=False).drop_duplicates("qid")
    n_sec = paf[paf.tp == "S"].groupby("qid").size()
    qq = Q[Q.ref == q].merge(prim, on="qid", how="left")
    qq["n_secondary"] = qq.qid.map(n_sec).fillna(0).astype(int)
    qq["target_ref"] = t
    place.append(qq)
PL = pd.concat(place, ignore_index=True)
PL["cov"] = (PL.qend - PL.qstart) / PL.qlen
PL["identity"] = PL.nmatch / PL.blen
def status(r):
    if pd.isna(r.chrom):
        return "no alignment"
    bad = [s for s, ok in (("coverage", r["cov"] >= COV_MIN), ("identity", r.identity >= ID_MIN)) if not ok]
    if bad:
        return "fails " + "+".join(bad)
    if r.mapq >= MAPQ_MIN:
        return "placed"
    return "MAPQ 1-19 (relaxed only)" if r.mapq >= MAPQ_RELAXED else "MAPQ 0 (multi-copy)"
PL["placement"] = PL.apply(status, axis=1)

# landing: assembled or annotated exons overlapped by the aligned blocks
def status_lookup(ref):
    d = defaultdict(list)
    for r in R[R.ref == ref].itertuples():
        d[("lncRNA", (r.minlen, r.id)) if r.molecule == "lncRNA" else ("mRNA", r.id)].append(r)
    return d

def feature_status(rows, direction):
    same = [r for r in rows if r.direction == direction]
    if any(r.passes for r in same):
        return "passer"
    if same:
        return "restricted, r outside window" if not any(r.in_window for r in same) else "restricted, robustness < 0.90"
    if rows:
        return "restricted to the other fraction"
    return "not restricted"

land = []
for t in REFS:
    T = pd.read_csv(os.path.join(WORK, f"targets_{t}.tsv.gz"), sep="\t", dtype={"chrom": str})
    by_chrom = {c: g for c, g in T.groupby("chrom")}
    look = status_lookup(t)
    sub = PL[(PL.target_ref == t) & PL.placement.isin(["placed", "MAPQ 1-19 (relaxed only)"])]
    for r in sub.itertuples():
        sel = (P.ref == r.ref) & (P.molecule == r.molecule) & (P.id == r.id)
        if r.molecule == "lncRNA":
            sel &= P.minlen == int(r.minlen)
        dirs = set(P[sel].direction)
        assert len(dirs) == 1, (r.qid, dirs)
        direction = dirs.pop()
        g = by_chrom.get(r.chrom)
        if g is None:
            continue
        s, e = g.start.values, g.end.values
        hit = np.zeros(len(g), bool)
        for bs, be in blocks(r.tstart, r.cigar):
            hit |= (s <= be) & (e >= bs)
        h = g[hit]
        seen = set()
        for x in h.itertuples():
            if x.source == "assembly":
                key = ("lncRNA", (int(x.minlen), x.transcript_id)); feat = f"min{int(x.minlen)}|{x.transcript_id}"
            else:
                key = ("mRNA", x.gene); feat = f"gene|{x.gene}"
            if feat in seen:
                continue
            seen.add(feat)
            rows = look.get(key, [])
            land.append(dict(qid=r.qid, ref=r.ref, molecule=r.molecule, id=r.id, direction=direction, target_ref=t,
                             relaxed_only=r.placement != "placed", feature=feat, feature_molecule=key[0],
                             feature_key=key[1] if key[0] == "mRNA" else f"{key[1][0]}|{key[1][1]}",
                             feature_status=feature_status(rows, direction),
                             feature_biotype=getattr(x, "transcript_biotype", None) if x.source == "annotation" else "assembled"))
L = pd.DataFrame(land)

# loci within each reference: lncRNA passers with overlapping exons form one locus
def find(par, x):
    while par[x] != x:
        par[x] = par[par[x]]; x = par[x]
    return x

locus_of = {}
locus_info = {}
for ref in REFS:
    T = pd.read_csv(os.path.join(WORK, f"targets_{ref}.tsv.gz"), sep="\t", dtype={"chrom": str})
    for dirn in ("X", "Y"):
        pm = P[(P.ref == ref) & (P.molecule == "mRNA") & (P.direction == dirn)]
        for sym in sorted(set(pm.id)):
            lid = f"{ref}:mRNA:{dirn}:{sym}"
            locus_of[(ref, "mRNA", sym)] = lid
            locus_info[lid] = dict(ref=ref, molecule="mRNA", direction=dirn, members=[sym], labels={sym})
        pl = P[(P.ref == ref) & (P.molecule == "lncRNA") & (P.direction == dirn)]
        keys = sorted({(int(r.minlen), r.id) for r in pl.itertuples()})
        kset = set(keys)
        ex = T[(T.source == "assembly") & T.transcript_id.isin({k[1] for k in keys})]
        ex = ex[[(int(m), tid) in kset for m, tid in zip(ex.minlen, ex.transcript_id)]]
        par = {k: k for k in keys}
        exl = list(ex.itertuples())
        for i in range(len(exl)):
            for j in range(i + 1, len(exl)):
                a, b = exl[i], exl[j]
                if a.chrom == b.chrom and a.start <= b.end and b.start <= a.end:
                    ka, kb = (int(a.minlen), a.transcript_id), (int(b.minlen), b.transcript_id)
                    if ka != kb:
                        par[find(par, ka)] = find(par, kb)
        groups = defaultdict(list)
        for k in keys:
            groups[find(par, k)].append(k)
        for n, (root, ks) in enumerate(sorted(groups.items(), key=lambda x: x[1][0]), 1):
            ks_set = set(ks)
            e = ex[[(int(m), tid) in ks_set for m, tid in zip(ex.minlen, ex.transcript_id)]]
            lid = f"{ref}:lncRNA:{dirn}:L{n}"
            labs = set(pl[[(int(m), i) in ks_set for m, i in zip(pl.minlen, pl.id)]].label.dropna())
            locus_info[lid] = dict(ref=ref, molecule="lncRNA", direction=dirn, members=[f"min{m}|{t}" for m, t in ks],
                                   labels=labs, coords=f"{e.chrom.iloc[0]}:{e.start.min()}-{e.end.max()}")
            for k in ks:
                locus_of[(ref, "lncRNA", k)] = lid
log("Loci per reference (passers grouped): " + ", ".join(
    f"{ref} {m} {d}: {sum(1 for v in locus_info.values() if (v['ref'], v['molecule'], v['direction']) == (ref, m, d))}"
    for ref in REFS for m in ("mRNA", "lncRNA") for d in ("X", "Y")))

# links between loci of the two references (reciprocal = linked in both directions)
def q_locus(r):
    if r.molecule == "mRNA":
        return locus_of[(r.ref, "mRNA", r.id)]
    m = int(r.qid.split("|")[2][3:])
    return locus_of[(r.ref, "lncRNA", (m, r.id))]

links = set()
for r in L[L.feature_status == "passer"].itertuples():
    key = r.feature_key if r.feature_molecule == "mRNA" else (int(r.feature_key.split("|")[0]), r.feature_key.split("|", 1)[1])
    lt = locus_of.get((r.target_ref, r.feature_molecule, key))
    if lt is None or locus_info[lt]["direction"] != r.direction:
        continue
    links.add((q_locus(r), lt, bool(r.relaxed_only)))

pairs = defaultdict(lambda: dict(fwd_strict=False, rev_strict=False, fwd_relaxed=False, rev_relaxed=False))
for a, b, rel in links:
    la, lb = (a, b) if locus_info[a]["ref"] == "brahmanY" else (b, a)
    side = "fwd" if a == la else "rev"
    pairs[(la, lb)][f"{side}_{'relaxed' if rel else 'strict'}"] = True
rows = []
for (la, lb), f in pairs.items():
    A, B = locus_info[la], locus_info[lb]
    recip = f["fwd_strict"] and f["rev_strict"]
    one = f["fwd_strict"] or f["rev_strict"]
    rows.append(dict(direction=A["direction"], class_brahmanY=A["molecule"], class_ARSUCD2=B["molecule"],
                     same_class=A["molecule"] == B["molecule"],
                     link="reciprocal" if recip else ("one-way" if one else "relaxed MAPQ only"),
                     brahmanY_to_ARSUCD2=f["fwd_strict"], ARSUCD2_to_brahmanY=f["rev_strict"],
                     locus_brahmanY=la, locus_ARSUCD2=lb,
                     labels_brahmanY=",".join(sorted(A["labels"])) or "-", labels_ARSUCD2=",".join(sorted(B["labels"])) or "-",
                     coords_brahmanY=A.get("coords", ""), coords_ARSUCD2=B.get("coords", ""),
                     members_brahmanY=";".join(A["members"]), members_ARSUCD2=";".join(B["members"])))
LP = pd.DataFrame(rows).sort_values(["same_class", "link", "direction", "class_brahmanY"], ascending=[False, True, True, True])
LP.to_csv(os.path.join(RES, "locus_pairs.tsv"), sep="\t", index=False)
PL.drop(columns=["cigar"]).to_csv(os.path.join(RES, "placements.tsv"), sep="\t", index=False)
L.to_csv(os.path.join(RES, "landings.tsv"), sep="\t", index=False)

# summary in the log
log("\nPlacement of query transcripts (strict = MAPQ>=20, coverage>=0.5, identity>=0.9):")
log(PL.groupby(["ref", "molecule", "placement"]).size().to_string())
PL["feat"] = np.where(PL.molecule == "mRNA", PL.id, "min" + PL.minlen.astype(str) + "|" + PL.id)
g = PL.groupby(["ref", "molecule", "feat"]).placement.apply(lambda s: "placed" if (s == "placed").any() else
                                                         ("relaxed" if (s == "MAPQ 1-19 (relaxed only)").any() else "not placed"))
log("\nPer feature (mRNA gene placed if any isoform placed):")
log(g.groupby(level=[0, 1]).value_counts().to_string())

log("\nWhat each placed passer landed on (best status per passer, strict placements):")
order = ["passer", "restricted, robustness < 0.90", "restricted, r outside window", "restricted to the other fraction",
         "not restricted"]
Ls = L[~L.relaxed_only].copy()
Ls["rank"] = Ls.feature_status.map({s: i for i, s in enumerate(order)})
Ls["feat"] = Ls.qid.map(dict(zip(PL.qid, PL.feat)))
best = Ls.sort_values("rank").drop_duplicates(["ref", "molecule", "feat"])
log(best.groupby(["ref", "molecule", "direction", "feature_status"]).size().to_string())
placed_feats = set(g[g == "placed"].index)
nothing = sorted(placed_feats - set(zip(best.ref, best.molecule, best.feat)))
log(f"Placed passers that landed on no assembled transcript or annotated gene: {len(nothing)}")
for x in nothing:
    log(f"  {x}")

prim = LP[(LP.link == "reciprocal") & LP.same_class]
log(f"\nPRIMARY (reciprocal, same class): {len(prim)} locus pairs")
for (d, m), gg in prim.groupby(["direction", "class_brahmanY"]):
    log(f"  {d}-restricted {m}: {len(gg)}")
    for r in gg.itertuples():
        log(f"    brahmanY {r.labels_brahmanY} [{r.members_brahmanY}] {r.coords_brahmanY}  <->  ARSUCD2 {r.labels_ARSUCD2} "
            f"[{r.members_ARSUCD2}] {r.coords_ARSUCD2}")
for kind, sel in (("one-way, same class", (LP.link == "one-way") & LP.same_class),
                  ("relaxed MAPQ only, same class", (LP.link == "relaxed MAPQ only") & LP.same_class),
                  ("cross-class (any link)", ~LP.same_class)):
    gg = LP[sel]
    log(f"\n{kind}: {len(gg)}")
    for r in gg.itertuples():
        log(f"  {r.direction} {r.class_brahmanY}/{r.class_ARSUCD2} {r.link}: brahmanY {r.labels_brahmanY} [{r.members_brahmanY}] "
            f"<-> ARSUCD2 {r.labels_ARSUCD2} [{r.members_ARSUCD2}]  (b->A {r.brahmanY_to_ARSUCD2}, A->b {r.ARSUCD2_to_brahmanY})")

# members of the name-based panel that are also matched by sequence
t1 = pd.read_csv(T1, sep="\t")
log("\nEarlier name-based panel members under the sequence rule:")
for r in t1.itertuples():
    d, m = r.direction[0], r.molecule
    hit = prim[(prim.direction == d) & (prim.class_brahmanY == m) &
               prim.labels_brahmanY.str.split(",").apply(lambda s: r.id in s) &
               prim.labels_ARSUCD2.str.split(",").apply(lambda s: r.id in s)]
    any_link = LP[(LP.direction == d) & LP.labels_brahmanY.str.split(",").apply(lambda s: r.id in s) &
                  LP.labels_ARSUCD2.str.split(",").apply(lambda s: r.id in s)]
    log(f"  {m:6} {r.id:8}: {'RECOVERED (reciprocal)' if len(hit) else ('linked: ' + ','.join(any_link.link) if len(any_link) else 'NOT linked by sequence')}")
log("done")
