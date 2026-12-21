#!/usr/bin/env python3
"""01_prepare.py - sequence matching, step 1: query transcripts (restricted transcripts of the widest r window),
exon tables of both references and query GTFs. Writes ../work and ../logs."""

import sys
sys.dont_write_bytecode = True
import os, re, gzip
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.dirname(HERE)
WORK, LOGS = os.path.join(BASE, "work"), os.path.join(BASE, "logs")
os.makedirs(WORK, exist_ok=True); os.makedirs(LOGS, exist_ok=True)
PROJECT = os.environ["PROJECT_DIR"]
OR = os.path.join(os.environ["PROJECT_DIR"], "results")
REFLOCAL = os.path.join(os.environ["PROJECT_DIR"], "reference_local")
FEATURES = f"{PROJECT}/figures/source_data/Figure3AB_restricted_features.tsv"
REFS, MINLENS = ("brahmanY", "ARSUCD2"), (200, 100)

logf = open(os.path.join(LOGS, "01_prepare.log"), "w")
def log(s=""):
    print(s); logf.write(s + "\n"); logf.flush()

ATTR = {k: re.compile(k + r' "([^"]*)"') for k in ("gene_id", "transcript_id", "gene", "transcript_biotype")}
def attr(s, k):
    m = ATTR[k].search(s)
    return m.group(1) if m else None

def read_exons(path, keys):
    out = []
    for ch in pd.read_csv(path, sep="\t", header=None, comment="#", usecols=[0, 2, 3, 4, 6, 8], chunksize=500_000,
                          names=["chrom", "type", "start", "end", "strand", "attr"], dtype={0: str}):
        ch = ch[ch.type == "exon"].drop(columns="type")
        for k in keys:
            ch[k] = ch.attr.str.extract(k + r' "([^"]*)"', expand=False)
        out.append(ch.drop(columns="attr"))
    return pd.concat(out, ignore_index=True)

R = pd.read_csv(FEATURES, sep="\t")
SWEEP_LO, SWEEP_HI, ROBUST = 0.10, 2.00, 0.90
P = R[(R.robustness >= ROBUST) & R.unsorted_ratio.between(SWEEP_LO, SWEEP_HI)].copy()
log(f"Restricted features: {len(R)}; robust and r within {SWEEP_LO:.2f}-{SWEEP_HI:.2f} (query set): {len(P)}; "
    f"of these passing the main window 0.30-0.75: {int(P.passes.sum())}")
log(P.groupby(["molecule", "direction", "ref"]).size().to_string())

queries = []
for ref in REFS:
    tabs = []
    for ml in MINLENS:
        path = f"{OR}/05_assembly/{ref}/minlen{ml}/merged.gtf"
        e = read_exons(path, ["transcript_id", "gene_id"])
        e["source"], e["minlen"] = "assembly", ml
        tabs.append(e)
        log(f"{ref} min{ml}: merged.gtf exons {len(e):,}, transcripts {e.transcript_id.nunique():,}")
    ann = read_exons(f"{REFLOCAL}/{ref}/annotation_stringtie.gtf", ["transcript_id", "gene_id", "gene", "transcript_biotype"])
    ann["gene"] = ann.gene.fillna(ann.gene_id)
    log(f"{ref} annotation: exons {len(ann):,}, transcripts {ann.transcript_id.nunique():,}, genes {ann.gene.nunique():,}")
    a2 = ann.assign(source="annotation", minlen=0)
    tabs.append(a2)
    T = pd.concat(tabs, ignore_index=True)
    T.to_csv(os.path.join(WORK, f"targets_{ref}.tsv.gz"), sep="\t", index=False, compression="gzip")

    gtf = []
    pr = P[P.ref == ref]
    for ml in MINLENS:
        ids = set(pr[(pr.molecule == "lncRNA") & (pr.minlen == ml)].id)
        e = tabs[MINLENS.index(ml)]
        e = e[e.transcript_id.isin(ids)]
        miss = ids - set(e.transcript_id)
        if miss:
            raise SystemExit(f"{ref} min{ml}: lncRNA passers missing from merged.gtf: {sorted(miss)[:5]}")
        for tid, g in e.groupby("transcript_id"):
            qid = f"{ref}|lncRNA|min{ml}|{tid}"
            queries.append(dict(ref=ref, qid=qid, molecule="lncRNA", minlen=ml, id=tid, tx=tid, n_exons=len(g)))
            gtf.append(g.assign(qid=qid))
        log(f"{ref} min{ml}: lncRNA query transcripts {len(ids)}")
    syms = set(pr[pr.molecule == "mRNA"].id)
    a = ann[ann.gene.isin(syms)]
    miss = syms - set(a.gene)
    if miss:
        raise SystemExit(f"{ref}: mRNA passers missing from annotation: {sorted(miss)[:5]}")
    for sym, g in a.groupby("gene"):
        if (g.transcript_biotype == "mRNA").any():
            g = g[g.transcript_biotype == "mRNA"]
        for tid, gt in g.groupby("transcript_id"):
            qid = f"{ref}|mRNA|{sym}|{tid}"
            queries.append(dict(ref=ref, qid=qid, molecule="mRNA", minlen=0, id=sym, tx=tid, n_exons=len(gt)))
            gtf.append(gt.assign(qid=qid))
    log(f"{ref}: mRNA query genes {len(syms)}, transcripts {sum(1 for q in queries if q['ref'] == ref and q['molecule'] == 'mRNA')}")
    G = pd.concat(gtf, ignore_index=True)
    with open(os.path.join(WORK, f"query_{ref}.gtf"), "w") as fh:
        for r in G.itertuples():
            strand = r.strand if r.strand in "+-" else "+"
            fh.write(f"{r.chrom}\tquery\texon\t{r.start}\t{r.end}\t.\t{strand}\t.\t"
                     f'gene_id "{r.qid}"; transcript_id "{r.qid}";\n')

Q = pd.DataFrame(queries)
Q.to_csv(os.path.join(WORK, "queries.tsv"), sep="\t", index=False)
P.to_csv(os.path.join(WORK, "passers.tsv"), sep="\t", index=False)
log(f"\nQuery transcripts: {len(Q)} ({Q.groupby(['ref', 'molecule']).size().to_dict()})")
log("done")
