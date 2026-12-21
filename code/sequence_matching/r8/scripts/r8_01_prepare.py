#!/usr/bin/env python3
"""r8_01_prepare.py - lncRNA agreement between references, step 1: every tested lncRNA (Y_vs_X) with its StringTie
locus, padj and shrunken log2FC; query GTFs; merged exons of every assembled locus."""

import sys
sys.dont_write_bytecode = True
import os
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
R8 = os.path.dirname(HERE)
SM = os.path.dirname(R8)
WORK, LOGS = os.path.join(R8, "work"), os.path.join(R8, "logs")
os.makedirs(WORK, exist_ok=True); os.makedirs(LOGS, exist_ok=True)
OR = os.path.join(os.environ["PROJECT_DIR"], "results")
REFS, ARMS, MLS = ("brahmanY", "ARSUCD2"), ("multi", "mono"), (200, 100)
logf = open(os.path.join(LOGS, "r8_01_prepare.log"), "w")
def log(s=""):
    print(s); logf.write(s + "\n"); logf.flush()

def de_table(ref, arm, ml):
    if arm == "multi":
        return f"{OR}/07_DE/{ref}/lncRNA/minlen{ml}/results/Y_vs_X.tsv"
    return f"{OR}/mono_arm/{ref}/07_DE/lncRNA/minlen{ml}/results/Y_vs_X.tsv"

tested = []
for ref in REFS:
    T = pd.read_csv(os.path.join(SM, "work", f"targets_{ref}.tsv.gz"), sep="\t", dtype={"chrom": str, "minlen": str})
    A = T[T.source == "assembly"].copy()
    A["minlen"] = A.minlen.astype(float).astype(int)
    A["start"] = A.start.astype(int); A["end"] = A.end.astype(int)
    gtf = []
    for arm in ARMS:
        for ml in MLS:
            d = pd.read_csv(de_table(ref, arm, ml), sep="\t", usecols=["transcript_id", "log2FoldChange_shrunk", "padj"])
            d = d[d.padj.notna()].drop_duplicates("transcript_id")
            e = A[(A.minlen == ml) & A.transcript_id.isin(set(d.transcript_id))]
            miss = set(d.transcript_id) - set(e.transcript_id)
            if miss:
                raise SystemExit(f"{ref} {arm} {ml}: {len(miss)} tested lncRNAs missing from merged.gtf, e.g. {sorted(miss)[:3]}")
            g = e.drop_duplicates("transcript_id").set_index("transcript_id").gene_id
            d["gene_id"] = d.transcript_id.map(g)
            d["ref"], d["arm"], d["minlen"] = ref, arm, ml
            d["qid"] = ref + "|" + arm + "|min" + str(ml) + "|" + d.transcript_id
            tested.append(d)
            q = e.merge(d[["transcript_id", "qid"]], on="transcript_id")
            gtf.append(q)
            log(f"{ref:8} {arm:5} min{ml}: tested {len(d):6,} transcripts in {d.gene_id.nunique():6,} loci; "
                f"DE (padj<0.05) {int((d.padj < 0.05).sum()):3d} transcripts in {d[d.padj < 0.05].gene_id.nunique():3d} loci")
    G = pd.concat(gtf, ignore_index=True)
    with open(os.path.join(WORK, f"query_{ref}.gtf"), "w") as fh:
        for r in G.itertuples():
            strand = r.strand if r.strand in "+-" else "+"
            fh.write(f"{r.chrom}\tquery\texon\t{r.start}\t{r.end}\t.\t{strand}\t.\tgene_id \"{r.qid}\"; transcript_id \"{r.qid}\";\n")
    A["locus"] = "min" + A.minlen.astype(str) + "|" + A.gene_id
    A = A.sort_values(["locus", "chrom", "start"])
    prev_end = A.groupby(["locus", "chrom"]).end.transform(lambda s: s.cummax().shift())
    A["new"] = (A.start > prev_end + 1) | prev_end.isna()
    A["block"] = A.new.cumsum()
    M = A.groupby("block").agg(chrom=("chrom", "first"), start=("start", "min"), end=("end", "max"), locus=("locus", "first"))
    M = M.sort_values(["chrom", "start"])
    M.assign(start0=M.start - 1)[["chrom", "start0", "end", "locus"]].to_csv(
        os.path.join(WORK, f"loci_{ref}.bed"), sep="\t", header=False, index=False)
    log(f"{ref}: query transcripts {G.qid.nunique():,}; target loci {M.locus.nunique():,} ({len(M):,} merged exon intervals)")
TT = pd.concat(tested, ignore_index=True)
TT.to_csv(os.path.join(WORK, "tested.tsv"), sep="\t", index=False)
log(f"total tested lncRNA transcripts: {len(TT):,}")
log("done")
