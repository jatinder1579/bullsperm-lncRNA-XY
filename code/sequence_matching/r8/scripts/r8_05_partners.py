#!/usr/bin/env python3
"""r8_05_partners.py - step 5: cis-partner genes of loci matched and DE in both references (Table S24C), and whether
shared partner genes mark the same lncRNA locus by sequence."""

import sys
sys.dont_write_bytecode = True
import os
from collections import defaultdict
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
R8 = os.path.dirname(HERE)
SM = os.path.dirname(R8)
WORK, RES, LOGS = (os.path.join(R8, d) for d in ("work", "results", "logs"))
CIS = os.path.join(os.environ["PROJECT_DIR"], "qc_report/cis_pair_concordance.tsv")
logf = open(os.path.join(LOGS, "r8_05_partners.log"), "w")
def log(s=""):
    print(s); logf.write(s + "\n"); logf.flush()

TT = pd.read_csv(os.path.join(WORK, "tested.tsv"), sep="\t")
C = pd.read_csv(os.path.join(RES, "matched_loci.tsv"), sep="\t")
cis = pd.read_csv(CIS, sep="\t")
part = {(r.ref, r.arm, int(r.minlen), r.lnc_transcript): r.partner_gene for r in cis.itertuples()}
gene_tx = TT[TT.padj < 0.05].groupby(["ref", "arm", "minlen", "gene_id"]).transcript_id.apply(list).to_dict()

def partners(ref, arm, ml, loci):
    out = set()
    for g in loci.split(";"):
        for tx in gene_tx.get((ref, arm, ml, g), []):
            p = part.get((ref, arm, ml, tx))
            if isinstance(p, str):
                out.add(p)
    return out

B = C[C.DE_brahmanY & C.DE_ARSUCD2].copy()
rows = []
for r in B.itertuples():
    pb = partners("brahmanY", r.arm, r.minlen, r.loci_brahmanY)
    pa = partners("ARSUCD2", r.arm, r.minlen, r.loci_ARSUCD2)
    cat = ("same partner" if pb & pa else "different partners" if pb and pa else
           "partner in brahmanY only" if pb else "partner in ARSUCD2 only" if pa else "no partner in either")
    rows.append(dict(arm=r.arm, minlen=r.minlen, tx_brahmanY=r.tx_brahmanY, tx_ARSUCD2=r.tx_ARSUCD2,
                     partner_brahmanY=",".join(sorted(pb)) or "-", partner_ARSUCD2=",".join(sorted(pa)) or "-", partner_match=cat,
                     padj_brahmanY=r.padj_brahmanY, padj_ARSUCD2=r.padj_ARSUCD2,
                     lfc_brahmanY=r.lfc_brahmanY, lfc_ARSUCD2=r.lfc_ARSUCD2,
                     direction="X_sperm higher" if r.lfc_brahmanY < 0 else "Y_sperm higher",
                     same_direction=(r.lfc_brahmanY < 0) == (r.lfc_ARSUCD2 < 0)))
P = pd.DataFrame(rows).sort_values(["arm", "minlen", "partner_match", "partner_ARSUCD2"], ascending=[False, False, True, True])
P.to_csv(os.path.join(RES, "DE_both_matched_with_partners.tsv"), sep="\t", index=False)
log("Sequence-matched lncRNA loci DE in both references, by cis-partner agreement:")
log(P.groupby(["arm", "minlen", "partner_match"]).size().to_string())
log(f"total {len(P)}; distinct partner genes (either reference): "
    f"{len(set(','.join(P.partner_brahmanY).split(',')) | set(','.join(P.partner_ARSUCD2).split(',')) - {'-'})}")
for r in P.itertuples():
    log(f"  {r.arm:5} min{r.minlen} {r.tx_brahmanY:16} {r.partner_brahmanY:14} | {r.tx_ARSUCD2:16} {r.partner_ARSUCD2:14} "
        f"{r.partner_match:24} {r.direction}; same direction {r.same_direction}")

comp_of = {}
for i, r in enumerate(C.itertuples()):
    for g in r.loci_brahmanY.split(";"):
        comp_of[("brahmanY", r.arm, r.minlen, g)] = i
    for g in r.loci_ARSUCD2.split(";"):
        comp_of[("ARSUCD2", r.arm, r.minlen, g)] = i
tx_gene = dict(zip(zip(TT.ref, TT.arm, TT.minlen, TT.transcript_id), TT.gene_id))
rows2 = []
for (arm, ml), g in cis.groupby(["arm", "minlen"]):
    pb = defaultdict(set); pa = defaultdict(set)
    for r in g.itertuples():
        (pb if r.ref == "brahmanY" else pa)[r.partner_gene].add(r.lnc_transcript)
    for gene in sorted(set(pb) & set(pa)):
        cb = {comp_of.get(("brahmanY", arm, int(ml), tx_gene.get(("brahmanY", arm, int(ml), t)))) for t in pb[gene]}
        ca = {comp_of.get(("ARSUCD2", arm, int(ml), tx_gene.get(("ARSUCD2", arm, int(ml), t)))) for t in pa[gene]}
        same = bool((cb & ca) - {None})
        rows2.append(dict(arm=arm, minlen=int(ml), partner_gene=gene, lnc_brahmanY=",".join(sorted(pb[gene])),
                          lnc_ARSUCD2=",".join(sorted(pa[gene])),
                          same_locus_by_sequence=same,
                          note="same lncRNA locus" if same else
                               ("different lncRNAs near the same gene" if (cb - {None}) and (ca - {None}) else
                                "at least one side not matchable by sequence")))
S = pd.DataFrame(rows2)
S.to_csv(os.path.join(RES, "S24_shared_partners_by_sequence.tsv"), sep="\t", index=False)
log(f"\nS24 shared partner genes: {len(S)} combination entries, {S.partner_gene.nunique()} distinct genes")
log(S.groupby(["arm", "minlen", "note"]).size().to_string())
log("distinct genes marking the same locus in at least one combination: "
    f"{S[S.same_locus_by_sequence].partner_gene.nunique()} ({', '.join(sorted(S[S.same_locus_by_sequence].partner_gene.unique()))})")
log("distinct genes never marking the same locus: "
    f"{', '.join(sorted(set(S.partner_gene) - set(S[S.same_locus_by_sequence].partner_gene)))}")

T5 = pd.read_csv(os.path.join(SM, "results", "Table5_sequence_matched.tsv"), sep="\t")
log("\nTable 5 lncRNA loci found among the DE-in-both matched loci (same arm and length threshold):")
bad = 0
for t in T5[T5.molecule == "lncRNA"].itertuples():
    hit = False
    for m in t.members_brahmanY.split(";"):
        ml, tx = m.split("|", 1)
        for arm in ("multi", "mono"):
            g = tx_gene.get(("brahmanY", arm, int(ml[3:]), tx))
            i = comp_of.get(("brahmanY", arm, int(ml[3:]), g)) if g else None
            if i is not None and C.iloc[i].DE_brahmanY and C.iloc[i].DE_ARSUCD2:
                hit = True
    bad += not hit
    log(f"  {'OK  ' if hit else 'MISS'} {t.table_name}")
log("done" if not bad else f"done ({bad} Table 5 lncRNAs not found - check)")
