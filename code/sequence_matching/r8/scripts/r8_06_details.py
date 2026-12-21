#!/usr/bin/env python3
"""r8_06_details.py - step 6: location of unmatched DE loci, product names of partner genes that differ between the
references, and DE-in-both counts if one-way links are accepted."""

import sys
sys.dont_write_bytecode = True
import os, re
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
R8 = os.path.dirname(HERE)
SM = os.path.dirname(R8)
WORK, RES, LOGS = (os.path.join(R8, d) for d in ("work", "results", "logs"))
logf = open(os.path.join(LOGS, "r8_06_details.log"), "w")
def log(s=""):
    print(s); logf.write(s + "\n"); logf.flush()

TT = pd.read_csv(os.path.join(WORK, "tested.tsv"), sep="\t")
D = pd.read_csv(os.path.join(RES, "DE_loci_status.tsv"), sep="\t")
chrom = {}
for ref in ("brahmanY", "ARSUCD2"):
    T = pd.read_csv(os.path.join(SM, "work", f"targets_{ref}.tsv.gz"), sep="\t", dtype=str, usecols=["chrom", "transcript_id", "source", "minlen"])
    T = T[T.source == "assembly"].drop_duplicates(["minlen", "transcript_id"])
    for r in T.itertuples():
        chrom[(ref, int(float(r.minlen)), r.transcript_id)] = r.chrom
def cls(ref, ml, tx):
    c = chrom.get((ref, ml, tx), "")
    if c.startswith("NW_"):
        return "unplaced scaffold"
    if c in ("CM011803.1", "NC_082638.1"):
        return "Y"
    if c in ("NC_040105.1", "NC_037357.1"):
        return "X"
    return "autosome" if c.startswith("NC_") else "other"
D["chrom_class"] = [cls(r, m, t) for r, m, t in zip(D.ref, D.minlen, D.transcript_id)]
D["matched"] = D.status == "matched"
D.to_csv(os.path.join(RES, "DE_loci_status.tsv"), sep="\t", index=False)
log("DE loci by arm, matched or not, and chromosome class:")
log(D.groupby(["arm", "matched", "chrom_class"]).size().unstack(fill_value=0).to_string())
for arm in ("multi", "mono"):
    u = D[(D.arm == arm) & ~D.matched]
    log(f"{arm}: unmatched DE loci {len(u)}; on unplaced scaffolds or Y {int(u.chrom_class.isin(['unplaced scaffold', 'Y']).sum())} "
        f"({100 * u.chrom_class.isin(['unplaced scaffold', 'Y']).mean():.0f}%)")
    m = D[(D.arm == arm) & D.matched]
    log(f"{arm}: matched DE loci {len(m)}; on unplaced scaffolds or Y {int(m.chrom_class.isin(['unplaced scaffold', 'Y']).sum())}")

P = pd.read_csv(os.path.join(RES, "DE_both_matched_with_partners.tsv"), sep="\t")
dif = P[P.partner_match == "different partners"][["partner_brahmanY", "partner_ARSUCD2"]].drop_duplicates()
want = {"brahmanY": set(dif.partner_brahmanY), "ARSUCD2": set(dif.partner_ARSUCD2)}
pat = re.compile(r'gene "([^"]+)".*?product "([^"]+)"')
prod = {}
for ref, genes in want.items():
    for line in open(f"{os.environ['PROJECT_DIR']}/reference_local/{ref}/annotation_stringtie.gtf"):
        if "\ttranscript\t" in line:
            m = pat.search(line)
            if m and m.group(1) in genes and (ref, m.group(1)) not in prod:
                prod[(ref, m.group(1))] = re.sub(r", transcript variant .*$", "", m.group(2))
log("\nPartner genes that differ between the references (NCBI product names):")
for r in dif.itertuples():
    log(f"  brahmanY {r.partner_brahmanY} ({prod.get(('brahmanY', r.partner_brahmanY), '?')})  |  ARSUCD2 {r.partner_ARSUCD2} "
        f"({prod.get(('ARSUCD2', r.partner_ARSUCD2), '?')})")

B = pd.read_csv(os.path.join(WORK, "best_landings.tsv.gz"), sep="\t")
B = B[B.tested_same_arm][["q_locus", "t_locus"]].drop_duplicates()
L = TT.sort_values("padj").drop_duplicates(["ref", "arm", "minlen", "gene_id"])
L["locus"] = L.ref + "|" + L.arm + "|min" + L.minlen.astype(str) + "|" + L.gene_id
de = set(L[L.padj < 0.05].locus)
ow = D[D.status == "one-way link only"].copy()
ow["locus"] = ow.ref + "|" + ow.arm + "|min" + ow.minlen.astype(str) + "|" + ow.gene_id
tgt = B.groupby("q_locus").t_locus.apply(set)
ow["target_DE"] = [bool(tgt.get(x, set()) & de) for x in ow.locus]
log("\nOne-way-only DE loci whose landing locus is also DE (would add to 'DE in both' if one-way links were accepted):")
log(ow.groupby(["ref", "arm", "minlen"]).target_DE.agg(["size", "sum"]).to_string())
log("done")
