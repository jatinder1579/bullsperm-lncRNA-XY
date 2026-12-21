#!/usr/bin/env python3
"""build_candidate_coordinates.py - lookup from DE lncRNA transcripts to named loci (cis-partner gene or position),
read by build_T1_panel.py."""

import sys, os, glob, re
import pandas as pd

CONC, CISP, RARE, GRAD, GFF, OUT = sys.argv[1:7]
ROBUST = 0.90
CHR1 = {"ARSUCD2": ("NC_037328.1", "NC_037357.1"), "brahmanY": ("NC_040076.1", "NC_040105.1")}

def chr_label(ref, acc):
    first, x = CHR1[ref]
    if acc == x:
        return "X"
    n = int(acc.split("_")[1].split(".")[0]) - int(first.split("_")[1].split(".")[0]) + 1
    return f"chr{n}" if acc.startswith("NC_") and 1 <= n <= 29 else acc

conc = pd.read_csv(CONC, sep="\t")
cp = pd.read_csv(CISP, sep="\t")
shared = {g for s in cp["shared_genes"].dropna() for g in s.split(",")}

rows = []
for f in sorted(glob.glob(os.path.join(RARE, "*_lncRNA_ct5_*_unsorted_dilution_check.tsv"))):
    ref, arm, ml = os.path.basename(f).split("_")[:3]
    ml = int(ml.replace("min", ""))
    d = pd.read_csv(f, sep="\t")
    r = pd.read_csv(f.replace("unsorted_dilution_check", "rarefaction_summary"), sep="\t")
    d = d.merge(r[["id", "robustness_rate_if_X_exclusive", "robustness_rate_if_Y_exclusive"]],
                on="id", how="left")
    for dirn in ("X", "Y"):
        s = d[(d[f"orig_{dirn}_exclusive"] == True) &
              (d[f"robustness_rate_if_{dirn}_exclusive"] >= ROBUST)]
        rows += [(ref, arm, ml, i, dirn) for i in s["id"]]
rx = pd.DataFrame(rows, columns=["ref", "arm", "minlen", "lnc_transcript", "dirn"])
m = conc.merge(rx, on=["ref", "arm", "minlen", "lnc_transcript"])
m = m[m["partner_gene"].isin(shared)]

def tx_info(ref, ml, wanted):
    out = {}
    path = os.path.join(GFF, ref, f"minlen{ml}", "gffcmp.annotated.gtf")
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "exon":
                continue
            t = re.search(r'transcript_id "([^"]+)"', f[8]).group(1)
            if t not in wanted:
                continue
            a, b = int(f[3]), int(f[4])
            sq, st, en, sd, n, bp = out.get(t, (f[0], a, b, f[6], 0, 0))
            out[t] = (sq, min(st, a), max(en, b), sd, n + 1, bp + b - a + 1)
    return out

recs = []
for (ref, arm, ml), sub in m.groupby(["ref", "arm", "minlen"]):
    info = tx_info(ref, ml, set(sub["lnc_transcript"]))
    gc = os.path.join(GRAD, f".grad_chr_{ref}_lncRNA_{arm}_{ml}.tsv")
    ch = (pd.read_csv(gc, sep="\t", header=None, names=["id", "chrom"])
            .drop_duplicates("id").set_index("id")["chrom"])
    for _, x in sub.iterrows():
        sq, st, en, sd, n, bp = info[x["lnc_transcript"]]
        recs.append(dict(gene=x["partner_gene"], dirn=x["dirn"], ref=ref, arm=arm, ml=ml,
                         tx=x["lnc_transcript"],
                         chrom=chr_label(ref, ch.get(x["lnc_transcript"], "NA")),
                         seqid=sq, start=st, end=en, strand=sd, ex=n, bp=en - st + 1))
out = pd.DataFrame(recs)
out["_arm"] = (out["arm"] == "mono").astype(int)
out = out.sort_values(["dirn", "gene", "ref", "ml", "_arm"]).drop(columns="_arm")
os.makedirs(os.path.dirname(os.path.abspath(OUT)), exist_ok=True)
out.to_csv(OUT, sep="\t", index=False)
print(f"wrote {OUT}: {len(out)} rows, {out['gene'].nunique()} genes "
      f"({', '.join(sorted(out['gene'].unique()))})")
