"""lost_de.py - DE lncRNAs that a stricter pre-filter (>= 4 or >= 5 counts in >= 3 libraries) would remove."""

import csv, os
OR = os.path.join(os.environ["PROJECT_DIR"], "results")
SM = os.path.join(os.environ["PROJECT_DIR"], "code/sequence_matching/results/Table5_sequence_matched.tsv")
C = {"SRR24754567": "Y", "SRR24754568": "Y", "SRR24754569": "Y", "SRR24754570": "X", "SRR24754571": "X", "SRR24754572": "X",
     "SRR24754573": "U", "SRR24754574": "U", "SRR24754575": "U"}
t5 = set()
for r in csv.DictReader(open(SM), delimiter="\t"):
    for k in ("members_brahmanY", "members_ARSUCD2"):
        for part in r[k].split(";"):
            if "|" in part: t5.add(part.split("|")[1])
for c, s in ((4, 3), (5, 3)):
    lost = []
    for ref in ("brahmanY", "ARSUCD2"):
        for arm in ("multi", "mono"):
            for ml in ("200", "100"):
                base = f"{OR}/07_DE/{ref}/lncRNA/minlen{ml}" if arm == "multi" else f"{OR}/mono_arm/{ref}/07_DE/lncRNA/minlen{ml}"
                with open(f"{base}/normalized/raw_counts_lncRNA.tsv") as fh:
                    h = fh.readline().rstrip("\n").split("\t"); h = h[1:] if len(h) == 10 else h
                    raw = {l.split("\t")[0]: [round(float(v)) for v in l.rstrip("\n").split("\t")[1:]] for l in fh}
                for r in csv.DictReader(open(f"{base}/results/Y_vs_X.tsv"), delimiter="\t"):
                    if r["padj"] in ("NA", "") or float(r["padj"]) >= 0.05: continue
                    v = raw[r["transcript_id"]]
                    if sum(x >= c for x in v) < s:
                        hits = "".join(C[h[j]] for j in range(9) if v[j] >= c)
                        lost.append((ref, arm, ml, r["transcript_id"], hits, "higher in Y" if float(r["log2FoldChange"]) > 0 else "higher in X",
                                      r["transcript_id"] in t5))
    print(f"\n>= {c} counts in >= {s} libraries would remove {len(lost)} current DE lncRNAs:")
    for x in lost:
        print(f"  {x[0]:8} {x[1]:5} {x[2]}  {x[3]:18} libraries passing: {x[4] or '-':6} {x[5]:12} {'TABLE 5 MEMBER' if x[6] else ''}")
