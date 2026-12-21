"""prefilter_sensitivity.py - how other lncRNA pre-filters would change the tested and DE sets (approximate: uses
the independent-filtering threshold of the actual run)."""

import csv, os, statistics
OR = os.path.join(os.environ["PROJECT_DIR"], "results")
Y = ["SRR24754567", "SRR24754568", "SRR24754569"]; X = ["SRR24754570", "SRR24754571", "SRR24754572"]
FILTERS = [(1, 2), (3, 2), (4, 2), (5, 2), (10, 2), (4, 3), (5, 3), (10, 3)]
def mat(p):
    with open(p) as fh:
        h = fh.readline().rstrip("\n").split("\t"); h = h[1:] if len(h) == 10 else h
        return h, {l.split("\t")[0]: [float(v) for v in l.rstrip("\n").split("\t")[1:]] for l in fh}
tot = {f: [0, 0, 0] for f in FILTERS}; totDE = 0
for ref in ("brahmanY", "ARSUCD2"):
    for arm in ("multi", "mono"):
        for ml in ("200", "100"):
            base = f"{OR}/07_DE/{ref}/lncRNA/minlen{ml}" if arm == "multi" else f"{OR}/mono_arm/{ref}/07_DE/lncRNA/minlen{ml}"
            h, raw = mat(f"{base}/normalized/raw_counts_lncRNA.tsv"); _, nrm = mat(f"{base}/normalized/normalized_counts_lncRNA.tsv")
            sf = [statistics.median(raw[t][j] / nrm[t][j] for t in nrm if nrm[t][j] > 0 and raw[t][j] > 0) for j in range(9)]
            R = {r["transcript_id"]: r for r in csv.DictReader(open(f"{base}/results/Y_vs_X.tsv"), delimiter="\t")}
            thr = min(float(r["baseMean"]) for r in R.values() if r["padj"] not in ("NA", ""))
            DE = {t for t, r in R.items() if r["padj"] not in ("NA", "") and float(r["padj"]) < 0.05}
            totDE += len(DE)
            line = f"{ref:8} {arm:5} {ml}: all {len(raw):6,} | threshold baseMean {thr:5.2f} | "
            parts = []
            for c, s in FILTERS:
                keep = [t for t, v in raw.items() if sum(round(x) >= c for x in v) >= s]
                tested = sum(1 for t in keep if sum(raw[t][j] / sf[j] for j in range(9)) / 9 >= thr)
                dek = sum(1 for t in DE if t in set(keep)) if len(keep) < 200000 else 0
                tot[(c, s)][0] += len(keep); tot[(c, s)][1] += tested; tot[(c, s)][2] += dek
                parts.append(f"≥{c} in ≥{s}: {len(keep):,} kept, ~{tested:,} tested, DE kept {dek}/{len(DE)}")
            print(line + " || ".join(parts[3:4]))
print()
print("Summed over the 8 combinations (kept by the pre-filter / likely tested by DESeq2 / current DE that would survive):")
for (c, s), (k, t, d) in tot.items():
    print(f"  ≥{c:>2} counts in ≥{s} libraries: kept {k:7,} | ~tested {t:6,} | DE kept {d}/{totDE}" + ("   <- used" if (c, s) == (5, 2) else ""))
