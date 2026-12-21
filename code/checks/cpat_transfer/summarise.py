"""summarise.py - share of mRNAs called coding and of lncRNAs called non-coding (rule of 05_cpat.sh), also at other
cutoffs and by transcript length."""

import csv, collections, os
D = os.path.join(os.environ["PROJECT_DIR"], "cpat_transfer_check")
CUT = float(open(os.path.join(os.environ["PROJECT_DIR"], "cpat_model_cattle/cattle_cutoff.txt")).read().strip())

def fasta_lengths(path):
    L, k = {}, None
    for line in open(path):
        if line.startswith(">"):
            k = line[1:].split()[0]; L[k] = 0
        else:
            L[k] += len(line.strip())
    return L

def load(s):
    L = fasta_lengths(f"{D}/inputs/{s}.fa")
    noorf = {l.strip().lstrip(">").split()[0] for l in open(f"{D}/out/{s}.no_ORF.txt") if l.strip()} if open(f"{D}/out/{s}.no_ORF.txt").read().strip() else set()
    prob = {}
    for r in csv.DictReader(open(f"{D}/out/{s}.ORF_prob.best.tsv"), delimiter="\t"):
        prob[r["seq_ID"]] = float(r["Coding_prob"])
    missing = set(L) - noorf - set(prob)
    return L, noorf, prob, missing

out = []
def line(t=""):
    print(t); out.append(t)
line(f"CPAT transfer check, cut-off {CUT} (same model, same invocation as the pipeline)")
res = {}
for ref in ("ARSUCD2", "brahmanY"):
    for cls in ("mRNA", "lncRNA"):
        s = f"{ref}_{cls}" + ("_training" if ref == "brahmanY" else "")
        L, noorf, prob, missing = load(s)
        n = len(L)
        coding = {k for k, p in prob.items() if p >= CUT and k not in noorf}
        nc = n - len(coding)
        res[(ref, cls)] = (L, noorf, prob)
        if cls == "mRNA":
            line(f"  {s:26} {n:5} sequences: called coding {len(coding):5} ({len(coding) / n * 100:.1f}%)   "
                 f"[no ORF {len(noorf)}, unscored {len(missing)}]")
        else:
            line(f"  {s:26} {n:5} sequences: called non-coding {nc:5} ({nc / n * 100:.1f}%)   "
                 f"[no ORF {len(noorf)}, below cut-off {sum(1 for k, p in prob.items() if p < CUT and k not in noorf)}, unscored {len(missing)}]")
line()
line("Same, at other cut-offs (share of mRNAs called coding / share of lncRNAs called non-coding):")
for c in (0.364, 0.40, CUT, 0.50, 0.60):
    parts = []
    for ref in ("ARSUCD2", "brahmanY"):
        Lm, nm, pm = res[(ref, "mRNA")]; Ll, nl, pl = res[(ref, "lncRNA")]
        sens = sum(1 for k, p in pm.items() if p >= c and k not in nm) / len(Lm) * 100
        spec = (len(Ll) - sum(1 for k, p in pl.items() if p >= c and k not in nl)) / len(Ll) * 100
        parts.append(f"{ref} {sens:.1f}% / {spec:.1f}%")
    line(f"  cut-off {c:.3f}: " + " | ".join(parts))
line()
line("lncRNAs called non-coding, by transcript length (ARS-UCD2.0 lncRNAs are longer on average):")
bins = [(0, 1000), (1000, 2000), (2000, 5000), (5000, 10**9)]
for ref in ("ARSUCD2", "brahmanY"):
    Ll, nl, pl = res[(ref, "lncRNA")]
    parts = []
    for a, b in bins:
        ids = [k for k, v in Ll.items() if a <= v < b]
        if ids:
            ncn = sum(1 for k in ids if not (k in pl and pl[k] >= CUT and k not in nl))
            parts.append(f"{a // 1000}-{'' if b > 10**8 else b // 1000}kb: {ncn}/{len(ids)} = {ncn / len(ids) * 100:.1f}%")
    med = sorted(Ll.values())[len(Ll) // 2]
    line(f"  {ref:8} (median length {med:,} nt): " + "; ".join(parts))
open(f"{D}/out/SUMMARY.txt", "w").write("\n".join(out) + "\n")
