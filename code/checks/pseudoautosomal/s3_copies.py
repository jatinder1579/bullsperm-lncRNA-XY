#!/usr/bin/env python3
"""s3_copies.py - best BLAST copy of each query transcript on the other sex chromosome; 'copy' = >= 95% identity
over >= 80% of the transcript."""

import sys, os, csv
from collections import defaultdict

OUT = sys.argv[1]
X, Y = "NC_037357.1", "NC_082638.1"
qlen, hsps = {}, defaultdict(list)
for f in ("s3_X_vs_Y.blast.tsv", "s3_Y_vs_X.blast.tsv"):
    for l in open(os.path.join(OUT, f)):
        h = l.rstrip("\n").split("\t")
        q = h[0]; qlen[q] = int(h[12])
        hsps[q].append((float(h[2]), int(h[3]), int(h[6]), int(h[7]), min(int(h[8]), int(h[9])), max(int(h[8]), int(h[9])), float(h[11]), h[1]))
queries = [l.split()[0][1:] for l in open(os.path.join(OUT, "s3_queries.fa")) if l.startswith(">")]
qseqlen = {}
name = None
for l in open(os.path.join(OUT, "s3_queries.fa")):
    if l.startswith(">"): name = l.split()[0][1:]; qseqlen[name] = 0
    else: qseqlen[name] += len(l.strip())

def union(iv):
    tot, cur = 0, None
    for a, b in sorted(iv):
        if cur is None or a > cur[1] + 1:
            if cur: tot += cur[1] - cur[0] + 1
            cur = [a, b]
        else: cur[1] = max(cur[1], b)
    return tot + (cur[1] - cur[0] + 1 if cur else 0)

blocks = {r["seqid"]: (int(r["start"]), int(r["end"])) for r in csv.DictReader(open(os.path.join(OUT, "s2_par_blocks.tsv")), delimiter="\t")}
rows = []
for q in queries:
    kind, ch = q.split("__")[0], q.split("__")[1]
    L = qseqlen[q]; hs = hsps.get(q, [])
    if hs:
        top = max(hs, key=lambda h: h[6])
        loc = [h for h in hs if abs(h[4] - top[4]) <= 1_000_000]
        cov = {t: union([(h[2], h[3]) for h in loc if h[0] >= t]) / L for t in (95, 90, 85)}
        s, e = min(h[4] for h in loc), max(h[5] for h in loc)
        other = top[7]
        ob = blocks.get(other)
        in_par = "yes" if ob and e >= ob[0] and s <= ob[1] else "no"
        rows.append([q, kind, ch, L, f"{top[0]:.1f}", f"{100 * cov[95]:.1f}", f"{100 * cov[90]:.1f}", f"{100 * cov[85]:.1f}",
                     f"{other}:{s}-{e}", in_par, "copy" if cov[95] >= 0.80 else ""])
    else:
        rows.append([q, kind, ch, L, "", "0.0", "0.0", "0.0", "", "", ""])
with open(os.path.join(OUT, "s3_copies.tsv"), "w") as fh:
    fh.write("query\tkind\tchrom\tlength\ttop_hsp_pident\tcov95_pct\tcov90_pct\tcov85_pct\tbest_locus_other_chrom\tlocus_in_other_PAR_block\tflag\n")
    for r in rows: fh.write("\t".join(map(str, r)) + "\n")
n = defaultdict(lambda: [0, 0])
for r in rows: n[(r[1][:1], r[2])][0] += 1; n[(r[1][:1], r[2])][1] += r[10] == "copy"
for k, v in sorted(n.items()): print(f"{'tested' if k[0] == 't' else 'reference'} {k[1]}-linked queries: {v[0]}, flagged copy: {v[1]}")

tested = list(csv.DictReader(open(os.path.join(OUT, "s1_tested_sexlinked.tsv")), delimiter="\t"))
copy = {r[0].split("__", 2)[2] + "|" + r[0].split("__")[0][1:] for r in rows if r[1].startswith("t") and r[10] == "copy"}
reg = {}
for t in tested:
    if t["ref"] != "ARSUCD2": continue
    s, e = int(t["start"]), int(t["end"]); b = blocks[t["seqid"]]
    why = []
    if t["transcript_id"] + "|" + t["track"] in copy: why.append("copy")
    if e >= b[0] and s <= b[1]: why.append("in_PAR_block")
    if t["symbol"] == "PLCXD1": why.append("PLCXD1")
    if not why: continue
    key = (t["seqid"], s, e)
    nm = t["symbol"] if t["symbol"] not in ("", "NA") else t["transcript_id"]
    if key in reg: reg[key][1].add(f"{nm}|{t['track']}|{t['transcript_id']}"); reg[key][2].update(why)
    else: reg[key] = [nm, {f"{nm}|{t['track']}|{t['transcript_id']}"}, set(why)]
with open(os.path.join(OUT, "s4_regions.tsv"), "w") as fh:
    fh.write("region_id\tname\tseqid\tstart\tend\tother_sexchr\treasons\ttranscripts\n")
    for i, ((ch, s, e), (nm, txs, why)) in enumerate(sorted(reg.items())):
        fh.write(f"R{i + 1:03d}\t{nm}\t{ch}\t{s}\t{e}\t{Y if ch == X else X}\t{','.join(sorted(why))}\t{';'.join(sorted(txs))}\n")
print(f"BAM regions: {len(reg)}")
