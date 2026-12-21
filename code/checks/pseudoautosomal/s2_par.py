#!/usr/bin/env python3
"""s2_par.py - pseudoautosomal region on the ARS-UCD2.0 X and Y from the genes annotated on both."""

import sys, os, re, csv, subprocess
from collections import defaultdict

OUT, WORK, BLASTN, THREADS = sys.argv[1:5]
X, Y = "NC_037357.1", "NC_082638.1"
GAP, FLANK = 2_000_000, 1_000_000
say_lines = []
def say(s=""): say_lines.append(s); print(s)

genes = [r for r in csv.DictReader(open(os.path.join(OUT, "s1_gene_locations_XY.tsv")), delimiter="\t") if r["ref"] == "ARSUCD2"]
for r in genes: r["start"], r["end"] = int(r["start"]), int(r["end"]); r["dual_XY"] = r["dual_XY"] == "TRUE"

def read_fa(p):
    with open(p) as fh: fh.readline(); return "".join(l.strip() for l in fh)
seq = {X: read_fa(os.path.join(WORK, "X.fa")), Y: read_fa(os.path.join(WORK, "Y.fa"))}

blocks, crow = {}, []
say("DUAL (X+Y) GENE CLUSTERS (gap < 2 Mb; tRNA/miRNA genes left out: "
    + ", ".join(sorted({r['gene'] for r in genes if r['dual_XY'] and re.match(r'(TRN|MIR)', r['gene'])})) + ")")
for ch in (X, Y):
    d = sorted((r for r in genes if r["seqid"] == ch and r["dual_XY"] and not re.match(r"(TRN|MIR)", r["gene"])),
               key=lambda r: r["start"])
    cl = []
    for r in d:
        if cl and r["start"] - max(g["end"] for g in cl[-1]) < GAP: cl[-1].append(r)
        else: cl.append([r])
    for i, c in enumerate(cl):
        s, e = min(g["start"] for g in c), max(g["end"] for g in c)
        crow.append([ch, i + 1, len(c), s, e, ",".join(g["gene"] for g in c)])
        say(f"  {ch} cluster {i + 1}: {len(c)} genes, {s:,}-{e:,}")
    big = max(cl, key=len)
    s, e = min(g["start"] for g in big), max(g["end"] for g in big)
    if s <= GAP: s = 1
    if len(seq[ch]) - e <= GAP: e = len(seq[ch])
    blocks[ch] = (s, e, len(big))
with open(os.path.join(OUT, "s2_dual_clusters.tsv"), "w") as fh:
    fh.write("seqid\tcluster\tn_genes\tstart\tend\tgenes\n")
    for r in crow: fh.write("\t".join(map(str, r)) + "\n")
say(f"  PAR block (extended to the chromosome end if within 2 Mb) X = {blocks[X][0]:,}-{blocks[X][1]:,} of {len(seq[X]):,} ({blocks[X][2]} dual genes); "
    f"Y = {blocks[Y][0]:,}-{blocks[Y][1]:,} of {len(seq[Y]):,} ({blocks[Y][2]} dual genes)")

near = []
for r in genes:
    s, e, n = blocks[r["seqid"]]
    if r["dual_XY"]: continue
    if r["end"] >= s and r["start"] <= e: where = "inside_block"
    elif r["end"] >= s - FLANK and r["start"] <= e + FLANK: where = "within_1Mb"
    else: continue
    near.append([r["seqid"], r["gene"], r["start"], r["end"], r["biotypes"], where])
with open(os.path.join(OUT, "s2_single_chrom_genes_near_PAR.tsv"), "w") as fh:
    fh.write("seqid\tgene\tstart\tend\tbiotypes\tposition\n")
    for r in near: fh.write("\t".join(map(str, r)) + "\n")
say("")
say("SINGLE-CHROMOSOME GENES INSIDE / WITHIN 1 Mb OF THE BLOCK")
for ch in (X, Y):
    for w in ("inside_block", "within_1Mb"):
        g = [r[1] for r in near if r[0] == ch and r[5] == w]
        say(f"  {ch} {w}: {len(g)}  {', '.join(g[:40])}{' ...' if len(g) > 40 else ''}")
pl = [r for r in genes if r["gene"] == "PLCXD1"]
for r in pl:
    s, e, n = blocks[r["seqid"]]
    pos = "inside" if r["end"] >= s and r["start"] <= e else f"outside ({min(abs(r['start'] - e), abs(s - r['end'])):,} bp from block)"
    say(f"  PLCXD1 on {r['seqid']} {r['start']:,}-{r['end']:,}: {pos} the PAR block")

say("")
say("N-RUNS (>= 10 bp)")
nrows = []
for ch in (X, Y):
    runs = [(m.start() + 1, m.end()) for m in re.finditer(r"[Nn]{10,}", seq[ch])]
    tot = sum(e - s + 1 for s, e in runs)
    s, e, n = blocks[ch]
    inb = sum(max(0, min(e, re_) - max(s, rs) + 1) for rs, re_ in runs)
    say(f"  {ch}: {len(runs)} runs (longest {max([e_ - s_ + 1 for s_, e_ in runs] or [0]):,}), {tot:,} N ({100 * tot / len(seq[ch]):.2f}%); block {s:,}-{e:,} has {inb:,} N "
        f"({100 * inb / (e - s + 1):.2f}%); first 3 Mb has {seq[ch][:3_000_000].upper().count('N'):,} N; "
        f"last 3 Mb has {seq[ch][-3_000_000:].upper().count('N'):,} N")
    nrows += [[ch, rs, re_, re_ - rs + 1] for rs, re_ in runs]
with open(os.path.join(OUT, "s2_Nruns_10bp.tsv"), "w") as fh:
    fh.write("seqid\tstart\tend\tlength\n")
    for r in nrows: fh.write("\t".join(map(str, r)) + "\n")

say("")
say("PAR BLOCK vs THE OTHER SEX CHROMOSOME (megablast; hits >= 500 bp, >= 95% identity)")
fmt = "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen"
for ch, other, db in ((Y, X, "db_X"), (X, Y, "db_Y")):
    s, e, n = blocks[ch]
    q = os.path.join(WORK, f"block_{ch}.fa")
    with open(q, "w") as fh:
        for o in range(s - 1, e, 10_000):
            fh.write(f">{ch}_{o}\n{seq[ch][o:min(o + 10_000, e)]}\n")
    raw = os.path.join(OUT, f"s2_block_{ch}_vs_{other}.blast.tsv")
    subprocess.run([BLASTN, "-task", "megablast", "-query", q, "-db", os.path.join(WORK, db), "-evalue", "1e-50",
                    "-perc_identity", "90", "-max_hsps", "20", "-lcase_masking", "-num_threads", THREADS, "-mt_mode", "1", "-outfmt", fmt, "-out", raw], check=True)
    hits = [l.rstrip("\n").split("\t") for l in open(raw)]
    good = [h for h in hits if float(h[2]) >= 95 and int(h[3]) >= 500]
    off = lambda h: int(h[0].rsplit("_", 1)[1])
    iv = sorted((off(h) + int(h[6]), off(h) + int(h[7])) for h in good)
    cov, cur = 0, None
    for a, b_ in iv:
        if cur is None or a > cur[1] + 1:
            if cur: cov += cur[1] - cur[0] + 1
            cur = [a, b_]
        else: cur[1] = max(cur[1], b_)
    if cur: cov += cur[1] - cur[0] + 1
    bins = defaultdict(int)
    for h in good: bins[min(int(h[8]), int(h[9])) // 1_000_000] += int(h[3])
    top = sorted(bins.items(), key=lambda kv: -kv[1])[:5]
    nb = seq[ch][s - 1:e].upper().count("N")
    say(f"  {ch} block {s:,}-{e:,} ({e - s + 1:,} bp, {nb:,} N): {len(good)} hits cover {cov:,} bp "
        f"({100 * cov / (e - s + 1 - nb):.1f}% of non-N) on {other}; aligned bp by 1 Mb bin on {other}: "
        + ", ".join(f"{k}-{k + 1} Mb {v:,}" for k, v in top))

open(os.path.join(OUT, "s2_summary.txt"), "w").write("\n".join(say_lines) + "\n")
with open(os.path.join(OUT, "s2_par_blocks.tsv"), "w") as fh:
    fh.write("seqid\tstart\tend\tn_dual_genes\n")
    for ch in (X, Y): fh.write(f"{ch}\t{blocks[ch][0]}\t{blocks[ch][1]}\t{blocks[ch][2]}\n")
