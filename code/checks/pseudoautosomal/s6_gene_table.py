#!/usr/bin/env python3
"""s6_gene_table.py - one row per flagged gene with the evidence from steps 1-5. Usage: python3 s6_gene_table.py OUT_DIR"""

import sys, os, csv
from collections import defaultdict

OUT = sys.argv[1]
rd = lambda f: list(csv.DictReader(open(os.path.join(OUT, f)), delimiter="\t"))
fl, sc, cp, bam, reg = rd("s5_flagged_tested_transcripts.tsv"), rd("s1_scope_symbols.tsv"), rd("s3_copies.tsv"), rd("s4_bam_evidence.tsv"), rd("s4_regions.tsv")
scope = {r["symbol"]: r for r in sc}
YB_END = 1_024_474

genes = defaultdict(lambda: {"tx": set(), "use": set(), "why": set(), "sig": set()})
for r in fl:
    g = r["symbol"] if r["symbol"] not in ("", "NA") else r["transcript_id"]
    d = genes[g]; d["tx"].add((r["ref"], r["track"], r["transcript_id"]))
    d["use"].add(f"S15/S16 {r['ref']}" if r["cls"] == "X" else "S15/S17 ARSUCD2")
    if r["sig"] == "TRUE": d["sig"].add(f"{r['ref']} {r['track']} {float(r['log2FoldChange']):+.2f}")
    if r["ref"] == "ARSUCD2":
        if r["f_dual"] == "TRUE": d["why"].add("PAR, annotated on X and Y")
        elif r["f_par"] == "TRUE" and r["seqid"] == "NC_082638.1" and int(r["end"]) < YB_END: d["why"].add("PAR (distal), annotated on Y only; absent from the ARSUCD2 X")
        elif r["f_par"] == "TRUE": d["why"].add(f"PAR, annotated on {'X' if r['cls'] == 'X' else 'Y'} only")
        elif r["f_copy"] == "TRUE": d["why"].add(">=95%/80% copy on the other sex chromosome (outside PAR)")
    else:
        if r["f_par"] == "TRUE": d["why"].add("PAR on the Brahman X (1-6.84 Mb)")
        elif r["f_dual"] == "TRUE" or r["f_rsym"] == "TRUE": d["why"].add("PAR symbol in ARSUCD2")
r7 = {}
RR = os.path.join(os.environ["PROJECT_DIR"], "qc_report")
for ref in ("brahmanY", "ARSUCD2"):
    for ml in ("200", "100"):
        for s in open(os.path.join(RR, f".aut_q_SEXLINKED_{ref}_{ml}.txt")).read().split():
            r7.setdefault(s, set()).add(f"{ref} {ml}")
cov = defaultdict(lambda: (0.0, ""))
txsym = {(r["track"], r["transcript_id"]): (r["symbol"] if r["symbol"] not in ("", "NA") else r["transcript_id"]) for r in fl if r["ref"] == "ARSUCD2"}
for r in cp:
    if not r["query"].startswith("t"): continue
    tr, _, tid = r["query"].split("__", 2)
    g = txsym.get((tr[1:], tid))
    if g and float(r["cov95_pct"]) >= cov[g][0]: cov[g] = (float(r["cov95_pct"]), r["top_hsp_pident"])
rname = {r["region_id"]: r["name"] for r in reg}
bp = defaultdict(lambda: [0, 0, 0, 0, 0])
for r in bam:
    b = bp[rname[r["region_id"]]]
    b[0] += int(r["pairs"]); b[1] += int(r["multi"]); b[2] += int(r["multi_on_other_sexchr"])
    b[3] += int(r["pairs"]) * (r["condition"] == "X_sperm"); b[4] += int(r["pairs"]) * (r["condition"] == "Y_sperm")

rows = []
for g, d in genes.items():
    s = scope.get(g, {})
    c = cov.get(g); b = bp.get(g)
    rows.append([g, s.get("ARSUCD2_class", "-"), s.get("brahmanY_class", "-"), "; ".join(sorted(d["why"])),
                 f"{c[0]:.0f}% at >=95% (top HSP {c[1]}%)" if c else "-",
                 f"{100 * b[1] / b[0]:.0f}% multi; {100 * b[2] / b[1]:.0f}% of these also on other sex chr; X/Y_sperm pairs {b[3]}/{b[4]}" if b and b[0] and b[1] else "-",
                 ", ".join(sorted(d["use"])) + ("; R7 query " + ", ".join(sorted(r7[g])) if g in r7 else ""),
                 "; ".join(sorted(d["sig"])) or "-", len(d["tx"])])
rows.sort(key=lambda r: (r[3], r[0]))
with open(os.path.join(OUT, "s6_flagged_genes.tsv"), "w") as fh:
    fh.write("gene\tARSUCD2_chrom\tbrahmanY_chrom\treason\tbest_copy_on_other_sexchr\tBAM_ARSUCD2_pooled\tused_in\tsignificant_Y_vs_X\tn_tested_tx\n")
    for r in rows: fh.write("\t".join(map(str, r)) + "\n")
print(f"flagged genes: {len(rows)}")
