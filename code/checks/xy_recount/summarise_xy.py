#!/usr/bin/env python3
"""summarise_xy.py - Y share = Y/(X+Y) per library for each counting rule, with ranks within each reference.
Usage: python3 summarise_xy.py OUT_DIR"""

import sys, os, csv
from collections import defaultdict

OUT = sys.argv[1]
COND = {"SRR24754567": "Y_sperm", "SRR24754568": "Y_sperm", "SRR24754569": "Y_sperm",
        "SRR24754570": "X_sperm", "SRR24754571": "X_sperm", "SRR24754572": "X_sperm",
        "SRR24754573": "unsorted", "SRR24754574": "unsorted", "SRR24754575": "unsorted"}
OUTLIER, SIBS = "SRR24754570", ("SRR24754571", "SRR24754572")
REFS = ("brahmanY", "ARSUCD2")
METRICS = ("idxstats_mapped", "all_records", "primary_records", "pairs_primary", "pairs_unique", "pairs_multi")
ORIGINAL_570_Y = {"brahmanY": 702542, "ARSUCD2": 121490}

cnt = defaultdict(dict)
with open(os.path.join(OUT, "counts.tsv")) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        cnt[(r["ref"], r["sample"])][r["role"]] = {m: int(r[m]) for m in METRICS}

lines = []
say = lines.append

bad = [(k, role) for k, d in cnt.items() for role, v in d.items() if v["idxstats_mapped"] != v["all_records"]]
say("POSITIVE CONTROL")
say(f"  idxstats col3 == all mapped records on X and Y: {'PASS' if not bad else 'FAIL ' + str(bad)} ({len(cnt) * 2} checks)")
for ref in REFS:
    got = cnt[(ref, OUTLIER)]["Y"]["idxstats_mapped"]
    say(f"  {OUTLIER} {ref} Y records = {got:,} (original {ORIGINAL_570_Y[ref]:,}): "
        f"{'PASS' if got == ORIGINAL_570_Y[ref] else 'FAIL'}")

share = {}
for (ref, s), d in cnt.items():
    for m in METRICS:
        x, y = d["X"][m], d["Y"][m]
        share[(ref, s, m)] = 100 * y / (x + y) if x + y else float("nan")

rows = []
for ref in REFS:
    for m in METRICS:
        order = sorted(COND, key=lambda s: -share[(ref, s, m)])
        for s in COND:
            d = cnt[(ref, s)]
            rows.append([ref, m, s, COND[s], d["X"][m], d["Y"][m], f"{share[(ref, s, m)]:.2f}", order.index(s) + 1])
with open(os.path.join(OUT, "yshare.tsv"), "w") as fh:
    fh.write("ref\tmetric\tsample\tcondition\tX\tY\tY_share_pct\trank_of_9\n")
    for r in rows: fh.write("\t".join(map(str, r)) + "\n")

say("")
say("Y SHARE (%) - SRR24754570 vs its X_sperm siblings (571, 572) and the Y_sperm minimum")
say(f"  {'ref':9}{'metric':17}{'570':>7}{'rank/9':>8}{'siblings':>15}{'Y_sperm min':>12}  within siblings?  below all Y_sperm?")
for ref in REFS:
    for m in METRICS[1:]:
        v = share[(ref, OUTLIER, m)]
        sib = [share[(ref, s, m)] for s in SIBS]
        ymin = min(share[(ref, s, m)] for s in COND if COND[s] == "Y_sperm")
        rank = next(r[7] for r in rows if r[0] == ref and r[1] == m and r[2] == OUTLIER)
        say(f"  {ref:9}{m:17}{v:7.2f}{rank:8d}{min(sib):8.2f}-{max(sib):<6.2f}{ymin:12.2f}  "
            f"{'yes' if min(sib) <= v <= max(sib) else 'no':17}{'yes' if v < ymin else 'NO'}")

say("")
say("MULTI-MAPPING SHARE OF EACH CHROMOSOME (pairs_multi / pairs_primary, %)")
for ref in REFS:
    for s in (OUTLIER,) + SIBS:
        d = cnt[(ref, s)]
        say(f"  {ref:9}{s}  X {100 * d['X']['pairs_multi'] / max(d['X']['pairs_primary'], 1):6.2f}"
            f"   Y {100 * d['Y']['pairs_multi'] / max(d['Y']['pairs_primary'], 1):6.2f}"
            f"   records per primary pair on Y {d['Y']['all_records'] / max(d['Y']['pairs_primary'], 1):5.2f}")

win = defaultdict(dict)
with open(os.path.join(OUT, "y_windows_100kb.tsv")) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        win[(r["ref"], r["sample"])][int(r["win_start"])] = (int(r["all_records"]), int(r["pairs_unique"]))
say("")
say("Y WINDOWS (100 kb): top 5 by SRR24754570's share of its Y records, vs the siblings' mean share")
for ref in REFS:
    tot = {s: sum(a for a, _ in win[(ref, s)].values()) or 1 for s in COND}
    frac = lambda s, w: 100 * win[(ref, s)].get(w, (0, 0))[0] / tot[s]
    top = sorted(win[(ref, OUTLIER)], key=lambda w: -frac(OUTLIER, w))[:5]
    for w in top:
        u = win[(ref, OUTLIER)][w][1]
        say(f"  {ref:9}{w / 1e6:7.1f} Mb  570 {frac(OUTLIER, w):5.1f}%  siblings {sum(frac(s, w) for s in SIBS) / 2:5.1f}%"
            f"  (570 unique pairs in window: {u:,})")
    busiest = max({w for s in COND for w in win[(ref, s)]}, key=lambda w: sum(win[(ref, s)].get(w, (0, 0))[0] for s in COND))
    def excl(s):
        x, y = cnt[(ref, s)]["X"]["all_records"], cnt[(ref, s)]["Y"]["all_records"] - win[(ref, s)].get(busiest, (0, 0))[0]
        return 100 * y / (x + y)
    say(f"  {ref:9}all-records Y share without busiest window ({busiest / 1e6:.1f} Mb): 570 {excl(OUTLIER):.2f}, "
        f"siblings {min(excl(s) for s in SIBS):.2f}-{max(excl(s) for s in SIBS):.2f}, "
        f"Y_sperm min {min(excl(s) for s in COND if COND[s] == 'Y_sperm'):.2f}")

open(os.path.join(OUT, "summary.txt"), "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
