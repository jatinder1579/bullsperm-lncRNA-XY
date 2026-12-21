#!/usr/bin/env python3
"""build_T3_enrichment.py - Table 6: ALL, AUTOSOMAL and SEXLINKED enrichment term counts per reference and
length threshold, from the autosomal_enrichment.sh summary."""

import sys, os
import pandas as pd

ROOT = sys.argv[1] if len(sys.argv) > 1 else "."
SUMM = os.path.join(ROOT, "qc_report", "autosomal_enrichment_summary.tsv")
OUT  = os.path.join(ROOT, "tables")

d = pd.read_csv(SUMM, sep="\t")
print(f"read {SUMM}  ({len(d)} rows)")
print("columns:", list(d.columns))

for c in ("set", "ref", "minlen", "n_genes", "n_terms"):
    assert c in d.columns, f"expected column '{c}' in {SUMM}; got {list(d.columns)}"

rows = []
for (ref, ml), sub in d.groupby(["ref", "minlen"], sort=False):
    g = {r["set"]: r for _, r in sub.iterrows()}
    rows.append(dict(
        reference=ref, track=ml,
        de_genes=int(g["ALL"]["n_genes"]),
        autosomal_genes=int(g["AUTOSOMAL"]["n_genes"]),
        sexlinked_genes=int(g["SEXLINKED"]["n_genes"]),
        terms_ALL=int(g["ALL"]["n_terms"]),
        terms_AUTOSOMAL=int(g["AUTOSOMAL"]["n_terms"]),
        terms_SEXLINKED=int(g["SEXLINKED"]["n_terms"]),
        top_autosomal_term=g["AUTOSOMAL"]["top_term"]))

tab = pd.DataFrame(rows)
os.makedirs(OUT, exist_ok=True)
dest = os.path.join(OUT, "T3_enrichment.tsv")
tab.to_csv(dest, sep="\t", index=False)
print(f"\nwrote {dest}\n")
print(tab.to_string(index=False))

EXPECT = {("brahmanY", 200): (1105, 12, 32, 0), ("brahmanY", 100): (1572, 75, 97, 0),
          ("ARSUCD2", 200): (1125, 36, 70, 0),  ("ARSUCD2", 100): (1086, 27, 55, 0)}
OLD    = {("brahmanY", 200): 1129, ("brahmanY", 100): 1605,
          ("ARSUCD2", 200): 1162,  ("ARSUCD2", 100): 1124}
print()
for _, r in tab.iterrows():
    key = (r.reference, int(r.track))
    e = EXPECT.get(key)
    got = (int(r.autosomal_genes), int(r.terms_ALL),
           int(r.terms_AUTOSOMAL), int(r.terms_SEXLINKED))
    if e and got == e:
        print(f"  CHECK {r.reference:9} min{r.track}  PASS")
    elif e and int(r.autosomal_genes) == OLD.get(key):
        print(f"  CHECK {r.reference:9} min{r.track}  FAIL - pre-re-run values; "
              f"enrichment was not re-run after the classifier change")
    else:
        print(f"  CHECK {r.reference:9} min{r.track}  FAIL - got {got} expected {e}")
