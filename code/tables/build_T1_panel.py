#!/usr/bin/env python3
"""build_T1_panel.py - name-based candidate panel: restricted at >= 5 counts, unsorted/sorted ratio r in
0.30-0.75, depth-thinning robustness >= 0.90, found on both references (by gene or locus name).
Read by figures/fig3_mixture.py; the final panel (Table 5) is matched by sequence instead (sequence_matching/)."""

import sys, os, glob, re
import pandas as pd

ROOT = sys.argv[1] if len(sys.argv) > 1 else "."
RARE = os.path.join(ROOT, "qc_report", "rarefaction_check")
QC   = os.path.join(ROOT, "qc_report")
OUT  = os.path.join(ROOT, "tables")

ACC = {"brahmanY": ("NC_040105.1", "CM011803.1"),
       "ARSUCD2":  ("NC_037357.1", "NC_082638.1")}
WIN_LO, WIN_HI, ROBUST = 0.30, 0.75, 0.90

COORD = os.path.join(ROOT, "manuscript", "supporting",
                     "candidate_lncRNA_coordinates.tsv")

RESULTS_ROOT = os.environ.get("RESULTS_ROOT",
    os.environ["PROJECT_DIR"])
GFFCMP = os.path.join(RESULTS_ROOT, "results", "05b_gffcompare",
                      "{ref}", "minlen{ml}", "gffcmp.annotated.gtf")

def gene_coords(ref, ml, wanted):
    path = GFFCMP.format(ref=ref, ml=ml)
    if not os.path.exists(path):
        return {}
    out = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "transcript":
                continue
            m = re.search(r'(?<!ref_)gene_name "([^"]+)"', f[8])
            if not m or m.group(1) not in wanted:
                continue
            g, st, en = m.group(1), int(f[3]), int(f[4])
            if g in out:
                sq, a, b = out[g]
                out[g] = (sq, min(a, st), max(b, en))
            else:
                out[g] = (f[0], st, en)
    return out

def tx_to_gene():
    if not os.path.exists(COORD):
        print(f"  [warn] {COORD} not found - lncRNA half of T1 cannot be built")
        return {}
    c = pd.read_csv(COORD, sep="\t")
    return dict(zip(c["tx"], c["gene"]))

def combo_key(fname):
    b = os.path.basename(fname)
    ref = b.split("_")[0]
    mol = "lncRNA" if "lncRNA" in b else "mRNA"
    arm = "mono" if "mono" in b else "multi"
    ml  = "200" if "min200" in b else "100"
    return ref, mol, arm, ml

def load_chr(ref, mol, arm, ml):
    p = os.path.join(QC, f".grad_chr_{ref}_{mol}_{arm}_{ml}.tsv")
    if not os.path.exists(p):
        return None
    return (pd.read_csv(p, sep="\t", header=None, names=["id", "chrom"])
              .drop_duplicates("id").set_index("id")["chrom"])

def survivors(mol):
    per_ref_X, per_ref_Y, detail = {}, {}, {}
    pat = os.path.join(RARE, f"*_ct5_*_unsorted_dilution_check.tsv")
    for dil in sorted(glob.glob(pat)):
        if mol not in os.path.basename(dil):
            continue
        ref, m, arm, ml = combo_key(dil)
        rar = dil.replace("unsorted_dilution_check", "rarefaction_summary")
        if not os.path.exists(rar):
            print(f"  [skip] no rarefaction summary for {os.path.basename(dil)}")
            continue
        d = pd.read_csv(dil, sep="\t")
        r = pd.read_csv(rar, sep="\t")
        keep = [c for c in ("id", "robustness_rate_if_X_exclusive",
                            "robustness_rate_if_Y_exclusive") if c in r.columns]
        d = d.merge(r[keep], on="id", how="left")
        ch = load_chr(ref, m, arm, ml)
        d["chrom"] = d["id"].map(ch) if ch is not None else None

        if mol == "lncRNA":
            g = tx_to_gene()
            d["label"] = d["id"].map(g)
            d = d[d["label"].notna()]
        else:
            d["label"] = d["id"]

        inwin = d["unsorted_ratio"].between(WIN_LO, WIN_HI)
        X = d[(d.orig_X_exclusive == True) & inwin &
              (d.get("robustness_rate_if_X_exclusive", 0) >= ROBUST)]
        Y = d[(d.orig_Y_exclusive == True) & inwin &
              (d.get("robustness_rate_if_Y_exclusive", 0) >= ROBUST)]
        per_ref_X.setdefault(ref, set()).update(X.label)
        per_ref_Y.setdefault(ref, set()).update(Y.label)
        for _, row in pd.concat([X.assign(direction="X_sperm"),
                                 Y.assign(direction="Y_sperm")]).iterrows():
            detail.setdefault((row.label, row.direction), []).append(
                dict(combo=f"{ref}_{arm}_min{ml}", ref=ref, chrom=row.chrom,
                     tx=row.id,
                     mean_X=row.mean_norm_X, mean_Y=row.mean_norm_Y,
                     mean_U=row.mean_norm_unsorted, r=row.unsorted_ratio,
                     ml=ml,
                     rob=(row.get("robustness_rate_if_X_exclusive")
                          if row.direction == "X_sperm"
                          else row.get("robustness_rate_if_Y_exclusive"))))
    return per_ref_X, per_ref_Y, detail

def build(mol):
    pX, pY, detail = survivors(mol)
    rows = []
    for direction, per_ref in (("X_sperm", pX), ("Y_sperm", pY)):
        if len(per_ref) < 2:
            continue
        panel = set.intersection(*per_ref.values())
        for gid in sorted(panel):
            hits = detail[(gid, direction)]
            rows.append(dict(
                molecule=mol, direction=direction, id=gid,
                chromosome=next((h["chrom"] for h in hits if h["chrom"]), "NA"),
                n_combinations=len(hits),
                references="+".join(sorted({h["ref"] for h in hits})),
                transcript_ids=";".join(h["tx"] for h in hits),
                mean_norm_X=round(sum(h["mean_X"] for h in hits) / len(hits), 2),
                mean_norm_Y=round(sum(h["mean_Y"] for h in hits) / len(hits), 2),
                mean_norm_unsorted=round(sum(h["mean_U"] for h in hits) / len(hits), 2),
                unsorted_ratio=round(sum(h["r"] for h in hits) / len(hits), 3),
                ratio_min=round(min(h["r"] for h in hits), 3),
                ratio_max=round(max(h["r"] for h in hits), 3),
                robustness_min=round(min(h["rob"] for h in hits), 3),
                robustness_max=round(max(h["rob"] for h in hits), 3),
                combinations=";".join(h["combo"] for h in hits)))
    return pd.DataFrame(rows)

if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    tab = pd.concat([build("mRNA"), build("lncRNA")], ignore_index=True)

    want = set(tab.loc[tab.molecule == "mRNA", "id"])
    coords = {}
    for ref in ("ARSUCD2", "brahmanY"):
        for ml in ("200", "100"):
            for g, v in gene_coords(ref, ml, want).items():
                coords.setdefault(g, {})[ref] = v
    def fmt(g):
        d = coords.get(g, {})
        if "ARSUCD2" in d:
            sq, a, b = d["ARSUCD2"]; return f"{sq}:{a}-{b}"
        if d:
            sq, a, b = next(iter(d.values())); return f"{sq}:{a}-{b}"
        return ""
    tab["coordinates_ARSUCD2"] = [fmt(g) if m == "mRNA" else ""
                                  for g, m in zip(tab.id, tab.molecule)]

    if os.path.exists(COORD):
        cc = pd.read_csv(COORD, sep="\t")
        cc = cc[cc["ref"] == "ARSUCD2"]
        lnc = {g: f"{sub['seqid'].iloc[0]}:{int(sub['start'].min())}-"
                  f"{int(sub['end'].max())}" for g, sub in cc.groupby("gene")}
        tab["coordinates_ARSUCD2"] = [co if co else lnc.get(g, "")
                                      for g, co in zip(tab.id,
                                                       tab["coordinates_ARSUCD2"])]

    tab["chromosome"] = [
        (co.split(":")[0] if isinstance(co, str) and ":" in co else ch)
        for ch, co in zip(tab["chromosome"], tab["coordinates_ARSUCD2"])]

    tab["transcript_ids"] = [t if m == "lncRNA" else ""
                             for t, m in zip(tab.transcript_ids, tab.molecule)]
    if want and not coords:
        print("  [warn] no coordinates found - check results/05b_gffcompare/ path")
    dest = os.path.join(OUT, "T1_panel.tsv")
    tab.to_csv(dest, sep="\t", index=False)

    print(f"\nwrote {dest}  ({len(tab)} rows)\n")
    for mol in ("mRNA", "lncRNA"):
        for d in ("X_sperm", "Y_sperm"):
            sub = tab[(tab.molecule == mol) & (tab.direction == d)]
            print(f"  {mol:6} {d:8} n={len(sub):2d}  {', '.join(sub.id)}")

    EXPECT = {("mRNA", "X_sperm"): {"BGN", "GATA1", "HDAC6", "IGSF1",
                                    "NAP1L3", "PDHA1", "PRRG3", "WAS"},
              ("mRNA", "Y_sperm"): set(),
              ("lncRNA", "X_sperm"): set(),
              ("lncRNA", "Y_sperm"): {"NLRP3", "IGF2BP2"}}
    ok = True
    print()
    for (mol, d), exp in EXPECT.items():
        got = set(tab[(tab.molecule == mol) & (tab.direction == d)].id)
        good = got == exp
        ok &= good
        print(f"  CHECK {mol:6} {d:8} == {'PASS' if good else 'FAIL'}")
        if not good:
            print("    missing:", sorted(exp - got), " extra:", sorted(got - exp))
    if not ok:
        print("\n  If mRNA X returns 7 with HDAC6 missing, recurrence was applied")
        print("  across all four combinations rather than across references.")
        print("  If lncRNA Y returns 0, the tx->gene mapping did not load: MSTRG")
        print("  IDs differ between assemblies and cannot be intersected directly.")
