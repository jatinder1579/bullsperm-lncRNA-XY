"""paths.py - input files read by the figure scripts."""

import os

PROJECT = os.environ["PROJECT_DIR"]
OR = os.path.join(os.environ["PROJECT_DIR"], "results")
RR = f"{PROJECT}"
FIGDIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT, SRC, LOGS = (os.path.join(FIGDIR, d) for d in ("output", "source_data", "logs"))

SAMPLE_SHEET = f"{PROJECT}/scripts/sample_sheet.tsv"
REFS, MLS = ("brahmanY", "ARSUCD2"), ("200", "100")
XACC = {"brahmanY": "NC_040105.1", "ARSUCD2": "NC_037357.1"}
YACC = {"brahmanY": "CM011803.1", "ARSUCD2": "NC_082638.1"}
AUTOSOMES = {"brahmanY": {f"NC_{n:06d}.1" for n in range(40076, 40105)},
             "ARSUCD2": {f"NC_{n:06d}.1" for n in range(37328, 37357)}}
assert all(len(v) == 29 for v in AUTOSOMES.values())

def normalized_counts(ref, mol, arm, ml):
    if mol == "mRNA":
        return f"{RR}/results/07_DE/{ref}/mRNA/minlen{ml}/normalized/normalized_counts_mRNA.tsv"
    if arm == "multi":
        return f"{OR}/07_DE/{ref}/lncRNA/minlen{ml}/normalized/normalized_counts_lncRNA.tsv"
    return f"{OR}/mono_arm/{ref}/07_DE/lncRNA/minlen{ml}/normalized/normalized_counts_lncRNA.tsv"

def vst_counts(ref, mol, arm, ml):
    if mol == "mRNA":
        return f"{RR}/results/07_DE/{ref}/mRNA/minlen{ml}/normalized/vst_counts_mRNA.tsv"
    if arm == "multi":
        return f"{OR}/07_DE/{ref}/lncRNA/minlen{ml}/normalized/vst_counts_lncRNA.tsv"
    return f"{OR}/mono_arm/{ref}/07_DE/lncRNA/minlen{ml}/normalized/vst_counts_lncRNA.tsv"

def chromosome_map(ref, mol, arm, ml):
    return f"{RR}/qc_report/.grad_chr_{ref}_{mol}_{arm}_{ml}.tsv"

S19 = f"{RR}/qc_report/derived/S19_gradient.tsv"
RAREFACTION = f"{RR}/qc_report/rarefaction_check"

def dilution(ref, mol, arm, ml):
    pre = f"{ref}_{arm}_min{ml}" if mol == "lncRNA" else f"{ref}_min{ml}"
    return f"{RAREFACTION}/{pre}_{mol}_ct5_nit1000_seed42_unsorted_dilution_check.tsv"

def rarefaction(ref, mol, arm, ml):
    return dilution(ref, mol, arm, ml).replace("unsorted_dilution_check", "rarefaction_summary")

T2_MIXTURE = f"{RR}/tables/T2_mixture.tsv"
T1_PANEL = f"{RR}/tables/T1_panel.tsv"
CIS_PAIRS = f"{RR}/qc_report/cis_pair_concordance.tsv"
SEQ_T5 = f"{PROJECT}/code/sequence_matching/results/Table5_sequence_matched.tsv"

def read_conditions():
    cond = {}
    for line in open(SAMPLE_SHEET):
        if line.startswith("#") or not line.strip():
            continue
        acc, c = line.split("\t")[:2]
        cond[acc] = c
    return cond

def read_matrix(path):
    import pandas as pd
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
    d = pd.read_csv(path, sep="\t", skiprows=1, header=None, index_col=0)
    if len(head) == d.shape[1] + 1:
        head = head[1:]
    if len(head) != d.shape[1]:
        raise SystemExit(f"header/column mismatch in {path}")
    d.columns = head
    return d
