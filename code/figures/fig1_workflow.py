#!/usr/bin/env python3
"""fig1_workflow.py - Figure 1, analysis workflow (no data are read)."""

import sys
sys.dont_write_bytecode = True
import paths as P
import figstyle as S
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

W = S.COL2_MM
PT = 0.3528
TS, BS = 6.8, 6.0
LH = BS * PT * 1.32
FILL, EDGE, ACC_FILL, ACC_EDGE = "#F5F5F5", "#B5B5B5", "#E8F1F8", "#7FA9CC"
draw = []

def box(x, y, w, title, lines=(), tags=(), accent=False, h=None, z=1, center=False):
    need = 1.7 + TS * PT * 1.2 + 0.7 + len(lines) * LH + 1.3
    h = max(h or 0, need)
    draw.append(("box", x, y, w, h, title, list(lines), list(tags), accent, z, center))
    return h

def arrow(x, y0, y1):
    draw.append(("arrow", x, y0, y1))

X0, X1 = 5, 173
CW, MID = X1 - X0, (X0 + X1) / 2
GAP = 3.6
y = 2.5
y += box(X0, y, CW, "Public dataset", [
    "BioProject PRJNA976949 (Umar et al., 2025): 9 paired end libraries, 150 bp, Illumina HiSeq X",
    "FACS sorted X-sperm (3 replicates), FACS sorted Y-sperm (3 replicates) and unsorted sperm (3 replicates)"], center=True)
arrow(MID, y, y + GAP); y += GAP
y += box(X0, y, CW, "Read quality control and trimming", [
    "FastQC / MultiQC; Trim Galore 2.2.0 (Phred score 20, adapter and polyG trimming, reads ≥36 bp were kept)",
    "Strandedness tested with RSeQC infer_experiment.py and a featureCounts strand test"], tags=["3.1"], center=True)
arrow(MID, y, y + GAP); y += GAP
top = y
inner_y = y + 1.7 + TS * PT * 1.2 + 1.6
hb = box(X0 + 4, inner_y, 79, "brahmanY", [
    r"UOA_Brahman_1 (GCF_003369695.1), $\it{Bos\ indicus}$",
    "+ Y scaffold CM011803.1 grafted from UOA_Angus_1",
    "(the grafted Y is unannotated)"], accent=True, z=2)
box(X0 + 86, inner_y, 78, "ARSUCD2", [r"ARS-UCD2.0 (GCF_002263795.3), $\it{Bos\ taurus}$",
                                       "annotated Y chromosome"], accent=True, h=hb, z=2)
y = inner_y + hb + 3
box(X0, top, CW, "Alignment: HISAT2 2.2.2 (concordant pairs only, known splice sites), run separately on each reference",
    tags=["3.1"], h=y - top)
arrow(MID, y, y + GAP); y += GAP
y += box(X0, y, CW, "Transcript assembly: StringTie 2.2.1", [
    "per-sample assembly → merge across samples → re-quantification (-e) against the merged set",
    "run separately at 2 minimum transcript lengths: 200 nt and 100 nt"], tags=["3.2"], center=True)
arrow(MID, y, y + GAP); y += GAP
top = y
cy = y + 1.7 + TS * PT * 1.2 + 1.6
C1, C2, C3 = X0 + 4, X0 + 46, X0 + 88
h1 = box(C3, cy, 76, "Novel lncRNA candidates", ["class u (intergenic), x (antisense) or i (intronic)",
                                                 "FEELnc filter (FEELnc 0.2.1): length, overlap with mRNA"], accent=True, z=2)
box(C1, cy, 39, "mRNA", ["class =, c or m", "matched to a reference mRNA"], accent=True, h=h1, z=2)
box(C2, cy, 39, "Known lncRNA", ["class =, c or m", "matched to a reference lnc_RNA"], accent=True, h=h1, z=2)
a = cy + h1
arrow(C3 + 18.5, a, a + 3); arrow(C3 + 57.5, a, a + 3)
h2 = box(C3, a + 3, 37, "Multi-exonic arm", ["primary set"], z=2)
box(C3 + 39, a + 3, 37, "Mono-exonic arm", ["exploratory set"], h=h2, z=2)
b = a + 3 + h2
arrow(C3 + 18.5, b, b + 3); arrow(C3 + 57.5, b, b + 3)
h3 = box(C3, b + 3, 76, "Coding potential, then position", [
    "CPAT, CPC2, CNCI and Pfam (HMMER): transcript kept only if all 4",
    "tools gave non-coding calls",
    "FEELnc classifier: best protein coding cis-partner gene"], z=2)
y = b + 3 + h3 + 3
box(X0, top, CW, "Classification against the reference annotation: gffcompare 0.12.10 class codes", tags=["3.2"], h=y - top)
arrow(C1 + 19.5, cy + h1, y + GAP); arrow(C2 + 19.5, cy + h1, y + GAP); arrow(C3 + 38, y, y + GAP)
y += GAP
y += box(X0, y, CW, "Differential expression: tximport 1.22.0 → DESeq2 1.34.0 (~condition), transcript level", [
    "primary contrast Y-sperm vs X-sperm (positive log2FC = higher in Y-sperm), padj < 0.05; secondary contrasts against unsorted",
    "log2FC shrunk with ashr; prefilter: mRNA ≥10 counts in ≥3 of 9 libraries, known and novel lncRNA ≥5 counts in ≥2 of 9"],
    tags=["3.3, 3.4"])
arrow(MID, y, y + GAP); y += GAP
DOWN = [("Chromosome distribution of DE transcripts; abundance of all X- and Y-linked transcripts (Figure 2)", "3.5"),
        ("Restriction to one sorted fraction, depth thinning, abundance in unsorted semen and recurrence in both references "
         "(Figure 3; Tables 4 and 5)", "3.6"),
        ("Functional enrichment of autosomal-only DE genes (g:Profiler)", "3.7"),
        ("Reproducibility between the 2 references", "3.8"),
        ("lncRNA - cis-partner gene relationships", "3.9"),
        ("Comparison with published X/Y sperm studies", "3.10")]
y += box(X0, y, CW, "Downstream analyses", [d[0] for d in DOWN], tags=[d[1] for d in DOWN])
note_y = y + 2
H = note_y + 8.0

fig = S.figure(W, H)
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, W); ax.set_ylim(H, 0); ax.axis("off")
for d in draw:
    if d[0] == "arrow":
        _, x, y0, y1 = d
        ax.add_patch(FancyArrowPatch((x, y0), (x, y1), arrowstyle="-|>", mutation_scale=6, lw=0.7, color=S.MUTED,
                                     shrinkA=0, shrinkB=0, zorder=4))
        continue
    _, x, y0, w, h, title, lines, tags, accent, z, center = d
    tx, ha = (x + w / 2, "center") if center else (x + 2.2, "left")
    ax.add_patch(FancyBboxPatch((x, y0), w, h, boxstyle="round,pad=0,rounding_size=1.2", lw=0.6, zorder=z,
                                facecolor=ACC_FILL if accent else FILL, edgecolor=ACC_EDGE if accent else EDGE))
    ty = y0 + 1.7
    ax.text(tx, ty, title, ha=ha, va="top", fontsize=TS, fontweight="bold", color=S.INK, zorder=z + 1)
    if len(tags) == 1 and len(lines) != 1:
        ax.text(x + w - 1.8, ty, tags[0], ha="right", va="top", fontsize=BS, fontweight="bold", color=S.MUTED, zorder=z + 1)
        tags = []
    for i, line in enumerate(lines):
        ly = ty + TS * PT * 1.2 + 0.7 + i * LH
        ax.text(tx, ly, line, ha=ha, va="top", fontsize=BS, color=S.INK, zorder=z + 1)
        if i < len(tags):
            ax.text(x + w - 1.8, ly, tags[i], ha="right", va="top", fontsize=BS, fontweight="bold", color=S.MUTED, zorder=z + 1)
ax.text(X0, note_y, "From assembly onwards, each reference was analyzed at both length thresholds (4 combinations); "
        "lncRNA analyses were additionally split by exon structure arm (8 combinations).", ha="left", va="top", fontsize=5.8,
        color=S.MUTED)
ax.text(X0, note_y + 3.5, "Recurrence in both references (3.6) and lncRNA reproducibility (3.8) used matching between the "
        "references by sequence (gffread 0.12.7, minimap2 2.28).", ha="left", va="top", fontsize=5.8, color=S.MUTED)
S.save(fig, P.OUT, "Figure1_workflow")
