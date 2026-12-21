"""build_s32.py - Supplementary Table S32 (xlsx). Usage: build_s32.py <build_dir> <out.xlsx>"""

import sys, csv
from collections import Counter, OrderedDict
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment, PatternFill, Border, Side
from openpyxl.utils import get_column_letter
BUILD, OUT = sys.argv[1:3]
sys.path.insert(0, BUILD); import published_list as P
R = list(csv.DictReader(open(f'{BUILD}/out_rows.tsv'), delimiter='\t'))
ORDER = ['Chen 2012', 'Chen 2014', 'De Canio 2014', 'Scott 2018', 'Laxmivandana 2021', 'Shen 2021', 'Sharma 2022', 'Cheng 2024',
         'He 2024', 'Wang 2025', 'Umehara 2019', 'Wen 2023', 'Murasing 2025']
META = {k: v[:4] for k, v in P.STUDIES.items()}
META['Shen 2021'] = ('bovine', 'flow-sorted', 'TMT LC-MS/MS, membrane proteins', '10.1021/acs.jproteome.0c00358')
EV = {'quant': 'quantitative difference', 'only': 'detected in one fraction only', 'qPCR': 'qPCR', 'targeted': 'targeted (single protein)'}
def rep_dir(r):
    return f"{r['reported_dir']} only" if r['evidence'] == 'only' else f"higher in {r['reported_dir']}"
def chrom(c):
    return {'A': 'autosomal', 'X': 'X', 'Y': 'Y', 'MT': 'mitochondrial', '-': '', 'A/X': 'X in one reference'}.get(c, c)
def low(r, ref): return r[f'padj_by_thr_{ref}']
def sigcell(r):
    if not r['sig_detail']: return ''
    g = OrderedDict()
    for item in r['sig_detail'].split(' | '):
        ref, ml, t, p, l = item.split(';'); g.setdefault((ref, t), []).append((ml, p, l))
    return '; '.join(f"{ref} {t}: " + ', '.join(f"{ml} nt padj {p}, log2FC {l.replace('-', '−')}" for ml, p, l in sorted(v, key=lambda x: -int(x[0]))) for (ref, t), v in g.items())
STATUS = {'significant': 'significant (padj < 0.05)', 'tested, not significant': 'tested, not significant',
          'in the DE table, padj NA': 'padj NA (independent filtering)', 'annotated, not in the mRNA DE table': 'not in the mRNA DE table (prefilter)',
          'not annotated / not mapped': 'not mapped to a cattle gene'}
HEAD = ['Study', 'Species', 'Sorting', 'Method', 'Reported as (name / accession in the source)', 'Gene (cattle symbol used here)',
        'Cattle chromosome', 'Reported direction', 'Evidence', 'Source detail', 'Result in this study',
        'Lowest padj, ARSUCD2 (by length threshold)', 'Lowest padj, brahmanY (by length threshold)', 'Significant transcript(s) (Y vs X; shrunk log2FC)', 'Direction in this study',
        'Agreement with report', 'Mapping note']

wb = Workbook(); ws = wb.active; ws.title = 'S32'
F = Font(name='Arial', size=9); FB = Font(name='Arial', size=9, bold=True); FT = Font(name='Arial', size=11, bold=True)
ws['A1'] = ('Supplementary Table S32. Genes and proteins reported as differing between X- and Y-sperm in published studies, '
            'and their result in this study\'s transcript-level mRNA DE (Y_sperm vs X_sperm). See the Legend sheet.')
ws['A1'].font = FT
ws.append([]); ws.append(HEAD)
for c in ws[3]: c.font = FB; c.fill = PatternFill('solid', fgColor='D9D9D9'); c.alignment = Alignment(wrap_text=True, vertical='top')
rows = sorted(R, key=lambda r: (ORDER.index(r['study']), ['quant', 'qPCR', 'targeted', 'only'].index(r['evidence']), r['reported_dir'], (r['gene'] or 'zzz').upper()))
for r in rows:
    sp, so, me, doi = META[r['study']]
    st = STATUS[r['status']]
    ws.append([f"{r['study'].rsplit(' ', 1)[0]} et al., {r['study'].rsplit(' ', 1)[1]} (doi:{doi})", sp, so, me, r['reported_as'], r['gene'],
               chrom(r['chrom']), rep_dir(r), EV[r['evidence']], r['detail'], st, low(r, 'ARSUCD2'), low(r, 'brahmanY'), sigcell(r),
               {'X': 'higher in X', 'Y': 'higher in Y', 'mixed': 'transcripts in both directions'}.get(r['our_dir'], ''),
               r['agreement'], r['note']])
for row in ws.iter_rows(min_row=4):
    for c in row: c.font = F; c.alignment = Alignment(wrap_text=True, vertical='top')
W = [26, 10, 14, 18, 30, 13, 11, 11, 15, 18, 22, 14, 14, 46, 14, 11, 30]
for i, w in enumerate(W, 1): ws.column_dimensions[get_column_letter(i)].width = w
ws.freeze_panes = 'A4'; ws.auto_filter.ref = f'A3:{get_column_letter(len(HEAD))}{ws.max_row}'

def summ(sel):
    rr = [r for r in R if r['gene'] and sel(r)]; genes = {}
    for r in rr: genes.setdefault(r['gene'], r)
    st = Counter(g['status'] for g in genes.values()); nt = st['significant'] + st['tested, not significant']
    pr = [r for r in rr if r['status'] == 'significant']; ag = Counter(r['agreement'] for r in pr)
    return len(rr), len(genes), nt, st['significant'], len(pr), ag
indep = lambda r: r['study'] != 'Murasing 2025'
S_all = summ(indep); S_q = summ(lambda r: indep(r) and r['evidence'] == 'quant'); S_o = summ(lambda r: indep(r) and r['evidence'] == 'only')
S_m = summ(lambda r: r['study'] == 'Murasing 2025')

lg = wb.create_sheet('Legend')
lines = [
 ('Supplementary Table S32 - legend', FT),
 ('', F),
 ('What the table shows', FB),
 ('One row per gene or protein that a published study reported as differing between X- and Y-sperm, with that gene\'s result in this study. '
  'Studies were found by a structured search (Methods). Umar et al. (2025, doi:10.1038/s41598-025-99438-2) analyzed the same libraries and is compared in Table 7; '
  'Murasing et al. (2025) chose its genes from the same dataset (PRJNA976949) and is listed last for reference, outside the independent counts.', F),
 ('', F),
 ('How the genes were taken from each study', FB),
 ('Genes were taken as reported in the main and supplementary tables (and, for Sharma et al. 2022 and Cheng et al. 2024, which do not publish full lists, '
  'every protein named with a direction). Accessions were mapped to cattle gene symbols with UniProt and NCBI; where an author\'s label and accession disagree, '
  'the accession was used and the conflict is given in "Mapping note". Proteins that could not be mapped to a cattle gene (16 from Shen et al., three from Cheng et al., two from He et al., one each from Sharma et al. and Wang et al.) are listed but not tested. '
  'Shen et al. 2021: 31 quantitative DEPs (Table S2, "SDEPs 31") and 239 proteins detected in one fraction only ("SEPs 239"; the number of the five replicates '
  'in which each was detected is given). Pig genes (Cheng et al. 2024) and goat genes (He et al. 2024) were matched by symbol. '
  'Umehara et al. 2019 and Wen et al. 2023: TLR7 and TLR8, reported on X-bearing sperm in the main text; a later study found both proteins '
  'equally in X- and Y-sperm of mice, cattle and humans (Zhao et al. 2025, doi:10.1016/j.isci.2025.113164). Chen et al. 2014: the four '
  'differentially expressed unigenes the authors annotated as known proteins (Table 1); the other 27 match only nucleotide sequences or nothing and are '
  'described by the authors as of unknown function. Laxmivandana et al. 2021: Table 1 and Supplementary Table S2 (TUBB4B: table value higher in Y, '
  'text says higher in X; the table value is used and flagged). Murasing et al. 2025: nine genes higher in Y and seven higher in X by qPCR (Results and '
  'Conclusions; the abstract says eight in X).', F),
 ('', F),
 ('How each gene was looked up here (same rule as Section 3.10.1 / Supplementary Table S28)', FB),
 ('Every transcript assigned to the gene (reference and novel StringTie isoforms) in the mRNA DE tables (Y_sperm vs X_sperm), at both length thresholds '
  '(100 and 200 nt) and on both references. "Significant" = at least one transcript with padj < 0.05. Direction: negative log2FC = higher in X_sperm. '
  'The lowest padj per reference is given for each length threshold (200 nt first, the values quoted in Section 3.10.1 and Supplementary Table S28). Symbols absent from one reference were matched through aliases, or through a unique exact '
  'product name ("Mapping note"). "Agreement" compares the direction of the significant transcript(s) with the reported direction.', F),
 ('', F),
 ('Summary (independent studies; genes counted once)', FB),
 (f'All rows: {S_all[0]} study-gene rows, {S_all[1]} genes; {S_all[2]} tested here, {S_all[3]} significant ({100*S_all[3]/S_all[2]:.1f}%). '
  f'Of {S_all[4]} significant study-gene pairs, {S_all[5]["same"]} agree in direction, {S_all[5]["opposite"]} are opposite and {S_all[5]["mixed"]} mixed.', F),
 (f'Reported with a quantitative difference: {S_q[1]} genes, {S_q[2]} tested, {S_q[3]} significant ({100*S_q[3]/S_q[2]:.1f}%); '
  f'{S_q[5]["same"]} same, {S_q[5]["opposite"]} opposite. The two immunostaining reports (TLR7, TLR8) were tested and not significant.', F),
 (f'Detected in one fraction only: {S_o[1]} genes, {S_o[2]} tested, {S_o[3]} significant ({100*S_o[3]/S_o[2]:.1f}%); '
  f'{S_o[5]["same"]} same, {S_o[5]["opposite"]} opposite, {S_o[5]["mixed"]} mixed.', F),
 ('Six of the 38 significant genes reached padj < 0.05 at one length threshold only (TPM4, HNRNPF, SCIN and DNAH2 at 100 nt; DCTN3 and CD58 at 200 nt).', F),
 ('X-linked genes (on the X in both references): 9 tested, 5 significant (FUNDC2, PDHA1, PGK1, PRDX4, G6PD), all higher in X_sperm, including PRDX4 and G6PD '
  'reported as higher or only present in Y-sperm. Two more tested genes are on the X in one reference only (SLC9A6: X in brahmanY, unplaced scaffold in ARSUCD2; '
  'SMIM13: autosomal, with an X-linked copy LOC112445190 in ARSUCD2); neither was significant.', F),
 ('Background: of all 22,493 genes with a tested transcript, 2,365 (10.5%) were significant: 1,780 (75%) higher in X_sperm, 498 (21%) higher in Y_sperm '
  'and 87 (4%) with transcripts in both directions. Expected direction matches by chance for the 39 significant pairs = 26 × 0.753 + 13 × 0.211 = 22.3 (26 pairs reported higher in X, 13 in Y). '
  'X-linked genes (placed on the X in the reference tested, using that reference\'s transcripts): 283 of 769 significant (36.8%), 280 higher in X_sperm.', F),
 (f'Murasing et al. 2025 (same dataset): {S_m[1]} genes, {S_m[2]} tested, {S_m[3]} significant.', F),
 ('', F),
 ('Literature search (4 November 2026)', FB),
 ('PubMed (titles/abstracts; 131 records) and Europe PMC (TITLE_ABS; 145 records), 149 unique after merging; reference lists of six reviews and the citing '
  'articles of the included studies were screened as well. Inclusion: X- and Y-sperm separated by any method, any species, with the differing genes or proteins named. '
  'Excluded: sorted versus unsorted comparisons only, DNA methylation (Shangguan et al., 2025) and small-RNA (Zhou et al., 2020) studies, and studies naming no '
  'gene or protein (Hendriksen et al., 1996; Howes et al., 1997: no X/Y difference found). Debnath et al. (2026, doi:10.1111/rda.70267) was excluded because it '
  'compared X-sorted with unsorted semen only and took its two proteins (CLRN3, SCAMP1) from Shen et al. (2021), where both are listed. PubMed query:', F),
 (open(BUILD + '/query.txt').read().strip(), F),
 ('Europe PMC query:', F),
 (open(BUILD + '/query_europepmc.txt').read().strip(), F),
 ('', F),
 ('Abbreviations', FB),
 ('DEP, differentially expressed protein; FC, fold change; padj, Benjamini-Hochberg adjusted P; nt, minimum transcript length threshold; '
  'X only / Y only, detected in that fraction and not the other; MT, mitochondrial genome (annotated in ARSUCD2 only).', F),
]
for i, (t, f) in enumerate(lines, 1):
    c = lg.cell(row=i, column=1, value=t); c.font = f; c.alignment = Alignment(wrap_text=True, vertical='top')
lg.column_dimensions['A'].width = 150
wb.move_sheet('Legend', offset=-1)
wb.save(OUT)
print('saved', OUT, ws.max_row - 3, 'rows'); print('all', S_all); print('quant', S_q); print('only', S_o); print('murasing', S_m)
