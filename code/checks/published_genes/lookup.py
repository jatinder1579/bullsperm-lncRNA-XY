"""lookup.py - published X/Y-differential genes in this study's mRNA DE results (any transcript of the gene, both
references and length thresholds; significant = any transcript with padj < 0.05).
Usage: lookup.py <build_dir> <results_dir> <shen_tsv_dir> <uniprot_map.tsv> <out_prefix> [genes...]"""

import sys, csv, re, math
from collections import defaultdict
BUILD, RERUN, SHEN, UPMAP, OUT = sys.argv[1:6]; ONLY = sys.argv[6:]
sys.path.insert(0, BUILD); import published_list as P
REFS, MLS = ('ARSUCD2', 'brahmanY'), ('100', '200')
SEX = {'NC_037357.1': 'X', 'NC_040105.1': 'X', 'NC_082638.1': 'Y', 'CM011803.1': 'Y', 'NC_006853.1': 'MT'}

voc = {r: {} for r in REFS}
for r in REFS:
    for l in open(f'{BUILD}/vocab_{r}.tsv'):
        g, c, b, p = l.rstrip('\n').split('\t'); voc[r][g] = (c, b, p)
def norm_prod(p): return re.sub(r', transcript variant \S+$', '', p).strip().lower()
prod_index = {r: defaultdict(list) for r in REFS}
for r in REFS:
    for g, (c, b, p) in voc[r].items():
        if p: prod_index[r][norm_prod(p)].append(g)

ALIAS = {
 'ATP5F1B': ['ATP5B'], 'ATP5F1A': ['ATP5A1'], 'TUBB4B': ['TUBB2C'], 'ODF3': ['CIMAP1A'],
 'CALM': ['CALM1', 'CALM2', 'CALM3'],
 'TUBA3': ['LOC100295712', 'LOC113907218'], 'TUBB5': ['TUBB'],
 'MT-CYB': ['CYTB'], 'MT-CO1': ['COX1'], 'MT-CO2': ['COX2'], 'MT-ND1': ['ND1'], 'MT-ND2': ['ND2'],
 'ADFP': ['PLIN2'], 'OPN': ['SPP1'], 'LGB': ['PAEP', 'LOC113901792'], 'Tom40A': ['TOMM40'], 'LRRC48': ['DRC3'],
 'UTY': ['LOC132344466'], 'SUBH2BV': ['LOC113879192'], 'ZNF474': ['LOC139029562', 'LOC113895586'],
 'BSP1': ['LOC113876423'], 'ADAM1A': ['LOC112442047'], 'LOC113902971': ['PTI'],
 'FAHD2A': ['LOC113900915'],
 'LOC107131528': ['LOC132344086', 'LOC113884924'],
 'LOC109573654': ['LOC113877121'], 'LOC109554052': ['LOC113886040'], 'LOC109555711': ['LOC113887668'],
}
NOSELF = {'CALM', 'ADAM1A'}
syn = defaultdict(set)
for row in csv.DictReader(open(UPMAP), delimiter='\t'):
    toks = row['Gene Names'].split()
    for t in toks: syn[t].update(toks)

def candidates(sym, extra=()):
    c = [] if sym in NOSELF else [sym]
    c += ALIAS.get(sym, []) + [t for t in sorted(syn.get(sym, ())) if t != sym] + [t for t in extra if t != sym]
    return list(dict.fromkeys(c))

def resolve(sym, extra=()):
    out = {}
    for r in REFS:
        names = [n for n in candidates(sym, extra) if n in voc[r]]
        how = 'symbol' if sym in names else ('alias' if names else '')
        if not names:
            o = [x for x in REFS if x != r][0]
            src = [n for n in candidates(sym, extra) if n in voc[o]]
            prods = {norm_prod(voc[o][n][2]) for n in src if voc[o][n][2]}
            hits = [g for p in prods for g in prod_index[r].get(p, [])]
            if len(hits) == 1: names, how = hits, 'product'
            elif len(hits) > 1: how = f'ambiguous product ({len(hits)} genes)'
        out[r] = (names, how)
    return out

t2g = {}; de = {}
for r in REFS:
    for ml in MLS:
        m = defaultdict(list)
        for l in open(f'{RERUN}/qc_report/.conc_t2g_{r}_{ml}.tsv'):
            t, g = l.rstrip('\n').split('\t'); m[g].append(t)
        t2g[(r, ml)] = m
        rows = {}
        with open(f'{RERUN}/results/07_DE/{r}/mRNA/minlen{ml}/results/Y_vs_X.tsv') as f:
            for row in csv.DictReader(f, delimiter='\t'): rows[row['transcript_id']] = row
        de[(r, ml)] = rows

def fnum(x):
    try: v = float(x); return None if math.isnan(v) else v
    except (TypeError, ValueError): return None

def look(sym, extra=()):
    res = resolve(sym, extra)
    chrom = set(); tx_in_de = set(); tested = set(); sig = []; best = None; best_ref = {}; best_rm = {}
    for r in REFS:
        names, how = res[r]
        for n in names: chrom.add(SEX.get(voc[r][n][0].split(',')[0], 'A'))
        for ml in MLS:
            for n in names:
                for t in t2g[(r, ml)].get(n, []):
                    row = de[(r, ml)].get(t)
                    if row is None: continue
                    tx_in_de.add((r, t)); p = fnum(row['padj'])
                    if p is None: continue
                    tested.add((r, t)); lfc = fnum(row['log2FoldChange_shrunk'])
                    rec = (p, lfc, r, ml, t, n)
                    if best is None or p < best[0]: best = rec
                    if r not in best_ref or p < best_ref[r][0]: best_ref[r] = rec
                    if (r, ml) not in best_rm or p < best_rm[(r, ml)][0]: best_rm[(r, ml)] = rec
                    if p < 0.05: sig.append(rec)
    dirs = {('Y' if s[1] > 0 else 'X') for s in sig}
    sig_all = list(sig)
    sig_tx, thr = {}, defaultdict(set)
    for s in sig:
        thr[(s[2], s[4])].add(s[3])
        if (s[2], s[4]) not in sig_tx or s[0] < sig_tx[(s[2], s[4])][0]: sig_tx[(s[2], s[4])] = s
    sig = [(*v, '+'.join(sorted(thr[k]))) for k, v in sig_tx.items()]
    return dict(res=res, chrom='/'.join(sorted(chrom)) or '-', n_de=len(tx_in_de), n_tested=len(tested), best=best,
                best_ref=best_ref, best_rm=best_rm, sig=sorted(sig), sig_all=sorted(sig_all), our_dir=('mixed' if len(dirs) > 1 else (dirs.pop() if dirs else '')))

def status(L):
    if not any(L['res'][r][0] for r in REFS): return 'not annotated / not mapped'
    if L['n_de'] == 0: return 'annotated, not in the mRNA DE table'
    if L['n_tested'] == 0: return 'in the DE table, padj NA'
    return 'significant' if L['sig'] else 'tested, not significant'

def fmt_rec(s): return f"{s[2]}/{s[6] if len(s) > 6 else s[3]} {s[4]} ({s[5]}) padj={s[0]:.3g} lfc={s[1]:+.2f}"

if ONLY:
    for g in ONLY:
        L = look(g); print(f'## {g}: {status(L)} | chr {L["chrom"]} | map {L["res"]} | in DE {L["n_de"]} tested {L["n_tested"]} | dir {L["our_dir"]}')
        for r, s in L['best_ref'].items(): print('   best', fmt_rec(s))
        for s in L['sig']: print('   sig ', fmt_rec(s))
    sys.exit()

rows = []
for study, (species, sorting, method, doi, lst) in P.STUDIES.items():
    for sym, rep, d, ev, det, note in lst: rows.append((study, species, method, doi, sym, rep, d, ev, det, note, ()))
for sheet, ev in (('SDEPs 31', 'quant'), ('SEPs 239', 'only')):
    rr = list(csv.reader(open(f'{SHEN}/pr0c00358_si_003.xlsx__{sheet}.tsv'), delimiter='\t')); h = rr[0]
    for r in rr[1:]:
        g = r[h.index('Gene.names...primary..')].strip(); toks = r[h.index('Gene.names')].split()
        if r[0] == 'O62828': g, toks = 'HADHA', ['HADHA']
        if ev == 'quant':
            d = 'X' if r[h.index('Change of X/Y')] == 'UP' else 'Y'
            det = f"X/Y {float(r[h.index('Ratio')]):.2f}, P {float(r[h.index('pValue')]):.3f}"
        else:
            d = r[h.index('Group')]; n = sum(1 for c in h if re.fullmatch(d + r'\d', c) and r[h.index(c)] not in ('NA', ''))
            det = f'{d} only, {n}/5 replicates'
        rows.append(('Shen 2021', 'bovine', 'TMT LC-MS/MS, membrane proteins', '10.1021/acs.jproteome.0c00358',
                     g or '', f"{r[0]} {r[h.index('Protein.names')][:60]}", d, ev, det, '' if g else 'no gene name in UniProt', tuple(toks)))

cache = {}
with open(OUT + '_rows.tsv', 'w') as o:
    o.write('\t'.join(['study', 'species', 'method', 'doi', 'gene', 'reported_as', 'reported_dir', 'evidence', 'detail', 'note',
                       'map_ARSUCD2', 'map_brahmanY', 'chrom', 'status', 'n_tx_in_DE', 'n_tx_tested', 'best_padj', 'best_lfc_shrunk',
                       'best_where', 'best_padj_ARSUCD2', 'best_padj_brahmanY', 'n_sig_tx', 'sig_tx', 'our_dir', 'agreement', 'sig_detail', 'best_ARSUCD2_where', 'best_brahmanY_where', 'padj_by_thr_ARSUCD2', 'padj_by_thr_brahmanY']) + '\n')
    for (study, sp, meth, doi, sym, rep, d, ev, det, note, extra) in rows:
        if not sym:
            o.write('\t'.join([study, sp, meth, doi, '', rep, d, ev, det, note] + ['', '', '-', 'not annotated / not mapped'] + [''] * 16) + '\n'); continue
        key = (sym, extra)
        if key not in cache: cache[key] = look(sym, extra)
        L = cache[key]; st = status(L); b = L['best']
        agree = '' if st != 'significant' else ('mixed' if L['our_dir'] == 'mixed' else ('same' if L['our_dir'] == d else 'opposite'))
        mp = [f"{','.join(L['res'][r][0])} [{L['res'][r][1]}]" if L['res'][r][0] else (L['res'][r][1] or '-') for r in REFS]
        o.write('\t'.join(map(str, [study, sp, meth, doi, sym, rep, d, ev, det, note, *mp, L['chrom'], st, L['n_de'], L['n_tested'],
            f'{b[0]:.3g}' if b else '', f'{b[1]:+.2f}' if b and b[1] is not None else '', f'{b[2]}/{b[3]} {b[4]}' if b else '',
            *[f"{L['best_ref'][r][0]:.3g}" if r in L['best_ref'] else '' for r in REFS],
            len(L['sig']), '; '.join(fmt_rec(s) for s in L['sig']), L['our_dir'], agree,
            ' | '.join(f'{s[2]}\t{s[3]}\t{s[4]}\t{s[0]:.3g}\t{s[1]:+.2f}' for s in L['sig_all']).replace('\t', ';'),
            *[f"{L['best_ref'][r][3]}" if r in L['best_ref'] else '' for r in REFS],
            *['; '.join(f"{ml} nt: {L['best_rm'][(r, ml)][0]:.3g}" for ml in ('200', '100') if (r, ml) in L['best_rm']) for r in REFS]])) + '\n')
print('rows:', len(rows))
