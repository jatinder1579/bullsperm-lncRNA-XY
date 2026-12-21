"""background.py - share of all tested genes that are DE, as the background for lookup.py."""

import sys, csv, math
from collections import defaultdict, Counter
RERUN = sys.argv[1]
tested = set(); sigdir = defaultdict(set)
for r in ('ARSUCD2', 'brahmanY'):
    for ml in ('100', '200'):
        t2g = {}
        for l in open(f'{RERUN}/qc_report/.conc_t2g_{r}_{ml}.tsv'):
            t, g = l.rstrip('\n').split('\t'); t2g[t] = g
        with open(f'{RERUN}/results/07_DE/{r}/mRNA/minlen{ml}/results/Y_vs_X.tsv') as f:
            for row in csv.DictReader(f, delimiter='\t'):
                g = t2g.get(row['transcript_id'])
                if g is None or row['padj'] in ('NA', ''): continue
                key = g if r == 'ARSUCD2' else g
                tested.add(key); p = float(row['padj'])
                if p < 0.05: sigdir[key].add('Y' if float(row['log2FoldChange_shrunk']) > 0 else 'X')
d = Counter('mixed' if len(v) > 1 else next(iter(v)) for v in sigdir.values())
print(f'tested genes {len(tested)}; significant {len(sigdir)} ({100*len(sigdir)/len(tested):.1f}%); direction {dict(d)}')
