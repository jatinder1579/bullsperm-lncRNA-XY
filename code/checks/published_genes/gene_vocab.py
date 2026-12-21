"""gene_vocab.py - gene symbol to chromosome, biotypes and product from an annotation GTF.
Usage: gene_vocab.py <gtf> <out.tsv>"""

import sys, re
genes = {}
for line in open(sys.argv[1]):
    if line.startswith('#'): continue
    f = line.rstrip('\n').split('\t')
    if len(f) < 9 or f[2] != 'transcript': continue
    a = f[8]
    g = re.search(r'gene "([^"]+)"', a) or re.search(r'gene_id "([^"]+)"', a)
    if not g: continue
    g = g.group(1)
    bt = re.search(r'transcript_biotype "([^"]+)"', a); pr = re.search(r'product "([^"]+)"', a)
    d = genes.setdefault(g, [set(), set(), ''])
    d[0].add(f[0]); d[1].add(bt.group(1) if bt else '-')
    if pr and not d[2]: d[2] = pr.group(1)
with open(sys.argv[2], 'w') as o:
    for g, (c, b, p) in sorted(genes.items()):
        o.write(f"{g}\t{','.join(sorted(c))}\t{','.join(sorted(b))}\t{p}\n")
print(len(genes), 'genes')
