"""Make the GenBank GFF3 from the merged gene set: locus_tag on genes, product on CDS, partial ends flagged.
usage: prepare_gff.py merged.gff3 genome.fa LOCUS_PREFIX [products.tsv] > OuroNegro_v1.gff
products.tsv (optional): mRNA_ID<TAB>product name, e.g. from eggNOG or InterProScan; others get 'hypothetical protein'.
A model whose CDS (after its first-segment phase) does not start with ATG is 5' partial; one that does not end in a
stop codon is 3' partial. These get partial=true and start_range/end_range on gene, mRNA and CDS, as NCBI asks."""
import sys, collections
gff, fa, prefix = sys.argv[1:4]
prod = {}
if len(sys.argv) > 4:
    prod = dict(l.rstrip('\n').split('\t')[:2] for l in open(sys.argv[4]) if '\t' in l)
def attrs(s): return dict(kv.split('=', 1) for kv in s.strip().strip(';').split(';') if '=' in kv)
G = {}; n = None
for l in open(fa):
    if l.startswith('>'): n = l[1:].split()[0]; G[n] = []
    else: G[n].append(l.strip())
G = {k: ''.join(v).upper() for k, v in G.items()}
comp = str.maketrans('ACGTN', 'TGCAN')
rows = [l.rstrip('\n').split('\t') for l in open(gff) if not l.startswith('#') and l.count('\t') == 8]
cds = collections.defaultdict(list); parent = {}
for f in rows:
    a = attrs(f[8])
    if f[2] == 'CDS': cds[a['Parent'].split(',')[0]].append((int(f[3]), int(f[4]), f[7], f[0], f[6]))
    elif f[2] == 'mRNA': parent[a['ID']] = a['Parent']
# partial ends per mRNA, as genomic coordinates: (left_partial, right_partial)
part = {}
for m, c in cds.items():
    c.sort(); ch, st = c[0][3], c[0][4]
    seq = ''.join(G[ch][x - 1:y] for x, y, *_ in c)
    first = c[0] if st == '+' else c[-1]
    if st == '-': seq = seq.translate(comp)[::-1]
    off = 0 if first[2] == '.' else int(first[2])
    no5, no3 = not seq[off:].startswith('ATG'), seq[-3:] not in ('TAA', 'TAG', 'TGA')
    part[m] = (no5, no3) if st == '+' else (no3, no5)
gpart = {parent[m]: p for m, p in part.items()}
def flag(f, p):
    if not p or not any(p): return ''
    s = ';partial=true'
    if p[0]: s += f';start_range=.,{f[3]}'
    if p[1]: s += f';end_range={f[4]},.'
    return s
k = 0; tag = {}; npart = 0
print('##gff-version 3')
for f in rows:
    a = attrs(f[8])
    if f[2] == 'gene':
        k += 1; tag[a['ID']] = f'{prefix}_{k * 10:06d}'
        f[8] = f"ID={a['ID']};locus_tag={tag[a['ID']]}" + flag(f, gpart.get(a['ID']))
        npart += any(gpart.get(a['ID'], (0, 0)))
    elif f[2] == 'mRNA':
        f[8] = f"ID={a['ID']};Parent={a['Parent']}" + flag(f, part.get(a['ID']))
    elif f[2] == 'CDS':
        p = a['Parent'].split(',')[0]
        name = prod.get(p, 'hypothetical protein').replace(',', '%2C').replace(';', '%3B')
        pp = part.get(p, (False, False)); ends = [x for x in cds[p]]
        # range flags only on the terminal CDS segment that carries the open end
        lp = pp[0] and int(f[3]) == ends[0][0]; rp = pp[1] and int(f[4]) == ends[-1][1]
        f[8] = f"ID=cds.{p};Parent={p};product={name}" + flag(f, (lp, rp))
    elif f[2] == 'exon':
        f[8] = f"ID={a['ID']};Parent={a['Parent']}" + flag(f, part.get(a['Parent']) and (
            part[a['Parent']][0] and int(f[3]) == min(x for x, *_ in cds[a['Parent']]),
            part[a['Parent']][1] and int(f[4]) == max(y for _, y, *_ in cds[a['Parent']])))
    else:
        continue
    print('\t'.join(f))
print(f'genes {k}, partial {npart}', file=sys.stderr)
