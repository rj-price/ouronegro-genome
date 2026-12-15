"""Replace Liftoff's partial models of trans-spliced genes with every reference feature of those genes,
coordinates mapped through a single end-to-end minimap2 alignment (query = ours, target = reference).
usage: fix_transspliced.py ref.gff3 liftoff.gff3 aln.paf seqid out.gff3"""
import sys, re, collections
ref_gff, lo_gff, paf, seqid, out = sys.argv[1:6]
# reference -> ours position map from the cigar (1-based)
f = open(paf).readline().rstrip('\n').split('\t')
qs, ts, QL, TL = int(f[2]), int(f[7]), int(f[1]), int(f[6]); cig = [x for x in f[12:] if x.startswith('cg:Z:')][0][5:]
m = {}; q, t = qs, ts
for n, op in re.findall(r'(\d+)([MIDX=])', cig):
    n = int(n)
    if op in 'M=X':
        for i in range(n): m[t + i + 1] = q + i + 1
        q += n; t += n
    elif op == 'I': q += n
    else: t += n
def mp(x):
    # features crossing the origin run past the reference length: wrap, map, unwrap
    return m[x] if x <= TL else m[x - TL] + QL
def attrs(s): return dict(kv.split('=', 1) for kv in s.split(';') if '=' in kv)
rows = [l.rstrip('\n').split('\t') for l in open(ref_gff) if l[0] != '#' and l.count('\t') == 8]
ts_genes = {attrs(r[8])['ID'] for r in rows if r[2] in ('gene', 'pseudogene') and 'trans-splicing' in r[8]}
names = {attrs(r[8])['ID']: attrs(r[8]).get('Name') for r in rows if attrs(r[8])['ID'] in ts_genes}
# drop Liftoff's versions (same IDs, or children of them)
keep = []; drop_ids = set(ts_genes)
for l in open(lo_gff):
    if l[0] == '#' or l.count('\t') != 8: keep.append(l); continue
    a = attrs(l.rstrip('\n').split('\t')[8])
    if a.get('ID') in drop_ids or a.get('Parent') in drop_ids or (a.get('ID', '').split('_')[0] in drop_ids):
        drop_ids.add(a.get('ID', '')); continue
    keep.append(l)
added = collections.Counter(); bad = 0
for r in rows:
    a = attrs(r[8]); gid = a['ID'] if a['ID'] in ts_genes else a.get('Parent')
    if gid not in ts_genes: continue
    s, e = mp(int(r[3])), mp(int(r[4]))
    if s > QL and e > QL: s, e = s - QL, e - QL  # wholly past the origin: bring back into 1..length
    if r[2] == 'CDS' and e - s != int(r[4]) - int(r[3]): bad += 1
    keep.append('\t'.join([seqid, 'reference_map'] + r[2:3] + [str(s), str(e)] + r[5:]) + '\n'); added[r[2]] += 1
open(out, 'w').writelines(keep)
print('trans-spliced genes', sorted(set(names.values())), 'features added', dict(added), 'CDS segments with a length change', bad)
