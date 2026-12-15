"""Convert the Liftoff-based organelle GFF3 to a GenBank 5-column feature table.
usage: gff_to_tbl.py in.gff3 genome.fa seqid out.tbl [pseudogenes.tsv]
pseudogenes.tsv: start<TAB>end<TAB>strand<TAB>gene name[<TAB>note[<TAB>pseudogene type]], added as gene features
with /pseudogene=<type> when a type is given, else /pseudo.
Interval order: trans-spliced features keep the GFF line order (biological order, as in RefSeq);
others are sorted 5' to 3'. Intervals that run past the origin are split at the sequence end.
Qualifiers kept: gene, product, exception (RNA editing, trans-splicing), note; Liftoff's own tags are dropped.
An edited start codon (not ATG, CDS with exception RNA editing) gets transl_except aa:Met in place of the exception."""
import sys, collections, urllib.parse
gff, fa, seqid, out = sys.argv[1:5]
SEQ = ''.join(l.strip() for l in open(fa) if not l.startswith('>')).upper(); L = len(SEQ)
comp = str.maketrans('ACGT', 'TGCA')
def attrs(s): return {k: urllib.parse.unquote(v) for k, v in (kv.split('=', 1) for kv in s.strip().strip(';').split(';') if '=' in kv)}
rows = [l.rstrip('\n').split('\t') for l in open(gff) if not l.startswith('#') and l.count('\t') == 8]
genes = collections.OrderedDict(); kids = collections.defaultdict(list); exons = collections.defaultdict(list)
for f in rows:
    a = attrs(f[8]); s, e, st = int(f[3]), int(f[4]), f[6]
    if f[2] == 'gene':
        genes.setdefault(a['ID'], {'a': a, 'iv': []})['iv'].append((s, e, st))
    elif f[2] in ('CDS', 'tRNA', 'rRNA'):
        key = (a['Parent'], f[2], a.get('ID'))
        if not kids[a['Parent']] or kids[a['Parent']][-1][0] != key:
            kids[a['Parent']].append((key, a, []))
        kids[a['Parent']][-1][2].append((s, e, st))
    elif f[2] == 'exon':
        exons[a['Parent']].append((s, e, st))
def order(iv, trans):
    if trans: return iv
    iv = sorted(set(iv))
    return iv if iv[0][2] == '+' else iv[::-1]
def split_origin(iv):
    o = []
    for s, e, st in iv:
        if e <= L: o.append((s, e, st))
        elif s > L: o.append((s - L, e - L, st))
        else:
            a, b = (s, L, st), (1, e - L, st)
            o += [a, b] if st == '+' else [b, a]
    return o
def lines(iv, ftype):
    o = []
    for i, (s, e, st) in enumerate(iv):
        x, y = (s, e) if st == '+' else (e, s)
        o.append(f'{x}\t{y}' + (f'\t{ftype}' if i == 0 else ''))
    return o
def exc(a):
    v = a.get('exception', '')
    return [x.strip() for x in v.split(',') if x.strip()]
feats = []
for gid, g in genes.items():
    a = g['a']; trans = 'trans-splicing' in exc(a)
    giv = split_origin(order(g['iv'], trans))
    q = [('gene', a.get('gene') or a.get('Name'))]
    if a.get('Note') and 'GH805' not in a['Note'] and not kids.get(gid): q.append(('note', a['Note']))
    feats.append((min(s for s, _, _ in giv), lines(giv, 'gene'), q + [('exception', 'trans-splicing')] * trans))
    for (pid, ftype, fid), ka, iv in kids.get(gid, []):
        if ftype != 'CDS': iv = exons.get(fid, iv)
        t = 'trans-splicing' in exc(ka)
        iv = split_origin(order(iv, t))
        q = [('product', ka['product'])] if 'product' in ka else []
        q += [('exception', x) for x in exc(ka)]
        if ka.get('Note'): q.append(('note', ka['Note']))
        if ftype == 'CDS':
            s0, e0, st0 = iv[0]
            cod = SEQ[s0 - 1:s0 + 2] if st0 == '+' else SEQ[e0 - 3:e0].translate(comp)[::-1]
            if cod != 'ATG' and 'RNA editing' in exc(ka):
                pos = f'{s0}..{s0 + 2}' if st0 == '+' else f'complement({e0 - 2}..{e0})'
                q.append(('transl_except', f'(pos:{pos},aa:Met)'))
                q = [x for x in q if x != ('exception', 'RNA editing')]  # the transl_except covers the edit; validator calls the exception unnecessary
            elif cod != 'ATG': print('non-ATG start without RNA editing:', ka.get('gene'), cod, file=sys.stderr)
        feats.append((min(s for s, _, _ in iv), lines(iv, ftype), q))
if len(sys.argv) > 5:
    for l in open(sys.argv[5]):
        s, e, st, name, *rest = l.rstrip('\n').split('\t')
        iv = [(int(s), int(e), st)]
        # optional 5th column: note; optional 6th: pseudogene type (else plain /pseudo)
        q = [('gene', name)] + ([('pseudogene', rest[1])] if len(rest) > 1 and rest[1] else [('pseudo', '')])
        if rest and rest[0]: q.append(('note', rest[0]))
        feats.append((int(s), lines(iv, 'gene'), q))
feats.sort(key=lambda r: r[0])
with open(out, 'w') as o:
    o.write(f'>Feature {seqid}\n')
    for _, ls, q in feats:
        o.write('\n'.join(ls) + '\n')
        for k, v in q: o.write(f'\t\t\t{k}\t{v}\n')
print(out, 'features', len(feats), file=sys.stderr)
