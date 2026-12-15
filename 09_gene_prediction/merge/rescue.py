"""Add back gene models that EVM missed.
usage: rescue.py evm.gff3 out.gff3 source=prep.evm.gff3 [source=...]
EVM's trellis sometimes skips a locus even when several inputs agree on it exactly.
A model is rescued when its CDS chain (all CDS coordinates and the strand) is predicted
identically by at least 2 sources and its span overlaps no EVM gene on either strand.
Overlapping candidates are resolved by most sources, then BRAKER3 present, then CDS length.
Rescued models get source 'rescue' and exon = CDS, like EVM output."""
import sys, collections
evm_gff, out = sys.argv[1:3]
srcs = dict(a.split('=', 1) for a in sys.argv[3:])
MIN_SRC = 2

def attrs(s): return dict(kv.split('=', 1) for kv in s.strip().strip(';').split(';') if '=' in kv)

# EVM gene spans per chromosome
spans = collections.defaultdict(list)
for l in open(evm_gff):
    f = l.rstrip('\n').split('\t')
    if len(f) == 9 and f[2] == 'gene': spans[f[0]].append((int(f[3]), int(f[4])))
def hits_evm(ch, a, b): return any(x <= b and a <= y for x, y in spans[ch])

# CDS chains from every source
support = collections.defaultdict(set); phase = {}
for s, p in srcs.items():
    cds = collections.defaultdict(list); where = {}
    for l in open(p):
        f = l.rstrip('\n').split('\t')
        if len(f) == 9 and f[2] == 'CDS':
            m = attrs(f[8])['Parent'].split(',')[0]
            cds[m].append((int(f[3]), int(f[4]), f[7])); where[m] = (f[0], f[6])
    for m, c in cds.items():
        k = (where[m][0], where[m][1], tuple(sorted((x, y) for x, y, _ in c)))
        support[k].add(s); phase.setdefault(k, [ph for _, _, ph in sorted(c)])

cand = []
for (ch, strand, c), ss in support.items():
    if len(ss) < MIN_SRC: continue
    a, b = c[0][0], c[-1][1]
    if hits_evm(ch, a, b): continue
    cand.append((len(ss), 'BRAKER3' in ss, sum(y - x + 1 for x, y in c), ch, strand, c, ss))
cand.sort(key=lambda r: (-r[0], -r[1], -r[2]))
taken = collections.defaultdict(list); keep = []
for r in cand:
    ch, c = r[3], r[5]; a, b = c[0][0], c[-1][1]
    if any(x <= b and a <= y for x, y in taken[ch]): continue
    taken[ch].append((a, b)); keep.append(r)

with open(out, 'w') as o:
    for l in open(evm_gff): o.write(l)
    for i, (n, _, _, ch, strand, c, ss) in enumerate(sorted(keep, key=lambda r: (r[3], r[5][0][0])), 1):
        g, m = f'rescue.TU.{ch}.{i}', f'rescue.model.{ch}.{i}'
        a, b = c[0][0], c[-1][1]
        note = 'rescue_sources=' + ','.join(sorted(ss))
        o.write(f'{ch}\trescue\tgene\t{a}\t{b}\t.\t{strand}\t.\tID={g};Name={note}\n')
        o.write(f'{ch}\trescue\tmRNA\t{a}\t{b}\t.\t{strand}\t.\tID={m};Parent={g}\n')
        for j, ((x, y), ph) in enumerate(zip(c, phase[(ch, strand, c)]), 1):
            o.write(f'{ch}\trescue\texon\t{x}\t{y}\t.\t{strand}\t.\tID={m}.exon{j};Parent={m}\n')
            o.write(f'{ch}\trescue\tCDS\t{x}\t{y}\t.\t{strand}\t{ph}\tID={m}.cds{j};Parent={m}\n')
cnt = collections.Counter(r[0] for r in keep)
print('candidate chains', len(cand), 'rescued', len(keep), 'by number of sources', dict(sorted(cnt.items())))
print('rescued with BRAKER3', sum(r[1] for r in keep))
