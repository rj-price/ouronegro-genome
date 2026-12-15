"""Compare each CDS (by ID, segments sorted by strand and position) between our annotation and the reference."""
import sys, collections
def seq(p): return ''.join(l.strip() for l in open(p) if l[0] != '>').upper()
comp = str.maketrans('ACGTN', 'TGCAN')
def cds(gff, s):
    L = len(s); d = collections.defaultdict(list)
    for l in open(gff):
        f = l.rstrip('\n').split('\t')
        if len(f) != 9 or f[2] != 'CDS': continue
        a, b = int(f[3]), int(f[4]); ss = (s + s)[a - 1:b] if b > L else s[a - 1:b]
        if a > L: ss = s[a - 1 - L:b - L]
        d[f[8].split('ID=')[1].split(';')[0]].append((f[6], a if f[6] == '+' else -a, ss if f[6] == '+' else ss.translate(comp)[::-1]))
    # segments in transcription order within each strand, so both files are read the same way
    return {k: ''.join(x[2] for x in sorted(v)) for k, v in d.items()}
for x, r in [('cp', 'NC_009259.1'), ('mt', 'NC_045135.1')]:
    o = cds(f'OuroNegro_{x}.gff3', seq(f'OuroNegro_{x}.fa')); R = cds(f'../ref/{r}.gff3', seq(f'../ref/{r}.fa'))
    same = sum(o.get(k) == v for k, v in R.items()); missing = [k for k in R if k not in o]
    diff = [(k, len(R[k]), len(o[k]), sum(a != b for a, b in zip(R[k], o[k]))) for k in R if k in o and o[k] != R[k]]
    print(x, 'CDS ref', len(R), 'ours', len(o), 'identical', same, 'missing', missing, 'differing (id, ref len, our len, mismatches)', diff)
