"""Rotate (and reverse-complement if needed) a circular organelle so it starts where the reference starts.
usage: rotate.py query.fa reference.fa out.fa new_name   (needs minimap2 on PATH)"""
import sys, subprocess, tempfile, os
q, r, out, name = sys.argv[1:5]
def read(p):
    s = ''.join(l.strip() for l in open(p) if not l.startswith('>')); return s
qs, rs = read(q), read(r)
comp = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
with tempfile.TemporaryDirectory() as d:
    open(f'{d}/q2.fa', 'w').write('>q2\n' + qs + qs + '\n')
    open(f'{d}/head.fa', 'w').write('>head\n' + rs[:3000] + '\n')
    paf = subprocess.run(['minimap2', '-cx', 'asm5', f'{d}/q2.fa', f'{d}/head.fa'], capture_output=True, text=True, check=True).stdout
hits = [l.split('\t') for l in paf.splitlines() if l]
h = max(hits, key=lambda f: int(f[9]))  # most matching bases
qstart, strand, tstart, tend = int(h[2]), h[4], int(h[7]), int(h[8])
L = len(qs)
if strand == '+':
    pos = (tstart - qstart) % L; new = qs[pos:] + qs[:pos]
else:
    # reference base 0 sits at target end (tend - 1 + qstart) on the doubled query, reverse strand
    pos = (tend + qstart) % L; rot = qs[pos:] + qs[:pos]; new = rot.translate(comp)[::-1]
open(out, 'w').write(f'>{name}\n' + '\n'.join(new[i:i+80] for i in range(0, len(new), 80)) + '\n')
print(name, 'length', L, 'strand', strand, 'ref head starts at query', qstart, 'hit', tstart, tend, 'identity', round(int(h[9]) / int(h[10]), 4))
print('first 30 bp ref', rs[:30].upper(), 'new', new[:30].upper())
