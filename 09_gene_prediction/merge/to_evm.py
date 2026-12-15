"""Reduce an AGAT-normalised GFF3 to gene/mRNA/exon/CDS for EVM, set the source column and prefix IDs.
usage: to_evm.py <source_name> <in.gff3> > out.gff3"""
import sys
src, path = sys.argv[1], sys.argv[2]
keep = {'gene', 'mRNA', 'exon', 'CDS'}
def attrs(s):
    return dict(kv.split('=', 1) for kv in s.strip(';').split(';') if '=' in kv)
n = 0
for line in open(path):
    if line.startswith('#') or not line.strip():
        continue
    f = line.rstrip('\n').split('\t')
    if len(f) != 9:
        continue
    if f[2] == 'transcript':  # OrionGeno via AGAT keeps 'transcript'; EVM needs mRNA
        f[2] = 'mRNA'
    if f[2] not in keep:
        continue
    a = attrs(f[8])
    out = []
    if 'ID' in a:
        out.append(f"ID={src}.{a['ID']}")
    elif f[2] in ('exon', 'CDS'):
        n += 1
        out.append(f"ID={src}.{f[2]}{n}")
    if 'Parent' in a:
        out.append('Parent=' + ','.join(f"{src}.{p}" for p in a['Parent'].split(',')))
    f[1] = src
    f[5] = '.'
    if f[2] != 'CDS':
        f[7] = '.'
    f[8] = ';'.join(out)
    print('\t'.join(f))
