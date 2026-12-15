"""Write the NCBI genome FASTA (.fsa) with source and chromosome/organelle tags in the deflines.
usage: make_fsa.py genome.fa out.fsa [chloroplast.fa] [mitochondrion.fa]
Chromosome names cannot contain 'chr', so Chr01 gets [chromosome=1]; the SeqID stays Chr01.
Unplaced scaffolds get no location tag. Organelle files are added only if given (from organelles/)."""
import sys, re
src = '[organism=Phaseolus vulgaris] [cultivar=Ouro Negro]'
def read(path):
    name, buf = None, []
    for l in open(path):
        if l.startswith('>'):
            if name: yield name, ''.join(buf)
            name, buf = l[1:].split()[0], []
        else: buf.append(l.strip())
    if name: yield name, ''.join(buf)
def write(o, sid, tags, seq):
    o.write(f'>{sid} {src} {tags}'.rstrip() + '\n')
    for i in range(0, len(seq), 80): o.write(seq[i:i + 80] + '\n')
genome, out = sys.argv[1], sys.argv[2]
org = sys.argv[3:5]
with open(out, 'w') as o:
    n = 0
    for sid, seq in read(genome):
        m = re.fullmatch(r'Chr(\d+)', sid)
        write(o, sid, f'[location=chromosome] [chromosome={int(m.group(1))}]' if m else '', seq.strip('Nn'))
        n += 1
    for loc, path in zip(['chloroplast', 'mitochondrion'], org):
        recs = list(read(path))
        for i, (sid, seq) in enumerate(recs, 1):
            # a single circular molecule is complete; a multipartite plant mitogenome is tagged per molecule after checking
            tag = f'[location={loc}]'
            if len(recs) == 1: tag += ' [topology=circular] [completeness=complete]'
            write(o, f'{loc}' if len(recs) == 1 else f'{loc}_{i}', tag, seq)
            n += 1
print('sequences written', n)
