"""Sanity checks on a gene GFF3 against its genome.
usage: check_genes.py genes.gff3 genome.fa proteins.fa
Reports: duplicate IDs, orphan parents, CDS not multiple of 3, missing start/stop, internal stops,
CDS outside gene, exon/CDS consistency, genes over N runs, same-strand overlapping genes, seqids absent from genome,
and whether protein FASTA matches translation."""
import sys, collections, re
gff, fa, prot = sys.argv[1:4]
def read(p):
    d = {}; n = None
    for l in open(p):
        if l.startswith('>'): n = l[1:].split()[0]; d[n] = []
        else: d[n].append(l.strip())
    return {k: ''.join(v) for k, v in d.items()}
G = read(fa); P = read(prot)
comp = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
b = 'TCAG'; aa = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
code = {x+y+z: aa[16*i+4*j+k] for i, x in enumerate(b) for j, y in enumerate(b) for k, z in enumerate(b)}
def tr(s): return ''.join(code.get(s[i:i+3], 'X') for i in range(0, len(s) - 2, 3))
def attrs(s): return dict(kv.split('=', 1) for kv in s.strip().strip(';').split(';') if '=' in kv)
ids = collections.Counter(); feat = {}; cds = collections.defaultdict(list); exons = collections.defaultdict(list)
genes = {}; mrna = {}; flags = {}; types = collections.Counter(); problems = collections.Counter(); ex = collections.defaultdict(list)
for l in open(gff):
    if l.startswith('#') or not l.strip(): continue
    f = l.rstrip('\n').split('\t'); a = attrs(f[8]); types[f[2]] += 1
    if f[0] not in G: problems['seqid_not_in_genome'] += 1
    s, e = int(f[3]), int(f[4])
    if s > e or e > len(G.get(f[0], '')): problems['bad_coords'] += 1
    if f[2] in ('gene', 'mRNA'): ids[a['ID']] += 1
    if f[2] == 'gene': genes[a['ID']] = (f[0], s, e, f[6])
    elif f[2] == 'mRNA': mrna[a['ID']] = (a['Parent'], f[0], s, e, f[6])
    elif f[2] == 'CDS': cds[a['Parent']].append((s, e, f[7]))
    elif f[2] == 'exon': exons[a['Parent']].append((s, e))
print('feature types', dict(types))
print('genes', len(genes), 'mRNAs', len(mrna), 'dup IDs', sum(1 for v in ids.values() if v > 1))
per_gene = collections.Counter(p for p, *_ in mrna.values()); print('genes with >1 mRNA', sum(1 for v in per_gene.values() if v > 1), 'genes with no mRNA', len(set(genes) - set(per_gene)))
for m, (g, ch, s, e, st) in mrna.items():
    if g not in genes: problems['mrna_orphan'] += 1; continue
    gc, gs, ge, gst = genes[g]
    if gc != ch or s < gs or e > ge or st != gst: problems['mrna_outside_gene'] += 1
    c = sorted(cds.get(m, []))
    if not c: problems['mrna_no_cds'] += 1; continue
    if c[0][0] < s or c[-1][1] > e: problems['cds_outside_mrna'] += 1
    for (a1, b1, _), (a2, b2, _) in zip(c, c[1:]):
        if a2 <= b1: problems['cds_overlap_within_mrna'] += 1
    exs = sorted(exons.get(m, []))
    # every CDS segment inside some exon
    if any(not any(x <= a1 and b1 <= y for x, y in exs) for a1, b1, _ in c): problems['cds_not_in_exon'] += 1
    seq = ''.join(G[ch][a1-1:b1] for a1, b1, _ in c).upper()
    if st == '-': seq = seq.translate(comp)[::-1]
    first_phase = (c[0] if st == '+' else c[-1])[2]
    # phase consistency
    order = c if st == '+' else c[::-1]; acc = -int(order[0][2]) if order[0][2] != '.' else 0
    for a1, b1, ph in order:
        if ph != '.' and int(ph) != (3 - acc % 3) % 3: problems['phase_inconsistent'] += 1; break
        acc += b1 - a1 + 1
    off = 0 if first_phase == '.' else int(first_phase); seq = seq[off:]
    if off: problems['5prime_partial_phase'] += 1
    if len(seq) % 3: problems['cds_len_not_mult3_after_phase'] += 1; ex['cds_len_not_mult3_after_phase'].append(m)
    if not seq.startswith('ATG'): problems['no_ATG_start'] += 1
    if seq[-3:] not in ('TAA', 'TAG', 'TGA'): problems['no_stop'] += 1
    p = tr(seq)
    if '*' in p[:-1]: problems['internal_stop'] += 1; ex['internal_stop'].append(m)
    if 'N' in seq: problems['N_in_cds'] += 1
    if 'N' * 10 in G[ch][s-1:e].upper(): problems['gene_spans_gap'] += 1; ex['gene_spans_gap'].append(m)
    if any('N' * 10 in G[ch][x-1:y].upper() for x, y in exs): problems['exon_over_gap'] += 1
    if not seq.startswith('ATG') and seq[-3:] not in ('TAA', 'TAG', 'TGA'): problems['both_ends_partial'] += 1
    flags[m] = (not seq.startswith('ATG'), seq[-3:] not in ('TAA', 'TAG', 'TGA'))
    pp = P.get(m)
    if pp is None: problems['protein_missing_in_fasta'] += 1
    elif pp.rstrip('*.') != p.rstrip('*'): problems['protein_fasta_mismatch'] += 1; ex['protein_fasta_mismatch'].append(m)
    if len(p.rstrip('*')) < 50: problems['protein_lt_50aa'] += 1
# same-strand overlaps between genes
by = collections.defaultdict(list)
for g, (ch, s, e, st) in genes.items(): by[(ch, st)].append((s, e, g))
ov = 0
for k, v in by.items():
    v.sort(); end = 0
    for s, e, g in v:
        if s <= end: ov += 1
        end = max(end, e)
print('same-strand gene overlaps', ov)
print('extra proteins in FASTA not in GFF', len(set(P) - set(mrna)))
print('problems', dict(problems) or 'none')
for k, v in ex.items(): print(k, 'examples', v[:5])
pat = re.compile(r'OuroNegro_\w+g\d{6}$')
print('gene IDs not matching OuroNegro_<seq>g<6 digits>', sum(1 for g in genes if not pat.match(g)), list(genes)[:2])
