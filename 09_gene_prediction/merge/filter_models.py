"""Filter EVM models: drop TE-derived and fragment models, rename genes by position.
usage: filter_models.py evm.gff3 prot.fa pfam.domtbl te.bed genome.fai out_prefix cds.fa
TE-derived: a TE-specific Pfam domain, or >= 50% of CDS inside a classified TE (LTR, LINE, DNA, RC, PLE)
            with no other Pfam domain. Models with NB-ARC (PF00931) or TIR (PF01582) are never called TE.
Fragment:   protein < 50 aa, an internal stop, or partial (CDS not starting ATG or not ending in a stop codon) and < 100 aa.
            gffread -y drops the terminal stop, so partial is judged from the CDS (gffread -x).
Short intron: any intron < 10 bp (GenBank rejects these; they are frameshift patches, not introns)."""
import sys, bisect, collections
gff, prot, dom, bed, fai, out, cdsfa = sys.argv[1:8]
TE_PFAM = {'PF00078','PF07727','PF13976','PF00665','PF13683','PF03732','PF14223','PF14244','PF14227',
           'PF17917','PF17919','PF13456','PF03078','PF04827','PF03004','PF10551','PF02992','PF03017',
           'PF13359','PF13963','PF05699','PF14372','PF03108','PF04937','PF13966','PF14111'}
PROTECT = {'PF00931','PF01582'}
TE_CLASS = {'LTR','LINE','DNA','RC','PLE'}
def attrs(s): return dict(kv.split('=',1) for kv in s.strip(';').split(';') if '=' in kv)
# proteins
seqs = {}; name = None
for l in open(prot):
    l = l.strip()
    if l.startswith('>'): name = l[1:].split()[0]; seqs[name] = []
    elif name: seqs[name].append(l)
seqs = {k: ''.join(v) for k, v in seqs.items()}
cdsseq = {}; name = None
for l in open(cdsfa):
    l = l.strip()
    if l.startswith('>'): name = l[1:].split()[0]; cdsseq[name] = []
    elif name: cdsseq[name].append(l)
cdsseq = {k: ''.join(v).upper() for k, v in cdsseq.items()}
# pfam hits per protein (domtblout: col0 target, col4 query accession)
pf = collections.defaultdict(set)
for l in open(dom):
    if l.startswith('#'): continue
    c = l.split()
    pf[c[0]].add(c[4].split('.')[0])
# TE intervals, merged per chromosome
iv = collections.defaultdict(list)
for l in open(bed):
    c = l.split('\t')
    if c[3].split('/')[0] in TE_CLASS: iv[c[0]].append((int(c[1]), int(c[2])))
merged = {}
for ch, L in iv.items():
    L.sort(); m = []
    for s, e in L:
        if m and s <= m[-1][1]: m[-1][1] = max(m[-1][1], e)
        else: m.append([s, e])
    merged[ch] = (m, [x[0] for x in m])
def te_bp(ch, s, e):  # 0-based half-open
    if ch not in merged: return 0
    m, starts = merged[ch]; i = max(bisect.bisect_right(starts, s) - 1, 0); bp = 0
    while i < len(m) and m[i][0] < e:
        bp += max(0, min(e, m[i][1]) - max(s, m[i][0])); i += 1
    return bp
# read GFF
lines = [l.rstrip('\n').split('\t') for l in open(gff) if not l.startswith('#') and l.strip()]
lines = [f for f in lines if len(f) == 9]
genes = {}; mrna2gene = {}; cds = collections.defaultdict(list)
for f in lines:
    a = attrs(f[8])
    if f[2] == 'gene': genes[a['ID']] = f
    elif f[2] == 'mRNA': mrna2gene[a['ID']] = a['Parent']
    elif f[2] == 'CDS':
        for p in a['Parent'].split(','): cds[p].append((f[0], int(f[3]) - 1, int(f[4])))
reason = {}
for m, g in mrna2gene.items():
    p = seqs.get(m, '')
    core = p.rstrip('.*')
    clen = sum(e - s for _, s, e in cds[m]); tbp = sum(te_bp(c, s, e) for c, s, e in cds[m])
    doms = pf.get(m, set())
    r = 'keep'
    cc = sorted((s, e) for _, s, e in cds[m])
    if any(s2 - e1 < 10 for (_, e1), (s2, _) in zip(cc, cc[1:])): r = 'short_intron'
    elif len(core) < 50: r = 'fragment_short'
    elif '.' in core or '*' in core: r = 'fragment_internal_stop'
    elif (not cdsseq.get(m, '').startswith('ATG') or cdsseq.get(m, '')[-3:] not in ('TAA', 'TAG', 'TGA')) and len(core) < 100: r = 'fragment_partial'
    elif doms & PROTECT: r = 'keep'
    elif doms & TE_PFAM: r = 'te_pfam'
    elif clen and tbp / clen >= 0.5 and not (doms - TE_PFAM): r = 'te_overlap'
    reason[g] = (r, m, len(core), round(tbp / clen, 3) if clen else 0, ','.join(sorted(doms)))
with open(out + '.filter_table.tsv', 'w') as o:
    o.write('evm_gene\tdecision\tmrna\tprotein_aa\tcds_te_fraction\tpfam\n')
    for g, v in reason.items(): o.write('\t'.join(map(str, (g,) + v)) + '\n')
cnt = collections.Counter(v[0] for v in reason.values())
# rename kept genes by chromosome order and position, step 10
order = [l.split('\t')[0] for l in open(fai)]
rank = {c: i for i, c in enumerate(order)}
kept = sorted((g for g, v in reason.items() if v[0] == 'keep'),
              key=lambda g: (rank[genes[g][0]], int(genes[g][3])))
newid = {}; per = collections.Counter()
for g in kept:
    ch = genes[g][0]; per[ch] += 1
    newid[g] = f"OuroNegro_{ch}g{per[ch] * 10:06d}"
m_new = {m: newid[g] + '.1' for m, g in mrna2gene.items() if g in newid}
with open(out + '.gff3', 'w') as o, open(out + '.id_map.tsv', 'w') as idm:
    o.write('##gff-version 3\n')
    for g in kept: idm.write(f'{newid[g]}\t{g}\n')
    feat_n = collections.Counter()
    for f in lines:
        a = attrs(f[8])
        if f[2] == 'gene':
            if a['ID'] not in newid: continue
            f[1] = 'EVM' if f[1] != 'rescue' else 'EVM_rescue'; f[8] = f"ID={newid[a['ID']]}"
        elif f[2] == 'mRNA':
            if a['ID'] not in m_new: continue
            f[1] = 'EVM' if f[1] != 'rescue' else 'EVM_rescue'; f[8] = f"ID={m_new[a['ID']]};Parent={newid[a['Parent']]}"
        elif f[2] in ('exon', 'CDS'):
            p = a['Parent'].split(',')[0]
            if p not in m_new: continue
            feat_n[(p, f[2])] += 1
            f[1] = 'EVM' if f[1] != 'rescue' else 'EVM_rescue'; f[8] = f"ID={m_new[p]}.{f[2].lower()}{feat_n[(p, f[2])]};Parent={m_new[p]}"
        else: continue
        o.write('\t'.join(f) + '\n')
print('EVM genes', len(reason)); [print(k, v) for k, v in sorted(cnt.items())]; print('kept', len(kept))
