"""Summarise the InterProScan 6 TSV for the release gene set.
usage: python3 ips_summary.py results/OuroNegro_v1.tsv proteins.fa > ips_summary.tsv
TSV columns (IPS6): protein, md5, length, analysis, signature, signature description, start, end, score,
status, date, InterPro accession, InterPro description, GO terms, pathways. GO and pathway fields are
'|'-separated and '-' when empty. Counts are per protein; a gene counts once all its proteins are pooled
(gene ID = protein ID without the trailing .N)."""
import sys, collections
tsv, fa = sys.argv[1:3]
prots = [l[1:].split()[0] for l in open(fa) if l.startswith('>')]
gene = lambda p: p.rsplit('.', 1)[0]
# analyses that predict features rather than families or domains
FEATURE = {'TMbed', 'DeepTMHMM2', 'DeepTMHMM', 'MobiDBLite', 'MobiDB-lite', 'Coils', 'COILS', 'AntiFam'}
any_sig, fam_sig, ipr, go, pw, antifam = (set() for _ in range(6))
by_analysis = collections.defaultdict(set)
go_terms, ipr_entries = set(), set()
for l in open(tsv):
    f = l.rstrip('\n').split('\t')
    p, a = f[0], f[3]
    any_sig.add(p); by_analysis[a].add(p)
    if a == 'AntiFam': antifam.add(p)
    if a not in FEATURE: fam_sig.add(p)
    if len(f) > 11 and f[11] not in ('-', ''):
        ipr.add(p); ipr_entries.add(f[11])
    if len(f) > 13 and f[13] not in ('-', ''):
        go.add(p); go_terms.update(t.split('(')[0] for t in f[13].split('|'))
    if len(f) > 14 and f[14] not in ('-', ''):
        pw.add(p)
n_p, n_g = len(prots), len({gene(p) for p in prots})
def row(label, s):
    g = {gene(p) for p in s}
    print(f'{label}\t{len(s)}\t{100 * len(s) / n_p:.1f}\t{len(g)}\t{100 * len(g) / n_g:.1f}')
print('category\tproteins\tpct_proteins\tgenes\tpct_genes')
print(f'input\t{n_p}\t100.0\t{n_g}\t100.0')
row('any_match', any_sig)
row('family_or_domain_signature', fam_sig)
row('interpro_entry', ipr)
row('go_terms', go)
row('pathways', pw)
row('antifam_spurious', antifam)
for a in sorted(by_analysis):
    row(f'analysis:{a}', by_analysis[a])
print(f'distinct_interpro_entries\t{len(ipr_entries)}\t\t\t')
print(f'distinct_go_terms\t{len(go_terms)}\t\t\t')
