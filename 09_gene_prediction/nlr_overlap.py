import sys, collections
def genes(path):
    d=collections.defaultdict(list)
    for l in open(path):
        if l.startswith('#'): continue
        f=l.rstrip('\n').split('\t')
        if len(f)<9 or f[2] not in ('gene','mRNA','transcript'): continue
        d[f[0]].append((int(f[3]),int(f[4])))
    return d
nlr=[l.split('\t') for l in open('nlr_annotator/OuroNegro_v1_NLR.txt')]
tools={}
for t in ['helixer','tiberius','annevo','oriongeno']:
    p=f'abinitio/{t}/OuroNegro_{t}.gff3'
    try: open(p)
    except FileNotFoundError: p=p[:-4]+'gtf'
    tools[t]=genes(p)
# extra sets as name=path arguments, e.g. merged=merge/final/OuroNegro_v1.genes.gff3
for arg in sys.argv[1:]:
    n,p=arg.split('=',1); tools[n]=genes(p)
hit=collections.Counter(); anyhit=0; allhit=0
for r in nlr:
    c,s,e=r[0],int(r[3]),int(r[4]); L=e-s+1; got=[]
    for t,g in tools.items():
        # gene covers >=50% of the NLR locus
        if any(min(e,b)-max(s,a)+1>=0.5*L for a,b in g.get(c,[])): hit[t]+=1; got.append(t)
    anyhit+=bool(got); allhit+=len(got)==len(tools)
print('NLR loci',len(nlr))
for t in tools: print(t,hit[t])
print('any',anyhit,'all',allhit)
