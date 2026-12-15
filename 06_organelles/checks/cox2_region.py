import sys
seq=''.join(l.strip() for l in open('OuroNegro_mt.fa') if not l.startswith('>')).upper()
comp=str.maketrans('ACGTN','TGCAN')
code={}
b='TCAG'; aa='FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
i=0
for x in b:
    for y in b:
        for z in b: code[x+y+z]=aa[i]; i+=1
def tr(s): return ''.join(code.get(s[j:j+3],'X') for j in range(0,len(s)-2,3))
# minus strand, hit 150076-150645; take 150076-3000 .. 150645+3000 and translate the hit frame
lo,hi=150076-3000,150645+3000
rc=seq[lo-1:hi].translate(comp)[::-1]   # rc[0] = genomic hi
off=hi-150645                            # hit start in rc
p=tr(rc[off%3:])
k=(off-off%3)//3
print('hit frame, 1000 aa upstream..downstream; hit starts at aa',k)
print(p[k-60:k], '|', p[k:k+200], '|', p[k+200:k+260])
# where does the ORF containing the hit start and stop?
s=p.rfind('*',0,k); e=p.find('*',k)
print('ORF in this frame: stop upstream at aa',s,'; next stop at aa',e,'; first M after upstream stop:',p.find('M',s))
st=p.find('M',s); 
g5=hi-(off%3)-3*st; g3=hi-(off%3)-3*(e+1)+1
print('ORF genomic (minus strand):',g3,'-',g5,'len aa',e-st)
