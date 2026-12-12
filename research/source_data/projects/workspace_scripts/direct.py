from pathlib import Path
import pandas as pd,numpy as np,re,sys,json
b=Path(__file__).resolve().parent
a=b.parent/'dlk1_computational_audit'
d=b.parents[1]/'output/manuscripts/DLK1'
def save(t,name):t.to_csv(b/(name+'.tsv'),sep='\t',index=False)
from collections import defaultdict, Counter
import gzip
r=d/'Dlk1_distal_RNA/source_data'
ref=''.join((r/'inputs/mm10_chr12_109440000_109470000.fa').read_text().splitlines()[1:]).upper()
def dna(i,j):return ref[i-440001:j-440000]
def rc(z):return z.translate(str.maketrans('ACGT','TGCA'))[::-1]
seeds={dna(x,x+20) for x in range(458250,463830,10)}
seeds.update(rc(w) for w in list(seeds))
tabs={};diag=[]
def index(L):
 hits=defaultdict(set)
 for off in range(12,L-11):
  panel={k+s:dna(last-off+1,last)+dna(e+460001,e+460000+L-off) for k,last in [('C',459892),('D',459832)] for e,s in [(42,'_042'),(45,'_045'),(111,''),(117,'2')]}
  for k,w in panel.items():
   for seq in [w,rc(w)]:hits[seq].add((off,k))
 good={i:True for i in range(12,L-11)}
 for seq,labs in hits.items():
  if len(labs)>1 or seq in ref or not any(seq[j:j+21] in seeds for j in range(L-20)):
   for i,k in labs:good[i]=False
 diag.append([L,len(good),sum(good.values()),sum(v and 15<=k<=L-15 for k,v in good.items())])
 return {seq:next(iter(labs)) for seq,labs in hits.items() if good[next(iter(labs))[0]]}
counts=defaultdict(set);runs=set()
for f in (r/'reads').glob('*.tsv.gz'):
 run,mate,N=f.name.split('.')[0].split('_');runs.add(run)
 for line in gzip.open(f,'rt'):
  n,name,seq,q=line.rstrip().split('\t')
  assert name.split()[0]=='@'+run+'.'+str(int(n)+1) and int(n)<int(N)
  L=len(seq)
  if L not in tabs:tabs[L]=index(L)
  if seq in tabs[L]:
   off,k=tabs[L][seq]
   for cutoff in [12,15]:
    if min(off,L-off)>=cutoff:counts[run,cutoff,n].add(k)
assert all(len(z)==1 for z in counts.values())
out=[]
for run in sorted(runs):
 for anchor in [12,15]:
  c=Counter(next(iter(z)) for (t,h,i),z in counts.items() if run==t and anchor==h)
  out.append(dict(external_id=run,anchor=anchor,**c))
w=pd.DataFrame(out).fillna(0)
for k in 'CD':
 for suf in ('_042','_045','','2'):w[k+suf]=w.get(k+suf,0)
save(w,'direct')
save(pd.DataFrame(diag,columns=['length','possible','retained12','retained15']),'offsets')
print(diag[:10],len(counts))
