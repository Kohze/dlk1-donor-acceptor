from pathlib import Path
import re, json, pandas as pd,numpy as np,sys,hashlib
o=Path(__file__).resolve().parent
ac=o.parent/'inputs_raw'
v=o.parent/'dlk1_print2'
b=v.parent/'dlk1_extensions';a=v.parent/'dlk1_computational_audit'
d=o.parent/'inputs_local'
A=d/'Dlk1_donor_preference_print';B=d/'DLK1_peptide_coverage_print'
def save(t,name):t.to_csv(o/(name+'.tsv'),sep='\t',index=False)
s=d/'Dlk1_print/source_data'
f=d/'Dlk1_donor_acceptor_print/source_data'
e=d/'Dlk1_adipogenesis/source_data'
l=d/'Dlk1_distal_RNA/source_data'

from scipy.stats import hypergeom
# Conditional on the margins of each parent's 2x2 table. For all-D-far,
# maximize Pr(all D far) over the unknown integer parent x donor and parent x pair margins.
x=pd.read_table(o/'cross_limits.tsv').query('cross=="JB6"')
out=[];lib={}
for r in x.itertuples():
 n=r.Cn+r.Dn;d=r.Dn;k=r.Df+r.Cf
 assert d==r.Df
 levels=[]
 for m in range(0,n//2+1):
  a,b=np.meshgrid(np.arange(min(d,m)+1),np.arange(max(0,k-n+m),min(k,m)+1))
  pr=hypergeom.pmf(d-a,n-m,k-b,d-a)
  if m:pr*=hypergeom.pmf(a,m,b,a)
  i=np.unravel_index(pr.argmax(),pr.shape)
  levels.append([m,pr[i],a[i],b[i]])
 if r.rep!='all':lib[r.rep]=(r,levels)
 ix=int(np.ceil(r.base_fraction*n))
 mx=max(levels[:ix+1],key=lambda t:t[1])
 req=next(lev[0]for lev in levels if lev[1]>=.05)
 out.append([r.day,r.rep,n,d,ix,*mx,req,req/n])
z=pd.DataFrame(out,columns='day rep N D cap used prob maternal_D maternal_far first05 fraction05'.split())
save(z,'cross_conditional');print(z.to_string(index=False))

from itertools import product
rows=[]
for day in [12,21]:
 u,v=[(r,p)for r,p in lib.values() if r.day==day]
 for scale in [1,1.5,2,2.5,3,4]:
  def bound(pair):
   r,levels=pair
   cap=int(np.ceil(scale*r.base_fraction*(r.Dn+r.Cn)))
   return cap,max(z[1] for z in levels[:cap+1])
  a1,p1=bound(u);a2,p2=bound(v)
  rows.append([day,scale,a1,a2,p1,p2,p1*p2])
s1=pd.DataFrame(rows,columns='day scale cap1 cap2 first second joint'.split())
save(s1,'cross_cap')
print(s1.to_string(index=False))

