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

import gzip
x=pd.read_table(o/'cross_runs.tsv')
y=pd.read_csv(o/'ctxsra.tsv')
assert (y.avgLength==50).all() and (y.LibraryLayout=='SINGLE').all()
res=[]
for tag in ['J12','J21','E13.5','J0','P0']:
 with gzip.open(next(ac.glob('GSE58523_'+tag+'_*gz')),'rt')as h:
  head=[next(h).strip('\n').split('\t')[2:]for _ in range(3)]
  dat=next(z.strip().split('\t')[2:]for z in h if z.startswith('Dlk1|13386|+'))
 t=pd.DataFrame([*head,dat],index=['GSM','sample_title','type','count']).T
 t.GSM=t.GSM.str.strip();t['count']=t['count'].astype(int)
 t=t.pivot(index=['sample_title','GSM'],columns='type',values='count').reset_index()
 res.append(t.assign(tag=tag))
q=pd.concat(res,ignore_index=True)
save(q,'cross_alleles')
t=x.merge(q,on='sample_title',validate='1:1')
assert len(t)==8
def lower(c,d,w):
 assert d>=c
 return min((1-w)*(d-c)/d,w*(d-c)/(1-c))
def calc(x):
 a,b,h,j,ma,pa=x[['Cf','Cn','Df','Dn','maternal','paternal']].sum()
 r=ma/(ma+pa);w=j/(j+b)
 m=lower(a/b,h/j,w)
 # hold total D fixed, move far -> proximal
 k=next(i for i in range(h+1) if (h-i)/j<=a/b or lower(a/b,(h-i)/j,w)<=r)
 return [ma,pa,r,a,b,h,j,w,h/j-a/b,m,m/(1-m)*(1-r)/r,k]
r1=[(cross,day,rep,*calc(sub))for (cross,day,rep),sub in t.groupby(['cross','day','external_id'])]
r2=[(cross,day,'all',*calc(sub))for (cross,day),sub in t.groupby(['cross','day'])]
p=pd.DataFrame(r2+r1,columns='cross day rep maternal paternal base_fraction Cf Cn Df Dn donor_weight difference min_parental_share min_odds_ratio changes_to_erase'.split())
save(p,'cross_limits')
print(p[['cross','day','rep','base_fraction','difference','min_parental_share','min_odds_ratio','changes_to_erase']].round(4).to_string(index=False))
