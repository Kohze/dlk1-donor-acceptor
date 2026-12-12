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

import openpyxl
t=openpyxl.load_workbook(ac/'41467_2026_77129_MOESM4_ESM.xlsx',read_only=True,data_only=True)
u=pd.read_table(o/'IGTRE_individual.tsv')
rng=np.random.default_rng(20261212);N=50000
z=[]
for s1,g in u.groupby('sheet'):
 def parts(x):
  # Share of total increase attributable to the paternal signal
  p,t=x[['paternal','total']].to_numpy().T
  idx=rng.integers(len(p),size=(N,len(p)))
  return np.stack([p[idx].mean(1),t[idx].mean(1)])
 w,v1=[q.copy()for _,q in g.groupby('mutation')]
 a1,b1=parts(v1)-parts(w)
 ratio=a1/b1
 def share(v,w):
  return (v.paternal.mean()-w.paternal.mean())/(v.total.mean()-w.total.mean())
 drop=[share(v1.drop(i),w) for i in v1.index]+[share(v1,w.drop(i))for i in w.index]
 # Sensitivity to a common miscalibration of the two allele odds in one tissue
 tests=[]
 for factor in [.5,1,2]:
  fn=lambda y:(y.total*y.pat/(y.pat+factor*y.mat)).mean()
  tests.append((fn(v1)-fn(w))/(v1.total.mean()-w.total.mean()))
 z.append([s1,share(v1,w),min(drop),max(drop),np.mean(b1<=0),*np.quantile(ratio,[.025,.975]),*tests])
z=pd.DataFrame(z,columns='sheet fraction low_drop high_drop nonpositiveGain low_boot high_boot half_as_much observed twice_as_much'.split());save(z,'IGTRE_stress');print(z.round(4))
g=pd.DataFrame(t['8D,E,F,G'].values);g=g[(g[3]=='e15.5')&g[4].isin(['M','F'])].copy()
g['group']=g[2].str.strip().str.replace('∆','',regex=False).map({'WT':'WT','P CGI':'P','M TRE550':'M','Double':'D'})
z=[]
for sex,s1 in g.groupby(4):
 for key,n in [('weight',5),('length',8)]:
  cells=[s1.loc[s1.group==k,n].astype(float) for k in ['WT','M','P','D']]
  means=[x.mean() for x in cells]
  z.append([sex,key,*[len(x)for x in cells],*means,means[0]+means[3]-means[1]-means[2]])
z=pd.DataFrame(z,columns='sex trait nwt nm np nd wt m p double contrast'.split());save(z,'IGTRE_sex');print(z.round(3).to_string(index=False))

