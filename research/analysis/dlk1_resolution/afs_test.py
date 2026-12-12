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
from scipy.stats import spearmanr,mannwhitneyu
file=ac/'41467_2026_77129_MOESM4_ESM.xlsx'
assert hashlib.sha256(file.read_bytes()).hexdigest()=='167ffed984293c0a1c278e9bf7f8c97c908b365434a7032a5c9e9447e85ee7fd'
t=openpyxl.load_workbook(file,read_only=True,data_only=True)
def get(n,k=19):return pd.DataFrame([row[:k]for row in t[n].values])
rng=np.random.default_rng(20261212);N=50000
def ci(w):return [np.quantile(w,q)for q in [.025,.975]]
pub=[];raw=[];sens=[]
for name,stop,j,tissue,trans in [('6G,H',21,15,'brain','maternal'),('S8E,F',22,15,'liver','maternal'),('6I,J',14,16,'brain','paternal'),('S8G,H',14,15,'liver','paternal')]:
 t1=get(name);assert t1.loc[2,j]=='mat' and t1.loc[2,3]=='Dlk1'
 u=t1.iloc[3:stop,[1,2,3,j-1,j]].copy()
 u.columns=['id','group','total','pat','mat']
 u['row']=u.index+1;u['sheet']=name;u['tissue']=tissue;u['transmission']=trans
 u[['total','mat','pat']]=u[['total','mat','pat']].astype(float)
 assert np.allclose(u.mat+u.pat,100,atol=.02)
 u['maternal']=u.total*u.mat/100;u['paternal']=u.total*u.pat/100
 u['mutation']=~u.group.str.startswith('WT')
 raw.append(u)
 w,v1=[q.copy()for _,q in u.groupby('mutation')]
 for k in ['total','mat','maternal','paternal']:
  r=w[k].to_numpy();b1=v1[k].to_numpy()
  d1=rng.choice(b1,(N,len(b1))).mean(1);d0=rng.choice(r,(N,len(r))).mean(1)
  pub.append([name,tissue,trans,k,len(r),len(b1),r.mean(),b1.mean(),b1.mean()/r.mean(),*ci(d1/d0),b1.mean()-r.mean(),*ci(d1-d0),np.median(b1)-np.median(r),min(np.delete(b1,i).mean()-r.mean()for i in range(len(b1))),max(np.delete(b1,i).mean()-r.mean()for i in range(len(b1)))])
 def bounds(q):
  tot=np.sort(q.total);frac=np.sort(q.pat)/100
  return (tot@frac[::-1]/len(q),tot@frac/len(q))
 lo,hi=bounds(v1);lo0,hi0=bounds(w)
 gain=v1.total.mean()-w.total.mean()
 sens.append([name,lo/hi0,hi/lo0,gain,v1.paternal.mean()-w.paternal.mean(),(v1.paternal.mean()-w.paternal.mean())/gain,(lo-hi0)/gain,(hi-lo0)/gain])
u=pd.concat(raw);save(u,'IGTRE_individual')
p=pd.DataFrame(pub,columns='sheet tissue transmission measure n0 n1 wt mutant ratio low high change difflo diffhi median_change dropmin dropmax'.split())
save(p,'IGTRE');print(p.iloc[:8,[0,3,6,7,8,9,10,11,12,13,14,15,16]].round(3).to_string(index=False))
z=pd.DataFrame(sens,columns='sheet patRatioLo patRatioHi totalGain patGain patShare shareEnd1 shareEnd2'.split());save(z,'IGTRE_bounds');print(z.round(3).to_string(index=False))
out=[]
for name,cols,keys in [('8H',[3,4,5,6,7,8],['Dlk1','Rtl1','Gtl2','Rian','Mirg','Dio3']),('8D,E,F,G',[5,6,7,8],['weight','placenta','ratio','length'])]:
 u=get(name);u=u.iloc[3:25] if name=='8H' else u[(u[3]=='e15.5')&u[4].isin(['M','F'])]
 assert len(u)==(22 if name=='8H' else 44)
 u=u.copy();u['group']=u[2].str.strip().str.replace('∆','',regex=False).map({'WT':'WT','P CGI':'P','M TRE550':'M','Double':'D'})
 assert not u.group.isna().any()
 for i,k in zip(cols,keys):
  samples=[u.loc[u.group==g,i].dropna().to_numpy(float)for g in ['WT','M','P','D']]
  means=np.array([v.mean()for v in samples])
  wt,mat,pat,both=means
  bs=np.array([rng.choice(v,(N,len(v))).mean(1)for v in samples]);a1,b2,c2,d2=bs
  ad=both+wt-mat-pat
  out.append([k,*map(len,samples),*means,mat+pat-wt,ad,*ci(d2+a1-b2-c2),both/wt,*ci(d2/a1),both*wt/(mat*pat),*ci((a1*d2)/(b2*c2))])
s1=pd.DataFrame(out,columns='trait nwt nm np nd wt m p double additive deviation low high doubleWT lowWT highWT interaction lowInteraction highInteraction'.split())
save(s1,'IGTRE_rescue')
print(s1.iloc[[0,1,6,7,9]].round(3).to_string(index=False))

