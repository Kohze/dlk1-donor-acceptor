from pathlib import Path
import pandas as pd,numpy as np,re,sys,json
b=Path(__file__).resolve().parent/'source_data'
a=b.parent/'dlk1_computational_audit'
d=b.parents[1]/'output/manuscripts/DLK1'
def save(t,name):t.to_csv(b/(name+'.tsv'),sep='\t',index=False)
import numpy as np
x=pd.read_table(b/'counts.tsv')
v=pd.read_table(b/'selection.tsv').set_index('project')
for k in 'DC':
 x[k+'f']=x[k+'2']+x[k]
 x[k+'p']=x[k+'_042']+x[k+'_045']
 x[k+'n']=x[k+'f']+x[k+'p']
x['delta']=100*(x.Df/x.Dn-x.Cf/x.Cn)
x['eligible']=x[['Dn','Cn']].min(axis=1)
prim=x[x.eligible>=10].copy()
pr=prim.groupby('project').filter(lambda g:len(g)>=3)
from scipy.stats import hypergeom
from scipy.special import logsumexp
from scipy.optimize import brentq
def test(arr):
 probs=np.array([1.]);z=0;nf=0
 for a1,b1,c1,d1 in arr:
  n=a1+b1+c1+d1;K=a1+c1;r=a1+b1
  lo=max(0,r+K-n);hi=min(K,r)
  if lo==hi:continue
  p=hypergeom.pmf(np.arange(lo,hi+1),n,K,r)
  probs=np.convolve(probs,p)
  z+=a1-lo;nf+=1
 assert np.isclose(probs.sum(),1)
 return nf,probs[z:].sum(),probs[:z+1].sum()
out=[]
for k in ['pair','fine']:
 t=pr if k=='pair' else x[(x.Df>=10)&(x.Cf>=10)].groupby('project').filter(lambda g:len(g)>=3)
 for name,q in t.groupby('project'):
  arr=q[['Df','Dp','Cf','Cp'] if k=='pair' else ['D2','D','C2','C']].values
  nf,p,r=test(arr)
  out.append([k,name,nf,p,r,min(1,2*min(p,r))])
z=pd.DataFrame(out,columns='endpoint project informative upper lower central'.split())
for k,t in z.groupby('endpoint'):
 t=t.sort_values('central')
 z.loc[t.index,'holm']=np.minimum(1,np.maximum.accumulate(t.central.values*np.arange(len(t),0,-1)))
 print(k,len(t),sum(t.central<.05),sum(z.loc[t.index,'holm']<.05),sum((z.loc[t.index,'holm']<.05)&(t.lower<t.upper)),t.iloc[:1].to_string(index=False))
save(z,'conditional')
q=pd.read_table(b/'projects.tsv')
print(q[q.study_title.str.contains('m6a|methyladenosine|immunoprecip|RIP.seq|CLIP.seq',case=False)].project.to_list())
print(q[~q.study_title.str.contains('m6a|methyladenosine|immunoprecip|RIP.seq|CLIP.seq',case=False)]['median'].median())
print('pct',pr.Dn.div(pr.Cn).median())
print(pd.read_table(b/'annotated.tsv').query('project=="SRP101942" and eligible>=10')[['D','D2','D_042','D_045','C','C2','C_042','C_045']])
print([(q, len(t),sum(t.n)) for q,t in v.groupby('theme')])
