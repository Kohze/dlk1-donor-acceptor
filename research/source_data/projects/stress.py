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
out=[]
for k in ['pair','fine']:
 t=pr.copy() if k=='pair' else x[(x.Df>=10)&(x.Cf>=10)].groupby('project').filter(lambda g:len(g)>=3).copy()
 if k=='fine':t['Dn']=t.Df;t['Cn']=t.Cf;t['Df']=t.D2;t['Cf']=t.C2
 for m in [0,1,2,3]:
  delta=100*((t.Df-m).clip(lower=0)/t.Dn-t.Cf/t.Cn)
  md=delta.groupby(t.project).median()
  out.append([k,'moves',m,len(t),sum(delta>1e-10),len(md),sum(md>1e-10),md.median()])
 for odds in [1.25,1.5,2,3,4]:
  delta=100*(t.Df/(t.Df+odds*(t.Dn-t.Df))-t.Cf/t.Cn)
  md=delta.groupby(t.project).median()
  out.append([k,'inflation',odds,len(t),sum(delta>1e-10),len(md),sum(md>1e-10),md.median()])
z=pd.DataFrame(out,columns='endpoint stress amount n positive projects positive_projects median'.split())
save(z,'stress')
print(z.round(2).to_string(index=False))

