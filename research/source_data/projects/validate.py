from pathlib import Path
import pandas as pd,numpy as np
root=Path(__file__).resolve().parent
src=root/'source_data'
def read(n):return pd.read_table(src/(n+'.tsv'))
def save(t,name):t.to_csv(src/(name+'.tsv'),sep='\t',index=False)
out=[];project=[];runs=[]
for name,pre in [('original',''),('additional','validation_')]:
 x=read(pre+'counts').merge(read(pre+'metadata')[['external_id','sample_acc','experiment_acc','library_strategy']],on='external_id',validate='one_to_one')
 if not pre:
  prev=set(x.external_id)
  samples=set(x.sample_acc.dropna())
 else:
  assert not prev.intersection(x.external_id)
  print('shared samples',len(samples.intersection(x.sample_acc)))
 print(name,len(x),x.project.nunique(),x.sample_acc.isna().sum())
 for k in 'DC':
  x[k+'f']=x[k+'2']+x[k]
  x[k+'p']=x[k+'_042']+x[k+'_045']
  x[k+'n']=x[k+'f']+x[k+'p']
 x['pair']=100*(x.Df/x.Dn-x.Cf/x.Cn)
 x['fine']=100*(x.D2/x.Df-x.C2/x.Cf)
 for group,q in [('all',x),('sample',x.sort_values('external_id').drop_duplicates('sample_acc')),('rna',x[x.library_strategy=='RNA-Seq'])]:
  for end,suff in [('pair','n'),('fine','f')]:
   for cutoff in [5,10,20]:
    y=q[(q['C'+suff]>=cutoff)&(q['D'+suff]>=cutoff)]
    u=y.groupby('project')[end].agg(['size','median','min','max'])
    h=u[u['size']>=3].copy()
    z=y[y.project.isin(h.index)].copy()
    out.append([name,group,end,cutoff,len(y),len(u),len(z),len(h),(z[end]>0).sum(),(z[end]==0).sum(),(h['median']>0).sum(),(h['median']==0).sum(),*h['median'].quantile([0,.25,.5,.75,1])])
    if group=='all' and cutoff==10:
     print(name,end,z.library_strategy.value_counts().to_dict(),z.sample_acc.nunique())
     project.append(h.reset_index().assign(panel=name,endpoint=end))
     runs.append(z.assign(panel=name,endpoint=end))
stats=pd.DataFrame(out,columns='panel group endpoint depth passing projects_passing runs projects positive_runs ties positive_projects project_ties low q25 med q75 high'.split())
save(stats,'replication');save(pd.concat(project),'panel_projects');save(pd.concat(runs),'panel_runs')
print(stats.query('panel=="additional" and (group=="all" or depth==10)').round(2).to_string(index=False))
p=pd.concat(project)
print(p.query('panel=="additional" and median <=0').to_string(index=False))
z=pd.concat(runs)
g=z.query('endpoint=="pair"').groupby(['panel','project'])[['C_042','D_042','D_045','Cn','Dn']].sum().reset_index()
save(g,'junction_context')
print(g.groupby('panel')[['C_042','D_042','D_045']].sum())
print(g.groupby('panel')[['C_042','D_042','D_045']].agg(lambda s:(s>=3).sum()))

