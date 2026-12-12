from pathlib import Path
import pandas as pd,numpy as np,re,sys,json
b=Path(__file__).resolve().parent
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
import gzip
from scipy.io import mmread
out=[]
for project in sorted(x[x.eligible>=5].project.unique()):
 f=b.parents[1]/'analysis_cache/dlk1_panel'/project
 ids=pd.read_table(f/'ID.gz').rail_id
 rr=pd.read_table(f/'RR.gz',usecols=[0,1,2,4])
 with gzip.open(f/'MM.gz','rb') as q:mat=mmread(q).tocsr()
 assert mat.shape==(len(rr),len(ids))
 sub=x[x.project==project].set_index('rail_id').loc[ids]
 for k,l in [('C',109459893),('D',109459833)]:
  for suffix,r in zip(['_042','_045','','2'],[42,45,111,117]):
   rows=np.where((rr.iloc[:,0]=='chr12')&(rr.iloc[:,1]==l)&(rr.iloc[:,2]==109460000+r)&(rr.iloc[:,3]=='+'))[0]
   assert (np.asarray(mat[rows,:].sum(0)).ravel()==sub[k+suffix].values).all()
 out.append([project,len(ids),8*len(ids)])
 save(pd.DataFrame(out,columns=['project','runs','cells_checked']),'verification')
print(len(out))
