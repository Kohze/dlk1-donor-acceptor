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
from itertools import combinations
m=pd.read_table(b/'metadata.tsv')
x=x.merge(m[['external_id','sample_acc','experiment_acc','sample_title','library_selection']],validate='1:1')
save(x,'annotated')
stats=[]
def report(t,name,score='delta',n=3):
 z=t.groupby('project')[score].agg(['size','median','min','max'])
 g=z[z['size']>=n]
 h=t[t.project.isin(g.index)]
 stats.append([name,len(t),len(z),len(g),len(h),(g['median']>0).sum(),(h[score]>0).sum(),(h[score]==0).sum(),*g['median'].quantile([0,.25,.5,.75,1])])
 return g,h
for l in [5,10,20,30,50]:
 g,h=report(x[x.eligible>=l],str(l))
 if l==10:
  gp=g.copy();pr=h.copy()
  for k in ['C','D']:
   gp[k+'n']=pr.groupby('project')[k+'n'].sum()
   gp[k+'share']=(100*pr[k+'f']/pr[k+'n']).groupby(pr.project).median()
  gp['neg']=pr.delta.lt(0).groupby(pr.project).sum()
  save(gp.join(v).sort_values('median').reset_index(),'projects')
  save(pr[pr.delta<=0],'exceptions')
  print('LOO',pd.Series([g.drop(i)['median'].median() for i in g.index]).agg(['min','max']).values,'depth',pr[['Cn','Dn','Cf','Df']].sum().to_list(),pr[['Cn','Dn']].median().to_list())
  print('dup',pr.external_id.nunique(),pr.experiment_acc.nunique(),pr.sample_acc.nunique(),v.loc[g.index].study_title.nunique())
  print('themes',gp.join(v).groupby('theme')['median'].agg(['size','median']))
for n in [1,5,8]:report(x[x.eligible>=10],'n'+str(n),n=n)
for lab,i in [('distal','f'),('proximal','p')]:
 suffix='2' if i=='f' else '_045'
 x[lab]=100*(x['D'+suffix]/x['D'+i]-x['C'+suffix]/x['C'+i])
 for l in [5,10]:
  g,h=report(x[(x['C'+i]>=l)&(x['D'+i]>=l)],lab+str(l),lab)
  save(g.reset_index(),lab+str(l))
  if l==10:
   report(h,'matched'+lab)
   print(lab,'same runs',h.delta.median(),h[lab].median())
for k in ['sample_acc','experiment_acc']:
 s1=x.sort_values('external_id').drop_duplicates(k)
 report(s1[s1.eligible>=10],k)
z=pr[pr.project=='SRP186994'].sort_values('external_id')
v1=z.delta.values
diff=lambda t:np.mean(v1[list(t)])-np.mean(v1[list(set(range(6))-set(t))])
diffs=np.array([diff(t) for t in combinations(range(6),3)])
print('rbfox',v1,diff(range(3,6)),(abs(diffs)>=abs(diffs[-1])-1e-8).sum())
print(prim[prim.delta<=0][['project','external_id','delta','Dn','Cn']].to_string(index=False))
save(pd.DataFrame(stats,columns='analysis eligible_runs eligible_projects projects runs positive_projects positive_runs ties low q25 med q75 high'.split()),'summary')
print(pd.read_table(b/'summary.tsv').round(2).to_string(index=False))

"""Estimate common odds ratios and central exact intervals within untreated single-cell libraries."""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.special import softmax
from scipy.stats import hypergeom

ROOT = Path(__file__).resolve().parent


def conditional(counts):
    null = np.array([1.0])
    offset = observed = informative = 0
    for a, b, c, d in counts:
        if min(a + b, c + d, a + c, b + d) == 0:
            continue
        total, row, column = a + b + c + d, a + b, a + c
        lo, hi = max(0, row + column - total), min(row, column)
        marginal = hypergeom.pmf(np.arange(lo, hi + 1), total, column, row)
        null = np.convolve(null, marginal)
        offset += lo
        observed += a
        informative += 1
    assert np.isclose(null.sum(), 1)
    index = np.arange(len(null))
    z = observed - offset
    def weights(log_odds):
        return softmax(np.log(null) + index * log_odds)
    def solve(func):
        return np.exp(brentq(func, -25, 25))
    if z==len(null)-1:return informative,np.inf,solve(lambda v: weights(v)[z:].sum() - .025),np.inf
    return (informative, solve(lambda v: weights(v) @ index - z),
            solve(lambda v: weights(v)[z:].sum() - .025),
            solve(lambda v: weights(v)[:z + 1].sum() - .025))



q=pd.read_table(b/'direct.tsv');q['project']=q.external_id.str[:6]
q['D_042']=q.get('D_042',0)
rows=[]
for k in 'DC':
 q[k+'f']=q[k+'2']+q[k]
 q[k+'p']=q[k+'_042']+q[k+'_045']
for (proj,h),j in q.groupby(['project','anchor']):
 arr=j[['Df','Dp','Cf','Cp']].to_numpy(dtype=int)
 rows.append([proj,h,*arr.sum(0),*conditional(arr)])
print(rows)
save(pd.DataFrame(rows,columns='prefix anchor Df Dp Cf Cp informative odds low high'.split()),'direct_summary')
