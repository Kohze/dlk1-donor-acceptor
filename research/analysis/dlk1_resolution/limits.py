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

from scipy.optimize import linprog
from scipy.stats import fisher_exact
from scipy.stats.contingency import odds_ratio
j=pd.read_table(A/'source_data/annotated.tsv')
x=j[(j.project=='SRP043271')&j.sample_title.str.contains('in vitro Ctx d(?:12|21) (?:BJ1|JB6)',na=False)].copy()
x['cross']=x.sample_title.str.extract('(BJ1|JB6)');x['day']=x.sample_title.str.extract('d(12|21)').astype(int)
x['effect']=100*((x.Cf+x.Df)/(x.Cn+x.Dn)-x.Cf/x.Cn)
save(x,'cross_runs')
out=[]
for (cross,day),zz in x.groupby(['cross','day']):
 a1,b1,c1,d1=zz[['Df','Dp','Cf','Cp']].sum()
 tab=[[a1,b1],[c1,d1]]
 ci=odds_ratio(tab).confidence_interval()
 diff=100*(a1/(a1+b1)-c1/(c1+d1))
 out.append([cross,day,len(zz),a1,b1,c1,d1,diff,diff*(a1+b1)/(a1+b1+c1+d1),ci.low,ci.high])
q=pd.DataFrame(out,columns="cross day runs Dfar Dprox Cfar Cprox delta weighted lower upper".split())
print(q.round(2));save(q,'cross')
assert len(x)==8
y=pd.read_table(o/'contribution_runs.tsv')
y['IP']=y.sample_title.str.contains('m6a',na=False,case=False)
print(y[y.project=='SRP033778'].groupby('IP').effect.agg(['size','median']))
print(y[~y.IP].groupby('project').effect.median().agg(['size','median']))
