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

from scipy.stats.contingency import odds_ratio
from itertools import product
y=pd.read_table(A/'source_data/panel_runs.tsv').query('endpoint=="pair"').copy()
mt=pd.concat([pd.read_table(A/('source_data/'+x+'metadata.tsv'))for x in ['','validation_']])
y=y.merge(mt[['external_id','sample_title','library_selection','study_title']],on='external_id',how='left',validate='1:1')
y['effect']=100*((y.Cf+y.Df)/(y.Cn+y.Dn)-y.Cf/y.Cn)
save(y,'contribution_runs')
out=[]
for (panel,pr),g in y.groupby(['panel','project']):
 def pooled(t):return 100*((t.Cf.sum()+t.Df.sum())/(t.Cn.sum()+t.Dn.sum())-t.Cf.sum()/t.Cn.sum())
 u=[g.drop(ix).effect.median()for ix in g.index]
 out.append([panel,pr,len(g),g.sample_acc.nunique(),g.effect.median(),g.effect.min(),g.effect.max(),(g.effect>2).sum(),min(u),max(u),pooled(g),g.study_title.iloc[0]])
p=pd.DataFrame(out,columns='panel project runs samples median low high over2 looLo looHi pooled description'.split())
assert len(p)==39
print(p.nlargest(5,'median').iloc[:,:-1].round(3).to_string(index=False))
print(p.groupby('panel')[['median','pooled']].median())
save(p,'contribution_project')

