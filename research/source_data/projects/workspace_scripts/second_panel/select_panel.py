from pathlib import Path
import pandas as pd,hashlib
b=Path(__file__).resolve().parent
cache=b.parents[1]/'analysis_cache/dlk1_panel'
old=b.parent/'dlk1_extensions'
m=pd.read_table(b.parents[1]/'analysis_cache/mouse_recount_projects.tsv.gz')
v=pd.read_table(old/'titles.tsv',usecols=['project','organism','study_title'])
v=v[v.project.isin(m.project)&(v.organism=='mouse')].drop_duplicates('project').copy()
v['n']=v.project.map(m.project.value_counts())
exclude=set((old/'excluded_projects.txt').read_text().split())|set(pd.read_table(old/'selection.tsv').project)
assert len(exclude)==250
v=v[~v.project.isin(exclude)&v.n.between(3,60)].copy()
v['order']=v.project.map(lambda x:hashlib.sha256(('DLK1-replication-20261212|'+x).encode()).hexdigest())
v=v.sort_values('order')
v['theme']='validation'
v.to_csv(b/'frame.tsv',sep='\t',index=False)
print(len(v))
v=v.head(384)
v.to_csv(b/'selection.tsv',sep='\t',index=False)
print(len(v),v.n.sum())
