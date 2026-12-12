from pathlib import Path
import pandas as pd,numpy as np,hashlib, re, gzip, sys
b=Path(__file__).resolve().parent
cache=b.parents[1]/'analysis_cache/dlk1_panel'
cache.mkdir(exist_ok=True)
m=pd.read_table(b.parents[1]/'analysis_cache/mouse_recount_projects.tsv.gz')
v=pd.read_table(b/'titles.tsv',usecols=['project','organism','study_title'])
v=v[v.project.isin(m.project)&(v.organism=='mouse')].drop_duplicates('project').copy()
v['n']=v.project.map(m.project.value_counts())
pats={'fat':r'3t3[- ]?l1|adipogenesis|adipogenic|pre[- ]?adipocyt','endocrine':r'pituitary|adrenal','muscle':r'myoblast|myogenesi|C2C12','placenta':r'placent|trophoblast','imprint':r'imprint|dlk1|meg3','rbp':r'\b(?:qki|quaking|ptbp[12]?|rbfox[123]?|mbnl[123]?|srsf[0-9]+|celf[0-9]+|hnrnpu|hnrnpa1|esrp[12]|rbm4|rbm20|nova[12])\b'}
prev=set('ERP005781 SRP045772 SRP066991 SRP078506 SRP090166 SRP100871 SRP102079 SRP140900 SRP041765 SRP218010 SRP029602 ERP108893 SRP145005 SRP237958 SRP041249'.split())
for f in (b.parents[1]/'output/manuscripts/DLK1/Dlk1_donor_acceptor_print').glob('*.tsv'):
 t=pd.read_table(f)
 for c in set(t.columns)&{'external_id','run','run_accession','Run'}:prev.update(m[m.external_id.isin(t[c])].project)
prev.update(m[m.external_id.str.startswith(('SRR14477','SRR335929'))].project)
v=v[~v.project.isin(prev)&v.n.between(3,60)].copy()
v['theme']=''
for k,pat in pats.items():v.loc[(v.theme=='')&v.study_title.str.contains(pat,case=False,na=False),'theme']=k
v=v[v.theme!=''].copy()
v['order']=v.project.map(lambda x:hashlib.sha256(('DLK1-'+x).encode()).hexdigest())
v=v.sort_values(['theme','order'])
v.to_csv(b/'selection.tsv',index=False,sep='\t')
(b/'excluded_projects.txt').write_text('\n'.join(sorted(prev)),encoding='utf-8')

