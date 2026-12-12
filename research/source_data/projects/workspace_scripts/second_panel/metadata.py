from pathlib import Path
import pandas as pd,numpy as np,requests,concurrent.futures as cf
b=Path(__file__).resolve().parent
cache=b.parents[1]/'analysis_cache/dlk1_panel'
base='https://recount-opendata.s3.amazonaws.com/recount3/release/mouse/data_sources/sra'
x=pd.read_table(b/'counts.tsv')
def fetch(p):
 folder=cache/p
 f=folder/'MD.gz'
 if not f.exists():
    r=requests.get(f'{base}/metadata/{p[-2:]}/{p}/sra.sra.{p}.MD.gz',timeout=35)
    r.raise_for_status()
    f.write_bytes(r.content)
 df=pd.read_table(f,usecols=lambda s:s in ['rail_id','external_id','experiment_title','experiment_acc','sample_acc','study_title','library_strategy','library_layout','library_selection','sample_title','sample_name','sample_description','read_length','library_source','center_name'])
 return df
with cf.ThreadPoolExecutor(5) as pool:
 d=pd.concat(pool.map(fetch,x.project.unique()))
out=x[['rail_id','external_id','project']].merge(d,on=['rail_id','external_id'],validate='one_to_one',how='left')
out.to_csv(b/'metadata.tsv',sep='\t',index=False)
print(out.shape,out.isna().sum())
