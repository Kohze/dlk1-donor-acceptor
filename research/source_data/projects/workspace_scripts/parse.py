from pathlib import Path
import pandas as pd,numpy as np,re,hashlib,concurrent.futures as cf
from isal import igzip
b=Path(__file__).resolve().parent
cache=b.parents[1]/'analysis_cache/dlk1_panel'
targets={(start,109460000+end):donor+label for donor,start in [('D',109459833),('C',109459893)] for end,label in zip([42,45,111,117],['_042','_045','','2'])}
targets.update({(109458216,109459606):'up4',(109455624,109458073):'up3',(109459893,109460195):'C_195'})
def extract(proj):
    folder=cache/proj
    if not (folder/'MM.gz').exists():return None
    ids=pd.read_table(folder/'ID.gz')
    assert ids.rail_id.is_unique
    for lab in targets.values():ids[lab]=0
    data=igzip.decompress((folder/'RR.gz').read_bytes())
    locs={}
    for hit in re.finditer(rb'(?m)^chr12\t(109459833|109459893|109458216|109455624)\t(\d+)\t\d+\t\+\t',data):
        key=tuple(map(int,hit.groups()))
        if key in targets:
            pos=data.count(b'\n',0,hit.start())
            assert targets[key] not in locs.values()
            locs[pos]=targets[key]
    nr=data.count(b'\n')-1
    del data
    data=igzip.decompress((folder/'MM.gz').read_bytes())
    dims=data.split(b'\n',3)[2].split()
    assert int(dims[0])==nr and int(dims[1])==len(ids) and data.count(b'\n')-3==int(dims[2]),proj
    if locs:
        expr=rb'(?m)^('+b'|'.join(str(i).encode() for i in locs)+rb')\t(\d+)\t(\d+)\r?$'
        for r,c,n in re.findall(expr,data):
            k=locs[int(r)]
            assert ids.at[int(c)-1,k]==0
            ids.at[int(c)-1,k]=int(n)
    ids['project']=proj
    return ids
if __name__=='__main__':
    v=pd.read_table(b/'selection.tsv')
    m=pd.read_table(b.parents[1]/'analysis_cache/mouse_recount_projects.tsv.gz')
    with cf.ThreadPoolExecutor(4) as pool:
        out=pd.concat(pool.map(extract,v.project),ignore_index=True)
    t=out.merge(m[['rail_id','project','external_id']],on=['project','rail_id'],validate='one_to_one')
    assert len(t)==len(out)
    print(len(v),len(out),t.project.nunique(),v.n.sum())
    t.to_csv(b/'counts.tsv',index=False,sep='\t')
    for threshold in [5,10,20]:
        x=t.copy()
        for donor in 'DC':
            x[donor+'n']=x[donor]+x[donor+'2']+x[donor+'_042']+x[donor+'_045']
            x[donor+'f']=(x[donor]+x[donor+'2'])/x[donor+'n']
        x=x[(x.Dn>=threshold)&(x.Cn>=threshold)].copy()
        x['contrast']=100*(x.Df-x.Cf)
        z=x.groupby('project').contrast.agg(['size','median'])
        print(threshold,len(x),len(z),len(z.query('size>=3')))
        if threshold==10:print(z.query('size>=3').join(v.set_index('project').theme).round(2).to_string()[:1580])

