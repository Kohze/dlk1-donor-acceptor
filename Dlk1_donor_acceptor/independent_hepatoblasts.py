"""Extract the eight frozen mm10 junctions for the two SRP145005 hepatoblast runs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import gzip
import pandas as pd
import requests

root=Path(__file__).resolve().parent
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("--atlas",action="store_true",help="All seven prenatal whole-liver libraries from GSE132034.")
atlas=parser.parse_args().atlas
study="SRP200024" if atlas else "SRP145005"
cache=root.parents[2]/"analysis_cache"/study
cache.mkdir(exist_ok=True)
base="https://recount-opendata.s3.amazonaws.com/recount3/release/mouse/data_sources/sra"
urls={e:f"{base}/junctions/{study[-2:]}/{study}/sra.junctions.{study}.ALL.{e}.gz" for e in ["RR","ID","MM"]}
urls["MD"]=f"{base}/metadata/{study[-2:]}/{study}/sra.sra.{study}.MD.gz"
def fetch(item):
    key,url=item
    dest=cache/(key+".gz")
    if not dest.exists():
        response=requests.get(url,timeout=80);response.raise_for_status()
        temp=dest.with_suffix(".partial");temp.write_bytes(response.content);temp.replace(dest)
with ThreadPoolExecutor(4) as pool:list(pool.map(fetch,urls.items()))
rr=pd.read_table(cache/"RR.gz",usecols=["chromosome","strand","start","end"])
ids=pd.read_table(cache/"ID.gz")
ids["col"]=range(1,len(ids)+1)
md=pd.read_table(cache/"MD.gz",usecols=["rail_id","external_id","experiment_title","sample_acc"])
ids=ids.merge(md,on="rail_id",validate="one_to_one")
if atlas:
    selected=ids[ids.experiment_title.str.contains("Mouse-liver-development-E",regex=False)].copy()
    assert len(selected)==7
else:
    selected=ids[ids.external_id.isin(["SRR7135017","SRR7135018"])].copy()
    assert len(selected)==2
routes={}
for left,donor in [(109459833,"D"),(109459893,"C")]:
    for right,suffix in [(109460042,"_042"),(109460045,"_045"),(109460111,""),(109460117,"2")]:
        route=donor+suffix
        selected[route]=0
        matched=rr.index[(rr.chromosome=="chr12")&(rr.strand=="+")&(rr.start==left)&(rr.end==right)]
        assert len(matched)<=1
        if len(matched):routes[matched[0]+1]=route
with gzip.open(cache/"MM.gz","rt") as matrix:
    nr,nc,entries=map(int,next(l for l in matrix if not l.startswith("%")).split())
    assert (nr,nc)==(len(rr),len(ids))
    seen=0
    for chunk in pd.read_csv(matrix,sep=r"\s+",names=["row","col","count"],chunksize=400000):
        seen+=len(chunk)
        for r in chunk[chunk.row.isin(routes)&chunk.col.isin(selected.col)].itertuples():
            selected.loc[selected.col==r.col,routes[r.row]]+=r.count
    assert entries==seen
selected.to_csv(root/("independent_atlas_junctions.tsv" if atlas else "independent_hepatoblast_junctions.tsv"),sep="\t",index=False)
print(selected.to_string(index=False))
