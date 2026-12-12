"""Screen both complete FASTQs in the most Dlk1-expressing cell per fetal preparation."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from types import SimpleNamespace
import gzip
import pandas as pd
from independent_bulk import acquire
from independent_cells import ROOT, ROUTES

try:
    from isal import igzip as fastgzip
except ImportError:
    fastgzip=gzip
from ahocorasick_rs import BytesAhoCorasick

cache=ROOT.parents[2]/"analysis_cache"/"GSE87795"/"complete"
cache.mkdir(parents=True,exist_ok=True)
words=list(ROUTES)
matcher=BytesAhoCorasick(words)
manifest=pd.read_table(ROOT/"hepatic_cell_selection.tsv")
selected=manifest.sort_values(["preparation","Dlk1","gsm"],ascending=[True,False,True]).groupby("preparation").head(1)
assert len(selected)==10
selected.to_csv(ROOT/"full_depth_cell_selection.tsv",sep="\t",index=False)

def scan(job):
    row,mate=job
    tag=f"{row.run_accession}_{mate+1}"
    raw=SimpleNamespace(run_accession=tag,fastq_bytes=row.fastq_bytes.split(";")[mate],
                        fastq_ftp=row.fastq_ftp.split(";")[mate],fastq_md5=row.fastq_md5.split(";")[mate])
    dest=acquire(raw,cache)
    hits_file=cache/(tag+".hits.tsv")
    totals_file=cache/(tag+".reads")
    if hits_file.exists() and totals_file.exists():
        return int(totals_file.read_text()),pd.read_table(hits_file)
    observations=[]
    n=0
    with fastgzip.open(dest,"rb") as reads:
        while True:
            lines=reads.readlines(2**20)
            if not lines:
                break
            while len(lines)%4:
                extra=reads.readline()
                assert extra
                lines.append(extra)
            assert lines[0].startswith(b"@") and lines[-2].startswith(b"+")
            seq=b"".join(lines[1::4])
            for idx,start,stop in matcher.find_matches_as_indexes(seq,overlapping=True):
                number=seq.count(b"\n",0,start)
                pos=start-(seq.rfind(b"\n",0,start)+1)
                word=words[idx]
                assert lines[4*number+1][pos:pos+len(word)]==word
                quality=lines[4*number+3][pos:pos+len(word)]
                if min(quality)>=53:
                    fragment=lines[4*number].split()[0][1:].decode()
                    observations.append((row.run_accession,mate+1,fragment,ROUTES[word]))
            n+=len(lines)//4
    hits=pd.DataFrame(observations,columns=["run","mate","fragment","route"])
    hits.to_csv(hits_file,sep="\t",index=False)
    totals_file.write_text(str(n))
    print(tag,n,len(hits),flush=True)
    return n,hits

if __name__=="__main__":
    jobs=[(r,i) for r in selected.itertuples() for i in [0,1]]
    with ThreadPoolExecutor(8) as pool:
        results=list(pool.map(scan,jobs))
    hits=pd.concat([h for _,h in results],ignore_index=True)
    hits.to_csv(ROOT/"full_depth_cell_read_hits.tsv",sep="\t",index=False)
    totals=[]
    for i,r in enumerate(selected.itertuples()):
        n1,n2=results[2*i][0],results[2*i+1][0]
        assert n1==n2
        per=hits[hits.run==r.run_accession].groupby("fragment").route.unique()
        counts=dict.fromkeys(ROUTES.values(),0)
        multi=0
        for routes in per:
            if len(routes)==1:
                counts[routes[0]]+=1
            else:
                multi+=1
        totals.append(dict(run=r.run_accession,gsm=r.gsm,preparation=r.preparation,
                           fragments=n1,conflicting_fragments=multi,**counts))
    pd.DataFrame(totals).to_csv(ROOT/"full_depth_cell_junctions.tsv",sep="\t",index=False)
