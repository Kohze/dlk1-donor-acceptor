"""Recount all six bulk FASTQs with two independently specificity-screened anchor lengths."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import gzip
import pandas as pd
from ahocorasick_rs import BytesAhoCorasick
from independent_cells import ROOT, ROUTES
try:
    from isal import igzip as fastgzip
except ImportError:
    fastgzip=gzip

cache=ROOT.parents[2]/"analysis_cache"/"GSE142226"
dictionary={word[20-n:20+n]:(n,route) for n in [12,20] for word,route in ROUTES.items()}
assert len(dictionary)==32
words=list(dictionary)
matcher=BytesAhoCorasick(words)
specificity=pd.read_table(ROOT/"source_data/fetal_embryo_donor_geometry_specificity.tsv")
for n in [12,20]:
    checked=specificity[(specificity.genes=="Dlk1")&(specificity.anchor==n)]
    assert len(checked)==8 and (checked.genomic==0).all() and set(checked.rna_genes.dropna())<= {"Dlk1"}

def scan(path):
    results={n:dict.fromkeys(ROUTES.values(),0) for n in [12,20]}
    total=0
    with fastgzip.open(path,"rb") as f:
        while True:
            lines=f.readlines(2**20)
            if not lines:
                break
            while len(lines)%4:
                extra=f.readline()
                assert extra
                lines.append(extra)
            total+=len(lines)//4
            seq=b"".join(lines[1::4])
            votes={}
            for idx,start,stop in matcher.find_matches_as_indexes(seq,overlapping=True):
                read=seq.count(b"\n",0,start)
                pos=start-seq.rfind(b"\n",0,start)-1
                n,route=dictionary[words[idx]]
                assert lines[4*read+1][pos:pos+2*n]==words[idx]
                if min(lines[4*read+3][pos:pos+2*n])>=53:
                    votes.setdefault((read,n),set()).add(route)
            for (_,n),routes in votes.items():
                if len(routes)==1:
                    results[n][routes.pop()]+=1
    rows=[dict(run=path.name.split(".")[0],anchor=n,reads=total,**counts) for n,counts in results.items()]
    print(rows[0],flush=True)
    return rows

if __name__=="__main__":
    files=sorted(cache.glob("SRR*.fastq.gz"))
    assert len(files)==6
    with ThreadPoolExecutor(4) as pool:
        out=pd.DataFrame([r for result in pool.map(scan,files) for r in result])
    out.to_csv(ROOT/"bulk_anchor_sensitivity.tsv",sep="\t",index=False)
