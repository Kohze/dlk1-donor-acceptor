"""Recount all unselected wild-type whole fetal liver reads from GSE142226."""
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import shutil
import time
import os
from pathlib import Path
import pandas as pd
import requests
from independent_cells import PATTERN, ROOT, ROUTES

CACHE = ROOT.parents[2] / "analysis_cache" / "GSE142226"


def acquire(row, cache=CACHE):
    dest = cache / (row.run_accession + ".fastq.gz")
    if dest.exists() and dest.stat().st_size == int(row.fastq_bytes):
        with dest.open("rb") as f:
            assert hashlib.file_digest(f,"md5").hexdigest() == row.fastq_md5
        return dest
    partial = dest.with_suffix(".partial")
    size=int(row.fastq_bytes)
    offset=partial.stat().st_size if partial.exists() else 0
    if size-offset > 96*2**20:
        width=32*2**20
        starts=list(range(offset,size,width))
        def segment(start):
            end=min(size,start+width)-1
            piece=cache/f"{row.run_accession}.{start}-{end}.range"
            if piece.exists() and piece.stat().st_size==end-start+1:
                return piece
            for attempt in range(5):
                try:
                    response=requests.get("https://"+row.fastq_ftp,
                                          headers={"Range":f"bytes={start}-{end}"},timeout=(12,75))
                    response.raise_for_status()
                    assert response.status_code==206
                    assert response.headers["Content-Range"]==f"bytes {start}-{end}/{size}"
                    assert len(response.content)==end-start+1
                    piece.write_bytes(response.content)
                    return piece
                except requests.RequestException:
                    if attempt==4:
                        raise
                    time.sleep(2**attempt)
        with ThreadPoolExecutor(4) as pool:
            parts=list(pool.map(segment,starts))
        with partial.open("ab") as out:
            assert out.tell()==offset
            for part in parts:
                with part.open("rb") as source:
                    shutil.copyfileobj(source,out,2**20)
        with partial.open("rb") as source:
            assert hashlib.file_digest(source,"md5").hexdigest()==row.fastq_md5
        os.replace(partial,dest)
        for part in parts:
            part.unlink()
        return dest
    for attempt in range(6):
        try:
            offset = partial.stat().st_size if partial.exists() else 0
            if offset < int(row.fastq_bytes):
                with requests.get("https://"+row.fastq_ftp, stream=True,
                                  headers={"Range":f"bytes={offset}-"}, timeout=(15,90)) as response:
                    response.raise_for_status()
                    if response.status_code == 206:
                        assert response.headers["Content-Range"].startswith(f"bytes {offset}-")
                    mode = "ab" if response.status_code == 206 else "wb"
                    with partial.open(mode) as f:
                        for block in response.iter_content(2**20):
                            f.write(block)
            assert partial.stat().st_size == int(row.fastq_bytes)
            with partial.open("rb") as f:
                assert hashlib.file_digest(f,"md5").hexdigest() == row.fastq_md5
            os.replace(partial,dest)
            return dest
        except (requests.RequestException,OSError):
            if attempt==5:
                raise
            time.sleep(2**attempt)


def count(row):
    src = acquire(row)
    completed=CACHE/(row.run_accession+".tsv")
    if completed.exists():
        prior=pd.read_table(completed).iloc[0].to_dict()
        assert prior["run"]==row.run_accession and prior["reads"]>0
        return prior
    counts = dict.fromkeys(ROUTES.values(),0)
    n = 0
    with gzip.open(src,"rb") as reads:
        while True:
            lines = reads.readlines(4*2**20)
            if not lines:
                break
            while len(lines)%4:
                extra=reads.readline()
                assert extra
                lines.append(extra)
            n += len(lines)//4
            sequences = b"".join(lines[1::4])
            if PATTERN.search(sequences):
                for i in range(1,len(lines),4):
                    seq=lines[i];quality=lines[i+2]
                    hits={ROUTES[m[0]] for m in PATTERN.finditer(seq)
                          if min(quality[m.start():m.end()])>=53}
                    if len(hits)==1:
                        counts[hits.pop()]+=1
    result=dict(run=row.run_accession,title=row.sample_title,reads=n,**counts)
    pd.DataFrame([result]).to_csv(CACHE/(row.run_accession+".tsv"),sep="\t",index=False)
    print(row.run_accession,n,counts,flush=True)
    return result


if __name__=="__main__":
    CACHE.mkdir(parents=True,exist_ok=True)
    manifest=pd.read_table(ROOT/"SRP237958_manifest.tsv")
    selected=manifest[manifest.sample_title.str.fullmatch(r"fetal liver wt-\d+")].sort_values("sample_title")
    assert len(selected)==6 and not selected.fastq_ftp.str.contains(";").any()
    with ThreadPoolExecutor(6) as pool:
        results=list(pool.map(count,selected.itertuples()))
    pd.DataFrame(results).to_csv(ROOT/"independent_bulk_junctions.tsv",sep="\t",index=False)
