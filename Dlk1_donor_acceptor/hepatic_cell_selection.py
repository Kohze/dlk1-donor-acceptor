"""Choose four cells per fetal preparation by hepatic marker expression, blind to Dlk1."""
import csv
import gzip
import math
import tarfile
from pathlib import Path

import pandas as pd
import requests

root = Path(__file__).resolve().parent
cache = root.parents[2] / "analysis_cache" / "GSE87795"
cache.mkdir(parents=True,exist_ok=True)
base="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE87nnn/GSE87795"
for name,path in [("matrix.gz","matrix/GSE87795_series_matrix.txt.gz"),
                  ("expression.tar","suppl/GSE87795_RAW.tar")]:
    dest=cache/name
    if not dest.exists():
        temp=dest.with_suffix(".tmp")
        with requests.get(base+"/"+path,stream=True,timeout=80) as response:
            response.raise_for_status()
            with temp.open("wb") as file:
                for block in response.iter_content(2**20):
                    file.write(block)
        if name=="expression.tar":
            assert temp.stat().st_size==281866240
        temp.replace(dest)
with gzip.open(cache / "matrix.gz", "rt") as matrix:
    rows = {r[0]:r[1:] for r in csv.reader(matrix, delimiter="\t")
            if r and r[0] in ("!Sample_geo_accession","!Sample_title")}
samples = pd.DataFrame(dict(gsm=rows["!Sample_geo_accession"], sample_title=rows["!Sample_title"]))
markers = []
with tarfile.open(cache / "expression.tar") as archive:
    for member in archive:
        if not member.name.endswith("genes.fpkm_tracking.gz") or "ercc" in member.name:
            continue
        expr = {}
        with gzip.open(archive.extractfile(member), "rb") as table:
            for line in table:
                if line.startswith((b"Alb\t",b"Afp\t",b"Dlk1\t")):
                    fields = line.split(b"\t")
                    symbol=fields[0].decode()
                    assert symbol not in expr
                    expr[symbol] = float(fields[9])
        assert set(expr) == {"Alb", "Afp", "Dlk1"}
        markers.append(dict(gsm=member.name.split("_")[0], **expr))
manifest = pd.read_table(root / "GSE87795_fastq.tsv")
samples = samples.merge(pd.DataFrame(markers), validate="one_to_one").merge(
    manifest,on="sample_title",validate="one_to_one")
assert len(samples) == 507
samples = samples[samples.sample_title.str.startswith("E")].copy()
samples["preparation"] = samples.sample_title.str.split(", single cells").str[0]
samples["hepatic_score"] = samples.Alb.map(math.log1p) + samples.Afp.map(math.log1p)
samples = samples.sort_values(["preparation","hepatic_score","gsm"], ascending=[True,False,True])
samples["selected"] = samples.groupby("preparation").cumcount() < 4
assert samples.selected.sum() == 40
samples.to_csv(root / "hepatic_cell_selection.tsv", sep="\t",index=False)

samples.rename(columns={'Dlk1':'Dlk1_FPKM'})[['gsm','sample_title','Dlk1_FPKM','selected']].to_csv(root/'independent_gene_expression.tsv',sep='\t',index=False)
