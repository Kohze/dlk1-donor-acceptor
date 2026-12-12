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

import requests, gzip, concurrent.futures as cf
def read_geo(tag):
 n='GSE58523_'+(tag+'_allele-specific_sense_read_bases_by_gene_withoutContamination.txt.gz' if tag!='readme' else 'readme.txt')
 path=ac/n
 if not path.exists():
  r=requests.get('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE58nnn/GSE58523/suppl/'+n,timeout=45)
  r.raise_for_status();path.write_bytes(r.content)
 if tag=='readme':
  print(path.read_text(encoding='latin-1')[:700]);return
 with gzip.open(path,'rt',encoding='latin-1') as h:
  head=h.readline();print(tag,head[:420])
  for x in h:
   if re.search(r'\bDlk1\b|ENSMUSG00000040856',x):print(tag,x[:400])
with cf.ThreadPoolExecutor(5) as pool:list(pool.map(read_geo,['J12','J21','readme','E13.5','P0','J0']))

