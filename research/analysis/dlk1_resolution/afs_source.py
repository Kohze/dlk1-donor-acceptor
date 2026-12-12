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

import requests, concurrent.futures as cf, zipfile,io
f1="41467_2026_77129_MOESM4_ESM.xlsx"
urls=['https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fs41467-026-77129-4/MediaObjects/'+f1,'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13538571/supplementaryFiles','https://pmc.ncbi.nlm.nih.gov/articles/instance/13538571/bin/'+f1,'https://pmc-oa-opendata.s3.amazonaws.com/PMC13538571.1/'+f1]
def fn(url):
 try:
  r=requests.get(url,timeout=35)
  print(url[:32],r.status_code,len(r.content),r.content[:8],flush=True)
  if r.content[:2]!=b'PK':return
  z=zipfile.ZipFile(io.BytesIO(r.content))
  if 'xl/workbook.xml' in z.namelist():return r.content
  return z.read(next(t for t in z.namelist() if t.endswith(f1)))
 except Exception as e: print(str(e)[:90])
if not (ac/f1).exists():
 with cf.ThreadPoolExecutor(4)as pool:
  for f2 in cf.as_completed([pool.submit(fn,url) for url in urls]):
   if f2.result():(ac/f1).write_bytes(f2.result());print(hashlib.sha256(f2.result()).hexdigest())
print(pd.ExcelFile(ac/f1).sheet_names)

