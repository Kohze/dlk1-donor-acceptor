from select_panel import *
import requests,concurrent.futures as cf,time
base='https://recount-opendata.s3.amazonaws.com/recount3/release/mouse/data_sources/sra'
def fetch(p):
 folder=cache/p
 folder.mkdir(exist_ok=True)
 for k in ['ID','RR','MM']:
    f=folder/(k+'.gz')
    if f.exists():continue
    url=f'{base}/junctions/{p[-2:]}/{p}/sra.junctions.{p}.ALL.{k}.gz'
    for attempt in range(3):
        try:
            r=requests.get(url,timeout=(8,38))
            r.raise_for_status()
            assert r.content[:2]==b'\x1f\x8b' and len(r.content)==int(r.headers.get('Content-Length',len(r.content)))
            temp=folder/(k+'.part')
            temp.write_bytes(r.content)
            temp.rename(f)
            break
        except Exception as exc:
            if attempt==2:
                print(p,k,str(exc)[:96],flush=True)
                return
            time.sleep(2)
with cf.ThreadPoolExecutor(7) as pool:
 for i,_ in enumerate(pool.map(fetch,v.sort_values('order').project),1):
    if i%20==0:print(i,flush=True)

