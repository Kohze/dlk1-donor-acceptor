"""Compare cited DOI titles with Crossref metadata and retain the audit table."""
from difflib import SequenceMatcher
from pathlib import Path
import html
import re
import unicodedata
import requests
import pandas as pd
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

root = Path(__file__).resolve().parent
def normalized(title):
    plain = html.unescape(re.sub(r"<[^>]+>", "", title)).lower()
    return re.sub("[^a-z0-9]", "", unicodedata.normalize("NFKD", plain))

def lookup(records, session):
    params = {"filter": ",".join("doi:"+doi for _,doi,_ in records),
              "select":"DOI,title", "rows":len(records)}
    response = session.get("https://api.crossref.org/works", params=params, timeout=30)
    response.raise_for_status()
    titles = {r["DOI"].lower():r["title"][0] for r in response.json()["message"]["items"]}
    for key, doi, title in records:
        registered = titles[doi.lower()]
        yield key, doi, title, registered, SequenceMatcher(None, normalized(title), normalized(registered)).ratio()

if __name__ == "__main__":
    tex = (root/"article.tex").read_text("utf8")
    for section in re.findall(r"\\input\{(.*?)\}",tex):
        tex += (root/(section+".tex")).read_text("utf-8-sig")
    keys = {k for group in re.findall(r"\\cite\{(.*?)\}",tex) for k in group.split(",")}
    records = []
    for entry in re.split(r"(?m)^[ \t]*@",(root/"references.bib").read_text("utf8"))[1:]:
        key = entry.split("{",1)[1].split(",",1)[0]
        if key not in keys or key=="grcm38p2report":
            continue
        doi = re.search(r'doi\s*=\s*\{(.*?)\}',entry,re.I)[1]
        title = re.search(r'title\s*=\s*\{+([^\n]*?)\}+\s*,',entry,re.I)[1].rstrip("}, ")
        records.append((key,doi,title))
    records.sort(key=lambda item: item[1])
    retry = Retry(total=4, backoff_factor=2, status_forcelist=(429, 502, 503, 504))
    with requests.Session() as session:
        session.mount("https://", HTTPAdapter(max_retries=retry))
        checked = [row for i in range(0, len(records), 10)
                   for row in lookup(records[i:i+10], session)]
    result = pd.DataFrame(checked,columns=["key","doi","cited_title","registered_title","similarity"])
    assert len(result)==len(keys)-1 and result.doi.str.lower().is_unique
    result.to_csv(root/"reference_title_audit.tsv",sep="\t",index=False)
    assert result.similarity.min() > .99
    print(len(result),"unique registered DOI titles verified")
