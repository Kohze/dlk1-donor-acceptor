"""Reclassify archived embryonic liver CLS read alignments at all eight exact gaps."""
from pathlib import Path
import re
import pandas as pd
from independent_cells import ROUTES

root = Path(__file__).resolve().parent
reads = pd.read_table(root/"source_data/fetal_liver_cls_reads.tsv.gz")
gaps = {(donor, end):prefix + suffix
        for donor,prefix in [(109459832,"D"),(109459892,"C")]
        for end,suffix in [(109460042,"_042"),(109460045,"_045"),(109460111,""),(109460117,"2")]}
out = []
for r in reads.itertuples():
    pos = r.start
    hits = []
    for length, op in re.findall(r"(\d+)([MIDNSHP=X])", r.cigar):
        length = int(length)
        if op == "N" and (pos,pos+length) in gaps:
            hits.append(gaps[pos,pos+length])
        if op in "MDN=X":
            pos += length
    assert pos == r.end and len(hits) <= 1
    seqhits = {route for word,route in ROUTES.items() if word in r.sequence.encode()}
    if hits:
        out.append(dict(read=r.read,capture=r.capture,platform=r.platform,route=hits[0],
                        sequence_confirmed=seqhits==set(hits)))
table = pd.DataFrame(out)
assert not table.duplicated(["read","capture","platform"]).any()
table.to_csv(root/"long_read_routes.tsv",sep="\t",index=False)
print(table.groupby(["capture","platform","route"]).sequence_confirmed.agg(["size","sum"]))
