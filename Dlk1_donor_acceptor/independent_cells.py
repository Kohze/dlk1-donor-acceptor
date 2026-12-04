"""Screen the first 32,768 complete mate-1 reads per embryonic GSE87795 cell."""
from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip
import io
import os
from pathlib import Path
import re
import argparse
import time

import pandas as pd
import requests
from urllib3.exceptions import HTTPError

ROOT = Path(__file__).resolve().parent
CACHE = ROOT.parents[2] / "analysis_cache" / "GSE87795" / "screen"
READS = 32768
SPAN = 20
START = 109459790
REF = (ROOT / "mm10_chr12_109459790_109460160.txt").read_text().strip().encode()
ROUTES = {}
for donor, left in [("D", 109459832), ("C", 109459892)]:
    for suffix, right in [("_042", 109460042), ("_045", 109460045),
                          ("", 109460111), ("2", 109460117)]:
        word = REF[left-START-SPAN:left-START] + REF[right-START:right-START+SPAN]
        assert len(word) == 2*SPAN
        ROUTES[word] = ROUTES[word.translate(bytes.maketrans(b"ACGT", b"TGCA"))[::-1]] = donor + suffix
assert len(ROUTES) == 16
PATTERN = re.compile(b"|".join(ROUTES))


def screen(row):
    dest = CACHE / (row.run_accession + ".tsv")
    if dest.exists():
        return dest
    counts = dict.fromkeys(ROUTES.values(), 0)
    ftp = row.fastq_ftp.split(";")[0]
    assert ftp.endswith("_1.fastq.gz")
    for attempt in range(4):
        try:
            with requests.get("https://" + ftp, stream=True, timeout=(15, 60)) as response:
                response.raise_for_status()
                with gzip.GzipFile(fileobj=response.raw) as gz, io.BufferedReader(gz) as reads:
                    n = 0
                    for _ in range(READS):
                        header = reads.readline()
                        if not header:
                            break
                        seq, plus, quality = (reads.readline().rstrip() for _ in range(3))
                        assert header.startswith(b"@") and plus.startswith(b"+") and len(quality) == len(seq)
                        n += 1
                        hits = {ROUTES[m[0]] for m in PATTERN.finditer(seq)
                                if min(quality[m.start():m.end()]) >= 53}
                        if len(hits) == 1:
                            counts[hits.pop()] += 1
            assert n > 0
            result = dict(run=row.run_accession, title=row.sample_title, reads=n, **counts)
            partial = dest.with_suffix(".tmp")
            pd.DataFrame([result]).to_csv(partial, sep="\t", index=False)
            os.replace(partial, dest)
            return dest
        except (OSError, requests.RequestException, HTTPError) as exc:
            counts = dict.fromkeys(ROUTES.values(), 0)
            if attempt == 3:
                raise
            time.sleep(2**attempt)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hepatic", action="store_true", help="Screen 524288 reads in four marker-selected cells per preparation.")
    hepatic = parser.parse_args().hepatic
    if hepatic:
        CACHE = CACHE.parent / "hepatic"
        READS = 524288
    CACHE.mkdir(parents=True, exist_ok=True)
    manifest = pd.read_table(ROOT / "GSE87795_fastq.tsv")
    fetal = manifest[manifest.sample_title.str.startswith("E")].sort_values("run_accession")
    assert len(fetal) == fetal.run_accession.nunique() == 476
    if hepatic:
        selected = pd.read_table(ROOT / "hepatic_cell_selection.tsv")
        fetal = fetal[fetal.run_accession.isin(selected.loc[selected.selected,"run_accession"])]
        assert len(fetal) == 40
    with ThreadPoolExecutor(12) as pool:
        futures = [pool.submit(screen, row) for row in fetal.itertuples()]
        paths = []
        for job in as_completed(futures):
            paths.append(job.result())
            if len(paths) % 25 == 0:
                print(len(paths), "of", len(fetal), flush=True)
    pd.concat([pd.read_table(p) for p in paths]).sort_values("run").to_csv(
        ROOT / ("hepatic_cell_junctions.tsv" if hepatic else "independent_cell_junctions.tsv"),
        sep="\t", index=False)

