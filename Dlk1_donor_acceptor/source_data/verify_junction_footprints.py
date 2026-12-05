"""Scan an ENA single-end FASTQ.gz and verify run totals and footprint insert counts.

Run python verify_junction_footprints.py SRR11218274.fastq.gz (and separately for each run).
Obtain the original gzipped FASTQs from ENA or supply their absolute paths.
"""
import argparse
import csv
import gzip
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent
RC = bytes.maketrans(b"ACGT", b"TGCA")


def routes(cds):
    refs = {"A": cds}
    for donor, left in [("D", 630), ("C", 690)]:
        for tail, right in [("_042", 840), ("_045", 843), ("", 909), ("2", 915), ("_195", 993)]:
            if donor == "D" and tail == "_195":
                continue
            refs[donor + tail] = cds[:left] + cds[right:]
    return refs


def scan(path, cds):
    sequences = routes(cds)
    totals = Counter()
    details = Counter()
    n = 0
    probes = []
    for form, join in [("D2", 630), ("C2", 690)]:
        tag = sequences[form][join - 8:join + 8]
        probes.extend([(tag, form, join, False), (tag.translate(RC)[::-1], form, join, True)])
    with gzip.open(path, "rb") as fastq:
        while header := fastq.readline():
            raw = fastq.readline().rstrip()
            plus = fastq.readline()
            quals = fastq.readline().rstrip()
            if not header.startswith(b"@") or not plus.startswith(b"+") or len(quals) != len(raw):
                raise ValueError(f"Invalid FASTQ record after {n} reads")
            n += 1
            for tag, form, join, rev in probes:
                if tag not in raw:
                    continue
                seq = raw.split(b"AGATCGGA", 1)[0]
                if rev:
                    seq = seq.translate(RC)[::-1]
                pos = sequences[form].find(seq)
                if len(seq) < 23 or pos < 0 or not pos + 8 <= join <= pos + len(seq) - 8:
                    continue
                if any(seq in ref for name, ref in sequences.items() if name != form):
                    continue
                totals[form] += 1
                details[(form, "-" if rev else "+", len(seq), pos)] += 1
                break
    return n, totals, details


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fastq", type=Path)
    path = parser.parse_args().fastq
    run = path.name.split(".")[0]
    with (ROOT / "fetal_junction_footprint_counts.tsv").open() as source:
        expected = {r["run"]: r for r in csv.DictReader(source, delimiter="\t")}[run]
    cds = b"".join((ROOT / "dlk1_mouse_A_cds.fa").read_bytes().splitlines()[1:])
    count, totals, details = scan(path, cds)
    print(run, count, dict(totals), sorted(details.items()))
    if (count, totals["C2"], totals["D2"]) != tuple(int(expected[k]) for k in ("reads", "C2", "D2")):
        raise ValueError(f"{run}: FASTQ totals differ from the distributed count table")
    if expected["type"] == "footprint":
        sequences = routes(cds)
        published = Counter()
        with (ROOT / "fetal_junction_footprint_inserts.tsv").open() as source:
            for row in csv.DictReader(source, delimiter="\t"):
                if row["run"] != run:
                    continue
                form = row["junction"]
                length = int(row["length_nt"])
                start = int(row["cds_start_0based"])
                if sequences[form][start:start + length].decode() != row["coding_orientation_insert"]:
                    raise ValueError(f"{run}: insert sequence differs from the reference at {form} {start}")
                published[form, "+", length, start] += int(row["read_count"])
        if details != published:
            raise ValueError(f"{run}: insert orientations, lengths, offsets or counts differ")
