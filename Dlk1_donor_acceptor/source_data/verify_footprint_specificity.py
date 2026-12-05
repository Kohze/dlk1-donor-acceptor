"""Verify exact footprint-insert specificity against the gzipped GENCODE M21 FASTAs.

Requires pyahocorasick. Supply gencode.vM21.transcripts.fa.gz followed by
GRCm38.primary_assembly.genome.fa.gz from GENCODE mouse release M21.
"""
import argparse
import csv
import gzip
from collections import defaultdict
from pathlib import Path

import ahocorasick


def scan_reference(path, patterns, overlap, transcript):
    hits = defaultdict(set)
    records = 0
    with gzip.open(path, 'rt', encoding='ascii') as fasta:
        for line in fasta:
            if line.startswith('>'):
                records += 1
                identifier = line[1:].split()[0]
                label = identifier.split('|')[5] if transcript else identifier
                carry = ''
                continue
            bases = carry + line.strip().upper()
            for end, probe in patterns.iter(bases):
                if end >= len(carry):
                    hits[probe].add(label)
            carry = bases[-overlap:]
    return records, hits


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('transcripts', type=Path)
    parser.add_argument('genome', type=Path)
    args = parser.parse_args()
    table = Path(__file__).with_name('fetal_junction_footprint_inserts.tsv')
    with table.open() as stream:
        probes = {row['coding_orientation_insert'] for row in csv.DictReader(stream, delimiter='\t')}
    patterns = ahocorasick.Automaton()
    complement = str.maketrans('ACGT', 'TGCA')
    for probe in probes:
        for sequence in (probe, probe.translate(complement)[::-1]):
            if sequence in patterns and patterns.get(sequence) != probe:
                raise ValueError('Two distinct inserts are reverse complements')
            patterns.add_word(sequence, probe)
    patterns.make_automaton()
    overlap = max(map(len, probes)) - 1
    transcripts, genes = scan_reference(args.transcripts, patterns, overlap, True)
    chromosomes, genomic_hits = scan_reference(args.genome, patterns, overlap, False)
    if transcripts != 141767 or chromosomes != 66:
        raise ValueError(f'Unexpected reference size: {transcripts} transcripts, {chromosomes} genomic records')
    if any(genes.get(probe) != {'Dlk1'} for probe in probes) or genomic_hits:
        raise ValueError('At least one insert lacks a Dlk1-only transcript match or matches the primary genome')
    print(f'{len(probes)} inserts matched Dlk1 alone in {transcripts} transcripts. '
          f'Zero uninterrupted matches across {chromosomes} primary assembly records.')
