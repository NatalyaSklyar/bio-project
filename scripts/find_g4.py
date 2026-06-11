#!/usr/bin/env python3

from __future__ import annotations

import re

from common import G4_DIR, TABLES_DIR, discover_input_files, ensure_output_dirs, fasta_record_id, parse_fasta, reverse_complement, write_bed, write_tsv


G4_PATTERN = re.compile(r"(?=((?:G{3,5}[ATGC]{1,7}){3,}G{3,5}))")


def main():
    ensure_output_dirs()
    inputs = discover_input_files()
    records = []
    plus_count = 0
    minus_count = 0

    for header, sequence in parse_fasta(inputs["genome"]):
        chrom = fasta_record_id(header)
        sequence = sequence.upper()

        for start, end, motif in find_matches(sequence):
            plus_count += 1
            records.append((chrom, start, end, "", 0, "+", motif))

        reverse = reverse_complement(sequence)
        sequence_length = len(sequence)
        for start, end, motif in find_matches(reverse):
            minus_count += 1
            original_start = sequence_length - end
            original_end = sequence_length - start
            records.append((chrom, original_start, original_end, "", 0, "-", motif))

    records.sort(key=lambda row: (row[0], row[1], row[2], row[5], row[6]))
    named_records = []
    for index, row in enumerate(records, start=1):
        named_records.append((row[0], row[1], row[2], f"G4_{index:06d}", 0, row[5], row[6]))

    bed_path = G4_DIR / "g_quadruplexes.bed"
    write_bed(bed_path, named_records)

    summary_rows = [
        ("total_g4", len(named_records)),
        ("plus_strand_count", plus_count),
        ("minus_strand_count", minus_count),
    ]
    summary_path = TABLES_DIR / "g4_summary.tsv"
    write_tsv(summary_path, ["metric", "value"], summary_rows)
    print(f"Wrote {bed_path} and {summary_path}")


def find_matches(sequence: str) -> list[tuple[int, int, str]]:
    matches = []
    for match in G4_PATTERN.finditer(sequence):
        motif = match.group(1)
        matches.append((match.start(), match.start() + len(motif), motif))
    return matches


if __name__ == "__main__":
    main()
