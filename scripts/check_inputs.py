#!/usr/bin/env python3

from __future__ import annotations

from common import (
    TABLES_DIR,
    count_fasta_sequences,
    discover_input_files,
    ensure_output_dirs,
    gff_type_counts,
    write_tsv,
)


def main():
    ensure_output_dirs()
    inputs = discover_input_files()
    genome_count = count_fasta_sequences(inputs["genome"])
    protein_count = count_fasta_sequences(inputs["protein"])
    feature_counts = gff_type_counts(inputs["gff"], ["gene", "mRNA", "exon", "CDS"])

    rows = [
        ("genome_fasta", str(inputs["genome"])),
        ("gff", str(inputs["gff"])),
        ("protein_fasta", str(inputs["protein"])),
        ("genome_sequence_count", genome_count),
        ("protein_sequence_count", protein_count),
        ("gff_gene_count", feature_counts["gene"]),
        ("gff_mrna_count", feature_counts["mRNA"]),
        ("gff_exon_count", feature_counts["exon"]),
        ("gff_cds_count", feature_counts["CDS"]),
    ]
    output_path = TABLES_DIR / "input_summary.tsv"
    write_tsv(output_path, ["metric", "value"], rows)
    print(f"Wrote {output_path}")

if __name__ == "__main__":
    main()
