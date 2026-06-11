#!/usr/bin/env python3

from __future__ import annotations

from collections import defaultdict

from common import (
    REGIONS_DIR,
    clamp_interval,
    discover_input_files,
    ensure_output_dirs,
    fasta_lengths,
    is_transcript_feature,
    iter_gff,
    merge_intervals,
    read_sequence_region_lengths,
    write_bed,
)


def main():
    ensure_output_dirs()
    inputs = discover_input_files()
    genome_lengths = read_sequence_region_lengths(inputs["gff"])
    if not genome_lengths:
        genome_lengths = fasta_lengths(inputs["genome"])
    else:
        for seqid, length in fasta_lengths(inputs["genome"]).items():
            genome_lengths.setdefault(seqid, length)

    genes = []
    exons = []
    cds = []
    mrnas = []
    promoters = []
    downstream = []
    introns = []
    intergenic = []

    gene_intervals = defaultdict(list)
    transcripts = {}
    transcript_exons = defaultdict(list)

    for record in iter_gff(inputs["gff"]):
        chrom = record.seqid
        start0 = record.start0
        end0 = record.end
        attrs = record.attributes

        if record.type == "gene":
            gene_id = attrs.get("ID", "")
            gene_name = attrs.get("gene") or attrs.get("Name") or gene_id or "gene"
            genes.append((chrom, start0, end0, gene_name, 0, record.strand))
            gene_intervals[chrom].append((start0, end0))

            seq_length = genome_lengths.get(chrom)
            if seq_length is not None:
                promoter_start, promoter_end = make_promoter(start0, end0, record.strand, seq_length)
                if promoter_start < promoter_end:
                    promoters.append((chrom, promoter_start, promoter_end, f"{gene_name}_promoter", 0, record.strand))

                downstream_start, downstream_end = make_downstream(start0, end0, record.strand, seq_length)
                if downstream_start < downstream_end:
                    downstream.append((chrom, downstream_start, downstream_end, f"{gene_name}_downstream", 0, record.strand))

        elif record.type == "mRNA":
            name = attrs.get("transcript_id") or attrs.get("Name") or attrs.get("ID") or "mRNA"
            mrnas.append((chrom, start0, end0, name, 0, record.strand))

        if is_transcript_feature(record.type, attrs):
            transcript_id = attrs.get("ID")
            if transcript_id:
                transcripts[transcript_id] = {
                    "chrom": chrom,
                    "start": start0,
                    "end": end0,
                    "strand": record.strand,
                    "name": attrs.get("transcript_id") or attrs.get("Name") or transcript_id,
                }

        if record.type == "exon":
            name = attrs.get("ID") or attrs.get("Parent") or "exon"
            exons.append((chrom, start0, end0, name, 0, record.strand))
            for parent in (attrs.get("Parent") or "").split(","):
                if parent:
                    transcript_exons[parent].append((start0, end0))

        elif record.type == "CDS":
            name = attrs.get("protein_id") or attrs.get("Name") or attrs.get("ID") or "CDS"
            cds.append((chrom, start0, end0, name, 0, record.strand))

    for transcript_id, exon_intervals in transcript_exons.items():
        if transcript_id not in transcripts:
            continue
        transcript = transcripts[transcript_id]
        merged_exons = merge_intervals(exon_intervals)
        transcript_start = transcript["start"]
        transcript_end = transcript["end"]
        intron_counter = 0

        for first, second in zip(merged_exons, merged_exons[1:]):
            intron_start = max(first[1], transcript_start)
            intron_end = min(second[0], transcript_end)
            if intron_start < intron_end:
                intron_counter += 1
                introns.append(
                    (
                        transcript["chrom"],
                        intron_start,
                        intron_end,
                        f"{transcript['name']}_intron_{intron_counter}",
                        0,
                        transcript["strand"],
                    )
                )

    intergenic_counter = 0
    for chrom, seq_length in sorted(genome_lengths.items()):
        merged_genes = merge_intervals(gene_intervals.get(chrom, []))
        cursor = 0
        for start, end in merged_genes:
            if cursor < start:
                intergenic_counter += 1
                intergenic.append((chrom, cursor, start, f"intergenic_{intergenic_counter:06d}", 0, "."))
            cursor = max(cursor, end)
        if cursor < seq_length:
            intergenic_counter += 1
            intergenic.append((chrom, cursor, seq_length, f"intergenic_{intergenic_counter:06d}", 0, "."))

    write_bed(REGIONS_DIR / "genes.bed", genes)
    write_bed(REGIONS_DIR / "exons.bed", exons)
    write_bed(REGIONS_DIR / "cds.bed", cds)
    write_bed(REGIONS_DIR / "mrna.bed", mrnas)
    write_bed(REGIONS_DIR / "promoters_1000bp.bed", promoters)
    write_bed(REGIONS_DIR / "downstream_200bp.bed", downstream)
    write_bed(REGIONS_DIR / "introns.bed", introns)
    write_bed(REGIONS_DIR / "intergenic.bed", intergenic)
    print(f"Wrote BED files to {REGIONS_DIR}")


def make_promoter(start0: int, end0: int, strand: str, seq_length: int) -> tuple[int, int]:
    if strand == "-":
        return clamp_interval(end0, end0 + 1000, seq_length)
    return clamp_interval(start0 - 1000, start0, seq_length)


def make_downstream(start0: int, end0: int, strand: str, seq_length: int) -> tuple[int, int]:
    if strand == "-":
        return clamp_interval(start0 - 200, start0, seq_length)
    return clamp_interval(end0, end0 + 200, seq_length)


if __name__ == "__main__":
    main()
