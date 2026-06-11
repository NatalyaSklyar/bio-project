#!/usr/bin/env python3

from __future__ import annotations

import re

from common import EPIGENETIC_DIR, discover_input_files, ensure_output_dirs, is_transcript_feature, iter_gff, parse_fasta, write_tsv


FAMILY_KEYWORDS = [
    ("DNMT / DNA methyltransferase", [r"\bdnmt\b", r"dna methyltransferase"]),
    ("HDAC / histone deacetylase", [r"\bhdac\b", r"histone deacetylase", r"\bdeacetylase\b"]),
    ("HAT / histone acetyltransferase / acetyltransferase", [r"\bhat\b", r"histone acetyltransferase", r"\bacetyltransferase\b"]),
    ("SET domain / histone lysine methyltransferase", [r"\bset domain\b", r"histone lysine methyltransferase", r"\bsetd?\b"]),
    ("MYST", [r"\bmyst\b"]),
    ("Polycomb / PcG / PRC", [r"polycomb", r"\bpcg\b", r"\bprc[12]?\b"]),
    ("HP1 / heterochromatin protein", [r"\bhp1\b", r"heterochromatin protein"]),
    ("SMC / structural maintenance of chromosomes", [r"\bsmc\b", r"structural maintenance of chromosomes"]),
    ("RAD21 / cohesin", [r"\brad21\b", r"\bcohesin\b"]),
    ("CTCF", [r"\bctcf\b"]),
    ("chromatin remodeler / SWI/SNF / ISWI / CHD", [r"chromatin remodel", r"swi/snf", r"\biswi\b", r"\bchd\d*\b"]),
    ("histone", [r"\bhistone\b"]),
    ("methyltransferase", [r"\bmethyltransferase\b"]),
    ("demethylase", [r"\bdemethylase\b"]),
]


def main():
    ensure_output_dirs()
    inputs = discover_input_files()
    proteins = parse_protein_headers(inputs["protein"])
    mapping = build_gff_mapping(inputs["gff"])

    rows = []
    found_families = set()
    seen = set()

    for protein_id, protein_info in proteins.items():
        gff_info = mapping.get(protein_id, {})
        product = first_non_empty(protein_info.get("product"), gff_info.get("product"), "")
        gene_name = first_non_empty(gff_info.get("gene_name"), protein_info.get("gene_name"), "")
        gene_id = first_non_empty(gff_info.get("gene_id"), protein_info.get("locus_tag"), "")
        text = " ".join([product, gene_name, gene_id]).lower().strip()
        if not text:
            continue

        for family, patterns in FAMILY_KEYWORDS:
            keyword = find_keyword(text, patterns)
            if keyword is None:
                continue

            key = (family, gene_id, protein_id)
            if key in seen:
                continue

            seen.add(key)
            found_families.add(family)
            rows.append(
                (
                    family,
                    gene_id,
                    gene_name,
                    protein_id,
                    product,
                    gff_info.get("chrom", ""),
                    gff_info.get("start", ""),
                    gff_info.get("end", ""),
                    gff_info.get("strand", ""),
                    keyword,
                )
            )

    rows.sort(key=lambda row: (row[0], row[5], str(row[6]), row[2], row[3]))
    candidates_path = EPIGENETIC_DIR / "epigenetic_gene_candidates.tsv"
    write_tsv(
        candidates_path,
        ["family", "gene_id", "gene_name", "protein_id", "product", "chrom", "start", "end", "strand", "evidence_keyword"],
        rows,
    )

    missing_rows = []
    for family, _patterns in FAMILY_KEYWORDS:
        if family not in found_families:
            missing_rows.append((family,))

    missing_path = EPIGENETIC_DIR / "missing_families.tsv"
    write_tsv(missing_path, ["family"], missing_rows)
    print(f"Wrote {candidates_path} and {missing_path}")


def parse_protein_headers(path):
    proteins = {}
    for header, _sequence in parse_fasta(path):
        protein_id, _, remainder = header.partition(" ")
        remainder = remainder.strip()
        product = re.sub(r"\s+\[[^\]]+\]$", "", remainder).strip()
        proteins[protein_id] = {
            "product": product,
            "gene_name": extract_meta(remainder, "gene"),
            "locus_tag": extract_meta(remainder, "locus_tag"),
        }
    return proteins


def build_gff_mapping(path):
    genes = {}
    transcripts = {}
    mapping = {}

    for record in iter_gff(path):
        attrs = record.attributes

        if record.type == "gene":
            gene_id = attrs.get("ID")
            if gene_id:
                genes[gene_id] = {
                    "gene_id": gene_id,
                    "gene_name": attrs.get("gene") or attrs.get("Name") or gene_id,
                    "chrom": record.seqid,
                    "start": record.start,
                    "end": record.end,
                    "strand": record.strand,
                }

        elif is_transcript_feature(record.type, attrs):
            transcript_id = attrs.get("ID")
            if transcript_id:
                transcripts[transcript_id] = {
                    "gene_id": (attrs.get("Parent") or "").split(",")[0],
                    "gene_name": attrs.get("gene") or attrs.get("Name") or transcript_id,
                    "chrom": record.seqid,
                    "start": record.start,
                    "end": record.end,
                    "strand": record.strand,
                }

        elif record.type == "CDS":
            protein_id = attrs.get("protein_id") or attrs.get("Name")
            if not protein_id:
                continue

            transcript_id = (attrs.get("Parent") or "").split(",")[0]
            transcript = transcripts.get(transcript_id, {})
            gene = genes.get(transcript.get("gene_id", ""), {})
            mapping[protein_id] = {
                "gene_id": gene.get("gene_id", transcript.get("gene_id", "")),
                "gene_name": gene.get("gene_name", transcript.get("gene_name", "")),
                "product": attrs.get("product", ""),
                "chrom": gene.get("chrom", transcript.get("chrom", record.seqid)),
                "start": gene.get("start", transcript.get("start", record.start)),
                "end": gene.get("end", transcript.get("end", record.end)),
                "strand": gene.get("strand", transcript.get("strand", record.strand)),
            }

    return mapping


def extract_meta(text: str, key: str) -> str:
    match = re.search(rf"{re.escape(key)}=([^\s\]]+)", text)
    if match:
        return match.group(1)
    return ""


def find_keyword(text: str, patterns: list[str]) -> str | None:
    for pattern in patterns:
        match = re.search(pattern, text)
        if match:
            return match.group(0)
    return None


def first_non_empty(*values):
    for value in values:
        if value:
            return value
    return ""

if __name__ == "__main__":
    main()
