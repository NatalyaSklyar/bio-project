#!/usr/bin/env python3

from __future__ import annotations

import csv
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, Iterator, List, Sequence, Tuple
from urllib.parse import unquote


PROJECT_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = PROJECT_ROOT / "data"
DEFAULT_INPUT_DIR = DATA_DIR / "Anopheles minimus"
DEFAULT_GENOME_PATH = DEFAULT_INPUT_DIR / "GCF_965234385.1_idAnoMini7.1_genomic.fna"
DEFAULT_GFF_PATH = DEFAULT_INPUT_DIR / "GCF_965234385.1_idAnoMini7.1_genomic.gff"
DEFAULT_PROTEIN_PATH = DEFAULT_INPUT_DIR / "GCF_965234385.1_idAnoMini7.1_protein.faa"
RESULTS_DIR = PROJECT_ROOT / "results"
TABLES_DIR = RESULTS_DIR / "tables"
REGIONS_DIR = RESULTS_DIR / "regions"
G4_DIR = RESULTS_DIR / "g4"
EPIGENETIC_DIR = RESULTS_DIR / "epigenetic_genes"
ZDNA_DIR = RESULTS_DIR / "zdna"
TOOLS_DIR = PROJECT_ROOT / "tools"


@dataclass(frozen=True)
class GFFRecord:
    seqid: str
    source: str
    type: str
    start: int
    end: int
    score: str
    strand: str
    phase: str
    attributes: Dict[str, str]

    @property
    def start0(self) -> int:
        return self.start - 1


def ensure_output_dirs() -> None:
    for path in (DATA_DIR, RESULTS_DIR, TABLES_DIR, REGIONS_DIR, G4_DIR, EPIGENETIC_DIR, ZDNA_DIR, TOOLS_DIR):
        path.mkdir(parents=True, exist_ok=True)


def discover_input_files(
    input_dir: Path | None = None,
    genome_path: Path | None = None,
    gff_path: Path | None = None,
    protein_path: Path | None = None,
) -> Dict[str, Path]:
    if input_dir is not None:
        default_genome = input_dir / DEFAULT_GENOME_PATH.name
        default_gff = input_dir / DEFAULT_GFF_PATH.name
        default_protein = input_dir / DEFAULT_PROTEIN_PATH.name
    else:
        default_genome = DEFAULT_GENOME_PATH
        default_gff = DEFAULT_GFF_PATH
        default_protein = DEFAULT_PROTEIN_PATH

    return {
        "genome": genome_path or default_genome,
        "gff": gff_path or default_gff,
        "protein": protein_path or default_protein,
    }


def parse_fasta(path: Path) -> Iterator[Tuple[str, str]]:
    header: str | None = None
    chunks: List[str] = []
    with path.open() as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks)
                header = line[1:].strip()
                chunks = []
            else:
                chunks.append(line)
        if header is not None:
            yield header, "".join(chunks)


def count_fasta_sequences(path: Path) -> int:
    return sum(1 for _ in parse_fasta(path))


def fasta_lengths(path: Path) -> Dict[str, int]:
    return {fasta_record_id(header): len(sequence) for header, sequence in parse_fasta(path)}


def fasta_record_id(header: str) -> str:
    token = header.split()[0]
    accession_match = re.search(r"(?:NC|NW|NZ|NT|CM|CP|AC|AP|KI|GL)_[0-9]+\.[0-9]+", token)
    if accession_match:
        return accession_match.group(0)
    if token.startswith("lcl|"):
        return token.split("|", 1)[1]
    return token


def parse_gff_attributes(raw: str) -> Dict[str, str]:
    attributes: Dict[str, str] = {}
    if not raw or raw == ".":
        return attributes
    for item in raw.split(";"):
        if not item:
            continue
        if "=" in item:
            key, value = item.split("=", 1)
        else:
            key, value = item, ""
        attributes[key] = unquote(value)
    return attributes


def iter_gff(path: Path) -> Iterator[GFFRecord]:
    with path.open() as handle:
        for raw_line in handle:
            if not raw_line.strip() or raw_line.startswith("#"):
                continue
            fields = raw_line.rstrip("\n").split("\t")
            if len(fields) != 9:
                continue
            yield GFFRecord(
                seqid=fields[0],
                source=fields[1],
                type=fields[2],
                start=int(fields[3]),
                end=int(fields[4]),
                score=fields[5],
                strand=fields[6],
                phase=fields[7],
                attributes=parse_gff_attributes(fields[8]),
            )


def gff_type_counts(path: Path, feature_types: Sequence[str]) -> Dict[str, int]:
    wanted = set(feature_types)
    counts = {feature_type: 0 for feature_type in feature_types}
    for record in iter_gff(path):
        if record.type in wanted:
            counts[record.type] += 1
    return counts


def read_sequence_region_lengths(path: Path) -> Dict[str, int]:
    lengths: Dict[str, int] = {}
    with path.open() as handle:
        for raw_line in handle:
            if not raw_line.startswith("##sequence-region"):
                continue
            _, seqid, start, end = raw_line.strip().split(maxsplit=3)
            lengths[seqid] = int(end) - int(start) + 1
    return lengths


def merge_intervals(intervals: Iterable[Tuple[int, int]]) -> List[Tuple[int, int]]:
    ordered = sorted(intervals)
    if not ordered:
        return []
    merged: List[Tuple[int, int]] = [ordered[0]]
    for start, end in ordered[1:]:
        last_start, last_end = merged[-1]
        if start <= last_end:
            merged[-1] = (last_start, max(last_end, end))
        else:
            merged.append((start, end))
    return merged


def reverse_complement(sequence: str) -> str:
    table = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    return sequence.translate(table)[::-1]


def bed_sort_key(record: Sequence[object]) -> Tuple[str, int, int, str]:
    return (str(record[0]), int(record[1]), int(record[2]), str(record[3]) if len(record) > 3 else "")


def write_bed(path: Path, rows: Sequence[Sequence[object]]) -> None:
    with path.open("w", newline="") as handle:
        for row in sorted(rows, key=bed_sort_key):
            handle.write("\t".join(str(value) for value in row) + "\n")


def write_tsv(path: Path, header: Sequence[str], rows: Sequence[Sequence[object]]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(header)
        writer.writerows(rows)


def read_tsv(path: Path) -> Tuple[List[str], List[List[str]]]:
    with path.open() as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        rows = [row for row in reader]
    return header, rows


def read_bed(path: Path) -> List[List[str]]:
    records: List[List[str]] = []
    with path.open() as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            records.append(line.split("\t"))
    return records


def is_transcript_feature(record_type: str, attributes: Dict[str, str]) -> bool:
    lower = record_type.lower()
    if lower in {"gene", "exon", "cds", "region"}:
        return False
    if record_type == "mRNA":
        return True
    if lower.endswith("_rna"):
        return True
    if lower in {"ncrna", "rrna", "trna", "transcript", "pseudogenic_transcript", "snrna", "snorna", "misc_rna"}:
        return True
    gbkey = attributes.get("gbkey", "").lower()
    return gbkey in {"mrna", "ncrna", "rrna", "trna", "misc_rna"}


def clamp_interval(start: int, end: int, seq_length: int) -> Tuple[int, int]:
    return max(0, start), min(seq_length, end)


def interval_overlaps(a_start: int, a_end: int, b_start: int, b_end: int) -> bool:
    return a_start < b_end and b_start < a_end
