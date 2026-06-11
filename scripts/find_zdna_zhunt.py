#!/usr/bin/env python3

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor, as_completed
import shutil
import subprocess
from pathlib import Path

from common import TOOLS_DIR, ZDNA_DIR, discover_input_files, ensure_output_dirs, fasta_record_id, parse_fasta, write_bed, write_tsv


ZHUNT_REPO = TOOLS_DIR / "zhunt"
ZHUNT_SOURCE = ZHUNT_REPO / "zhun3.c"
ZHUNT_BINARY = ZHUNT_REPO / "zhunt3_linux_fixed"
ZHUNT_SCORE_THRESHOLD = 400.0
MAX_WORKERS = 6


def main():
    ensure_output_dirs()
    inputs = discover_input_files()
    prepare_zhunt()

    temp_dir = ZDNA_DIR / "tmp_zhunt"
    if temp_dir.exists():
        shutil.rmtree(temp_dir)
    temp_dir.mkdir(parents=True, exist_ok=True)

    bed_rows = []
    summary_map = {}
    region_counter = 0

    for header, sequence in parse_fasta(inputs["genome"]):
        chrom = fasta_record_id(header)
        fasta_path = temp_dir / f"{chrom}.fna"
        fasta_path.write_text(f">{chrom}\n{sequence.upper()}\n")
    tasks = sorted(temp_dir.glob("*.fna"))

    with ProcessPoolExecutor(max_workers=MAX_WORKERS) as executor:
        futures = {executor.submit(run_one_sequence, fasta_path): fasta_path for fasta_path in tasks}
        for future in as_completed(futures):
            chrom, chrom_rows = future.result()
            print(f"Processed {chrom}: {len(chrom_rows)} regions")
            summary_map[chrom] = len(chrom_rows)
            for row in chrom_rows:
                region_counter += 1
                bed_rows.append((row[0], row[1], row[2], f"ZHUNT_{region_counter:06d}", row[4], row[5], row[6]))

    bed_path = ZDNA_DIR / "zhunt_zdna.bed"
    summary_path = ZDNA_DIR / "zhunt_summary.tsv"
    summary_rows = sorted(summary_map.items())
    write_bed(bed_path, bed_rows)
    write_tsv(summary_path, ["chrom", "region_count"], summary_rows)
    print(f"Wrote {bed_path} and {summary_path}")


def prepare_zhunt() -> None:
    if not ZHUNT_REPO.exists():
        subprocess.run(["git", "clone", "https://github.com/Ho-Lab-Colostate/zhunt", str(ZHUNT_REPO)], check=True)

    text = ZHUNT_SOURCE.read_text()
    broken = "  fullfile = (char *) malloc(sizeof(char) * ( strlen(filename) + strlen(typestr) + 1) );\n"
    fixed = "  fullfile = (char *) malloc(sizeof(char) * ( strlen(filename) + strlen(typestr) + 2) );\n"
    if broken in text:
        ZHUNT_SOURCE.write_text(text.replace(broken, fixed, 1))

    if not ZHUNT_BINARY.exists():
        subprocess.run(["gcc", str(ZHUNT_SOURCE), "-O2", "-lm", "-o", str(ZHUNT_BINARY)], check=True)


def run_one_sequence(fasta_path: Path):
    chrom = fasta_path.stem
    subprocess.run([str(ZHUNT_BINARY), "12", "6", "12", fasta_path.name], cwd=fasta_path.parent, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    zscore_path = fasta_path.parent / f"{chrom}.fna.Z-SCORE"
    rows = parse_zhunt_output(zscore_path, chrom)
    return chrom, rows


def parse_zhunt_output(path: Path, chrom: str):
    rows = []
    with path.open() as handle:
        next(handle)
        for start, line in enumerate(handle):
            parts = line.split()
            if len(parts) < 4:
                continue
            zscore = float(parts[2])
            motif = parts[3]
            if zscore <= ZHUNT_SCORE_THRESHOLD:
                continue
            end = start + len(motif)
            rows.append((chrom, start, end, ".", f"{zscore:.3f}", ".", motif))
    return rows


if __name__ == "__main__":
    main()
