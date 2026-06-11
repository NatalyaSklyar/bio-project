#!/usr/bin/env python3

from __future__ import annotations

from collections import defaultdict, deque
from pathlib import Path

from common import REGIONS_DIR, TABLES_DIR, ZDNA_DIR, interval_overlaps, read_bed, write_tsv


REGION_FILES = [
    ("exons", REGIONS_DIR / "exons.bed"),
    ("introns", REGIONS_DIR / "introns.bed"),
    ("promoters_1000bp", REGIONS_DIR / "promoters_1000bp.bed"),
    ("downstream_200bp", REGIONS_DIR / "downstream_200bp.bed"),
    ("intergenic", REGIONS_DIR / "intergenic.bed"),
]


def main():
    beds = [
        (ZDNA_DIR / "zhunt_zdna.bed", "zhunt"),
        (ZDNA_DIR / "zdnabert_zdna.bed", "zdnabert"),
    ]
    for bed_path, prefix in beds:
        if bed_path.exists():
            intersect_one(bed_path, prefix)


def intersect_one(bed_path: Path, prefix: str) -> None:
    query_records, total_query = parse_intervals(bed_path)
    distribution_rows = []
    region_rows = []

    for region_name, region_path in REGION_FILES:
        region_records, total_regions = parse_intervals(region_path)
        query_hits, region_hits = collect_overlaps(query_records, region_records)
        distribution_rows.append((region_name, len(query_hits), safe_fraction(len(query_hits), total_query)))
        region_rows.append((region_name, total_regions, len(region_hits), safe_fraction(len(region_hits), total_regions)))

    distribution_path = TABLES_DIR / f"{prefix}_distribution_by_region.tsv"
    region_hits_path = TABLES_DIR / f"{prefix}_regions_with_zdna.tsv"
    write_tsv(distribution_path, ["region", "count", "fraction"], distribution_rows)
    write_tsv(region_hits_path, ["region", "total_regions", "regions_with_zdna", "fraction_regions_with_zdna"], region_rows)
    print(f"Wrote {distribution_path} and {region_hits_path}")


def parse_intervals(path: Path):
    by_chrom = defaultdict(list)
    total = 0
    for index, row in enumerate(read_bed(path)):
        by_chrom[row[0]].append({"index": index, "start": int(row[1]), "end": int(row[2])})
        total += 1
    for chrom in by_chrom:
        by_chrom[chrom].sort(key=lambda item: (item["start"], item["end"]))
    return by_chrom, total


def collect_overlaps(query_records, region_records):
    query_hits = set()
    region_hits = set()
    for chrom, query_intervals in query_records.items():
        regions = region_records.get(chrom, [])
        if not regions:
            continue
        active = deque()
        region_cursor = 0
        for query in query_intervals:
            while region_cursor < len(regions) and regions[region_cursor]["start"] < query["end"]:
                active.append(regions[region_cursor])
                region_cursor += 1
            while active and active[0]["end"] <= query["start"]:
                active.popleft()
            for region in active:
                if interval_overlaps(query["start"], query["end"], region["start"], region["end"]):
                    query_hits.add(query["index"])
                    region_hits.add(region["index"])
    return query_hits, region_hits


def safe_fraction(numerator: int, denominator: int) -> str:
    if denominator == 0:
        return "0.000000"
    return f"{numerator / denominator:.6f}"




if __name__ == "__main__":
    main()
