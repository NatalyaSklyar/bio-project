#!/usr/bin/env python3

from __future__ import annotations

from collections import defaultdict, deque

from common import RESULTS_DIR, TABLES_DIR, ensure_output_dirs, interval_overlaps, read_bed, write_tsv


REGION_FILES = [
    ("exons", RESULTS_DIR / "regions" / "exons.bed"),
    ("introns", RESULTS_DIR / "regions" / "introns.bed"),
    ("promoters_1000bp", RESULTS_DIR / "regions" / "promoters_1000bp.bed"),
    ("downstream_200bp", RESULTS_DIR / "regions" / "downstream_200bp.bed"),
    ("intergenic", RESULTS_DIR / "regions" / "intergenic.bed"),
]


def main():
    ensure_output_dirs()
    g4_records, total_g4 = parse_intervals(RESULTS_DIR / "g4" / "g_quadruplexes.bed")

    distribution_rows = []
    region_rows = []
    for region_name, region_path in REGION_FILES:
        region_records, total_regions = parse_intervals(region_path)
        g4_hits, region_hits = collect_overlaps(g4_records, region_records)
        distribution_rows.append((region_name, len(g4_hits), safe_fraction(len(g4_hits), total_g4)))
        region_rows.append((region_name, total_regions, len(region_hits), safe_fraction(len(region_hits), total_regions)))

    distribution_path = TABLES_DIR / "g4_distribution_by_region.tsv"
    region_hits_path = TABLES_DIR / "regions_with_g4.tsv"
    write_tsv(distribution_path, ["region", "g4_count", "g4_fraction"], distribution_rows)
    write_tsv(region_hits_path, ["region", "total_regions", "regions_with_g4", "fraction_regions_with_g4"], region_rows)
    print(f"Wrote {distribution_path} and {region_hits_path}")


def parse_intervals(path):
    by_chrom = defaultdict(list)
    total = 0
    for index, row in enumerate(read_bed(path)):
        by_chrom[row[0]].append({"index": index, "start": int(row[1]), "end": int(row[2])})
        total += 1

    for chrom in by_chrom:
        by_chrom[chrom].sort(key=lambda item: (item["start"], item["end"]))
    return by_chrom, total


def collect_overlaps(g4_records, region_records):
    g4_hits = set()
    region_hits = set()

    for chrom, g4_intervals in g4_records.items():
        regions = region_records.get(chrom, [])
        if not regions:
            continue

        active = deque()
        region_cursor = 0
        for g4 in g4_intervals:
            while region_cursor < len(regions) and regions[region_cursor]["start"] < g4["end"]:
                active.append(regions[region_cursor])
                region_cursor += 1

            while active and active[0]["end"] <= g4["start"]:
                active.popleft()

            for region in active:
                if interval_overlaps(g4["start"], g4["end"], region["start"], region["end"]):
                    g4_hits.add(g4["index"])
                    region_hits.add(region["index"])

    return g4_hits, region_hits


def safe_fraction(numerator: int, denominator: int) -> str:
    if denominator == 0:
        return "0.000000"
    return f"{numerator / denominator:.6f}"



if __name__ == "__main__":
    main()
