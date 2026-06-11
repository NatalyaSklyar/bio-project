#!/usr/bin/env python3

from __future__ import annotations

import sys
from pathlib import Path


ROOT_DIR = Path(__file__).resolve().parent
SCRIPTS_DIR = ROOT_DIR / "scripts"
sys.path.insert(0, str(SCRIPTS_DIR))

import check_inputs
import find_epigenetic_genes
import find_g4
import intersect_g4_regions
import make_regions
import make_report_tables


def main() -> None:
    steps = [
        ("check_inputs", check_inputs.run),
        ("make_regions", make_regions.run),
        ("find_g4", find_g4.run),
        ("find_epigenetic_genes", find_epigenetic_genes.run),
        ("intersect_g4_regions", intersect_g4_regions.run),
        ("make_report_tables", make_report_tables.run),
    ]

    for name, func in steps:
        print(f"[main] {name}")
        func()

    print("[main] done")


if __name__ == "__main__":
    main()
