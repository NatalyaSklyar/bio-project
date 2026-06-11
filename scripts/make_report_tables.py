#!/usr/bin/env python3

from __future__ import annotations

from common import EPIGENETIC_DIR, TABLES_DIR, ensure_output_dirs, read_tsv


def main():
    ensure_output_dirs()
    tables = [
        ("Input Summary", TABLES_DIR / "input_summary.tsv"),
        ("G4 Summary", TABLES_DIR / "g4_summary.tsv"),
        ("G4 Distribution By Region", TABLES_DIR / "g4_distribution_by_region.tsv"),
        ("Regions With G4", TABLES_DIR / "regions_with_g4.tsv"),
        ("Epigenetic Gene Candidates", EPIGENETIC_DIR / "epigenetic_gene_candidates.tsv"),
    ]

    sections = []
    for title, path in tables:
        header, rows = read_tsv(path)
        sections.append(f"## {title}\n")
        sections.append(render_markdown_table(header, rows))
        sections.append("")

    output_path = TABLES_DIR / "report_tables.md"
    output_path.write_text("\n".join(sections).rstrip() + "\n")
    print(f"Wrote {output_path}")


def render_markdown_table(header, rows):
    lines = [
        "| " + " | ".join(header) + " |",
        "| " + " | ".join(["---"] * len(header)) + " |",
    ]
    for row in rows:
        safe_row = [cell.replace("\n", " ").replace("|", "\\|") for cell in row]
        lines.append("| " + " | ".join(safe_row) + " |")
    return "\n".join(lines)



if __name__ == "__main__":
    main()
