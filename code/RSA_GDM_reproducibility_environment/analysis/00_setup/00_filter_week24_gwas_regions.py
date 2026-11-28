#!/usr/bin/env python
"""Stream GCST011887 into the locked candidate TSS +/- 2 Mb union."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
from datetime import date
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_INPUT = (
    PROJECT_ROOT
    / "data"
    / "raw"
    / "gwas"
    / "GCST011887"
    / "33239672-GCST011887-EFO_0006923.h.tsv.gz"
)
DEFAULT_CANDIDATES = (
    PROJECT_ROOT / "data" / "metadata" / "week23_candidate_gene_grch38.csv"
)
DEFAULT_OUTPUT = (
    PROJECT_ROOT
    / "data"
    / "processed"
    / "week24"
    / "GCST011887.candidate_regions.tsv.gz"
)
DEFAULT_MANIFEST = (
    PROJECT_ROOT / "results" / "logs" / "week24"
    / "week24_gwas_region_filter_manifest.json"
)

OUTPUT_FIELDS = [
    "hm_variant_id",
    "hm_rsid",
    "hm_chrom",
    "hm_pos",
    "hm_other_allele",
    "hm_effect_allele",
    "hm_beta",
    "hm_effect_allele_frequency",
    "variant_id",
    "effect_allele",
    "other_allele",
    "effect_allele_frequency",
    "p_value",
    "standard_error",
    "beta",
]


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest().upper()


def resolve_project_path(value: Path) -> Path:
    return value.resolve() if value.is_absolute() else (PROJECT_ROOT / value).resolve()


def merge_intervals(intervals: list[tuple[int, int]]) -> list[tuple[int, int]]:
    ordered = sorted(intervals)
    if not ordered:
        return []
    merged = [ordered[0]]
    for start, end in ordered[1:]:
        last_start, last_end = merged[-1]
        if start <= last_end + 1:
            merged[-1] = (last_start, max(last_end, end))
        else:
            merged.append((start, end))
    return merged


def load_regions(path: Path, window_bp: int) -> tuple[dict[str, list], list[dict]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle))
    if len(rows) != 80:
        raise RuntimeError("Candidate map must contain 80 locked strict-core rows.")

    by_chromosome: dict[str, list[tuple[int, int]]] = {}
    for row in rows:
        if row.get("mapping_status") != "mapped_grch38":
            continue
        chromosome = row.get("chr", "")
        if not chromosome.isdigit() or not 1 <= int(chromosome) <= 22:
            continue
        start = int(row["start"])
        end = int(row["end"])
        strand = int(row["strand"])
        tss = start if strand == 1 else end
        by_chromosome.setdefault(chromosome, []).append(
            (max(1, tss - window_bp), tss + window_bp)
        )

    merged = {
        chromosome: merge_intervals(intervals)
        for chromosome, intervals in by_chromosome.items()
    }
    audit = [
        {
            "chr": chromosome,
            "region_start": start,
            "region_end": end,
        }
        for chromosome in sorted(merged, key=int)
        for start, end in merged[chromosome]
    ]
    return merged, audit


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--candidate-map", type=Path, default=DEFAULT_CANDIDATES)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--window-bp", type=int, default=2_000_000)
    parser.add_argument("--access-date", default=date.today().isoformat())
    args = parser.parse_args()

    args.input = resolve_project_path(args.input)
    args.candidate_map = resolve_project_path(args.candidate_map)
    args.output = resolve_project_path(args.output)
    args.manifest = resolve_project_path(args.manifest)

    marker = PROJECT_ROOT / "analysis" / "00_setup" / "analysis_lock_v1.md"
    if not marker.exists():
        raise RuntimeError("Run the Week 24 filter from the project root.")
    if not args.input.exists():
        raise RuntimeError(f"Input GWAS file is missing: {args.input}")

    regions, region_audit = load_regions(args.candidate_map, args.window_bp)
    input_sha256 = sha256_file(args.input)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.manifest.parent.mkdir(parents=True, exist_ok=True)

    total_rows = 0
    selected_rows = 0
    invalid_position_rows = 0
    with gzip.open(args.input, "rt", encoding="utf-8", newline="") as source:
        reader = csv.reader(source, delimiter="\t")
        header = next(reader)
        missing = [field for field in OUTPUT_FIELDS if field not in header]
        if missing:
            raise RuntimeError(f"GWAS header is missing fields: {missing}")
        indexes = [header.index(field) for field in OUTPUT_FIELDS]
        chromosome_index = header.index("hm_chrom")
        position_index = header.index("hm_pos")

        with gzip.open(args.output, "wt", encoding="utf-8", newline="") as target:
            writer = csv.writer(
                target,
                delimiter="\t",
                lineterminator="\n",
            )
            writer.writerow(OUTPUT_FIELDS)
            for values in reader:
                total_rows += 1
                chromosome = values[chromosome_index]
                candidate_intervals = regions.get(chromosome)
                if not candidate_intervals:
                    continue
                try:
                    position = int(values[position_index])
                except ValueError:
                    invalid_position_rows += 1
                    continue
                if not any(
                    start <= position <= end
                    for start, end in candidate_intervals
                ):
                    continue
                writer.writerow([values[index] for index in indexes])
                selected_rows += 1

    manifest = {
        "resource": "GCST011887_candidate_region_subset",
        "input_path": str(args.input.relative_to(PROJECT_ROOT)),
        "input_bytes": args.input.stat().st_size,
        "input_sha256": input_sha256,
        "candidate_map_path": str(args.candidate_map.relative_to(PROJECT_ROOT)),
        "candidate_map_sha256": sha256_file(args.candidate_map),
        "selection_window_bp": args.window_bp,
        "merged_region_count": len(region_audit),
        "regions": region_audit,
        "input_rows": total_rows,
        "selected_rows": selected_rows,
        "invalid_position_rows": invalid_position_rows,
        "output_path": str(args.output.relative_to(PROJECT_ROOT)),
        "output_bytes": args.output.stat().st_size,
        "output_sha256": sha256_file(args.output),
        "access_date": args.access_date,
        "streaming": True,
    }
    with args.manifest.open("w", encoding="utf-8") as handle:
        json.dump(manifest, handle, indent=2, ensure_ascii=False)
        handle.write("\n")

    print(f"Input rows: {total_rows}")
    print(f"Selected rows: {selected_rows}")
    print(f"Merged regions: {len(region_audit)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
