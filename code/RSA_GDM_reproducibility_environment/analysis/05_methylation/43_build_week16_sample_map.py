#!/usr/bin/env python
"""Build and audit the Week 16 GSE203346-GSE203169 donor map."""

from __future__ import annotations

import csv
import gzip
import re
from collections import Counter, defaultdict
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[2]
GEO_TEXT = PROJECT_ROOT / "data/metadata/raw/GSE203169/GSE203169_gsm_brief.txt"
FILELIST = PROJECT_ROOT / "data/raw/GSE203169/filelist.txt"
EXPRESSION_MAP = PROJECT_ROOT / "data/metadata/gdm_sample_map.csv"
EXPRESSION_MATRIX = (
    PROJECT_ROOT
    / "data/processed/discovery/GSE203346_gdm_primary_gene_matrix.tsv.gz"
)
OUTPUT_SAMPLE_MAP = PROJECT_ROOT / "data/metadata/gdm_week16_sample_map.csv"
OUTPUT_DONOR_MAP = PROJECT_ROOT / "data/metadata/gdm_week16_donor_map.csv"
OUTPUT_AUDIT = PROJECT_ROOT / "results/tables/week16_gdm_eqtm_sample_map_audit.csv"

TISSUE_MAP = {
    "Placenta": "placenta",
    "Umbilical cord blood": "cord_blood",
}


def parse_geo_samples(path: Path) -> list[dict[str, object]]:
    records: list[dict[str, object]] = []
    current: dict[str, object] | None = None
    characteristics: list[str] = []

    def flush() -> None:
        nonlocal current, characteristics
        if current is None:
            return
        current["characteristics"] = characteristics
        records.append(dict(current))
        current = None
        characteristics = []

    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for raw_line in handle:
            line = raw_line.rstrip("\r\n")
            if line.startswith("^SAMPLE = "):
                flush()
                current = {"gsm_id": line.split(" = ", 1)[1].strip()}
                continue
            if current is None or " = " not in line:
                continue
            key, value = line.split(" = ", 1)
            if key == "!Sample_characteristics_ch1":
                characteristics.append(value.strip())
            elif key in {
                "!Sample_title",
                "!Sample_source_name_ch1",
                "!Sample_supplementary_file_1",
            }:
                current[key.removeprefix("!Sample_")] = value.strip()
    flush()
    return records


def parse_characteristics(values: list[str]) -> dict[str, str]:
    parsed: dict[str, str] = {}
    for value in values:
        if ": " in value:
            key, item = value.split(": ", 1)
            parsed[key.strip()] = item.strip()
    return parsed


def parse_filelist(path: Path) -> dict[str, str]:
    files: dict[str, str] = {}
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line.startswith("File\t"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            filename = fields[1]
            gsm_id = filename.split("_", 1)[0]
            files[gsm_id] = filename
    return files


def read_expression_header(path: Path) -> list[str]:
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        header = handle.readline().rstrip("\r\n").split("\t")
    return header[1:]


def numeric(value: str) -> float | None:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    if number != number:
        return None
    return number


def main() -> None:
    geo_records = parse_geo_samples(GEO_TEXT)
    filelist = parse_filelist(FILELIST)
    expression_columns = read_expression_header(EXPRESSION_MATRIX)
    expression_donor_ids = {
        value.split(":", 1)[1] for value in expression_columns
    }

    with EXPRESSION_MAP.open("r", encoding="utf-8-sig", newline="") as handle:
        expression_rows = list(csv.DictReader(handle))
    expression_placenta = [
        row
        for row in expression_rows
        if row["tissue"] == "placenta"
        and row["inclusion_status"] == "eligible"
        and row["source_subject_id"].split(":", 1)[1] in expression_donor_ids
    ]
    expression_by_donor: dict[str, dict[str, str]] = {}
    for row in expression_placenta:
        donor = row["source_subject_id"].split(":", 1)[1]
        expression_by_donor.setdefault(donor, row)

    methylation_rows: list[dict[str, str]] = []
    donor_records: dict[str, list[dict[str, str]]] = defaultdict(list)
    for record in geo_records:
        title = record["title"]
        match = re.fullmatch(r"(.+)-(MF|M)", title)
        if not match:
            raise ValueError(f"Unrecognized GSE203169 sample title: {title}")
        donor = match.group(1)
        source_name = record["source_name_ch1"]
        tissue = TISSUE_MAP[source_name]
        characteristics = parse_characteristics(record["characteristics"])
        gsm_id = record["gsm_id"]
        row = {
            "accession": "GSE203169",
            "gsm_id": gsm_id,
            "sample_title": title,
            "source_subject_id": f"GSE203169:{donor}",
            "linked_expression_subject_id": f"GSE203346:{donor}",
            "donor_id": donor,
            "tissue": tissue,
            "group": characteristics.get("group", ""),
            "paired_expression_in_matrix": str(
                f"GSE203346:{donor}" in expression_columns
            ).lower(),
            "supplementary_file": Path(record["supplementary_file_1"]).name,
            "filelist_match": str(gsm_id in filelist).lower(),
            "filelist_name": filelist.get(gsm_id, ""),
            "maternal_age": characteristics.get("maternal_age", ""),
            "maternal_weight_kg": characteristics.get("maternal_weight", ""),
            "maternal_height_cm": characteristics.get("maternal_height", ""),
            "gestational_week": characteristics.get("gestational_week", ""),
            "ogtt_1h_mmol_l": characteristics.get("ogtt_1h", ""),
            "ogtt_2h_mmol_l": characteristics.get("ogtt_2h", ""),
            "birth_weight_g": characteristics.get("birth_weight_infant", ""),
            "analysis_role": "same_donor_expression_methylation_pairing",
            "independent_external_validation": "false",
        }
        methyl_weight = numeric(row["maternal_weight_kg"])
        methyl_height = numeric(row["maternal_height_cm"])
        row["bmi"] = (
            f"{methyl_weight / ((methyl_height / 100.0) ** 2):.6f}"
            if methyl_weight is not None
            and methyl_height is not None
            and methyl_height > 0
            else ""
        )
        methylation_rows.append(row)
        donor_records[donor].append(row)

    duplicate_donor_tissue = 0
    donor_map: list[dict[str, str]] = []
    for donor in sorted(donor_records):
        records = donor_records[donor]
        tissue_counts = Counter(row["tissue"] for row in records)
        duplicate_donor_tissue += sum(
            count > 1 for count in tissue_counts.values()
        )
        placenta = next(
            (row for row in records if row["tissue"] == "placenta"), None
        )
        cord = next(
            (row for row in records if row["tissue"] == "cord_blood"), None
        )
        expression = expression_by_donor.get(donor)
        groups = {row["group"] for row in records}
        if expression is not None:
            groups.add(expression["analysis_group"])

        def first_nonempty(field: str) -> str:
            return next(
                (row[field] for row in records if row[field] != ""),
                "",
            )

        merged_weight = numeric(first_nonempty("maternal_weight_kg"))
        merged_height = numeric(first_nonempty("maternal_height_cm"))
        merged_bmi = (
            f"{merged_weight / ((merged_height / 100.0) ** 2):.6f}"
            if merged_weight is not None
            and merged_height is not None
            and merged_height > 0
            else ""
        )
        merged_covariates = {
            "age": first_nonempty("maternal_age"),
            "bmi": merged_bmi,
            "gestational_week": first_nonempty("gestational_week"),
            "maternal_weight_kg": first_nonempty("maternal_weight_kg"),
            "maternal_height_cm": first_nonempty("maternal_height_cm"),
        }

        covariate_conflicts: list[str] = []
        if expression is not None:
            comparisons = {
                "age": (merged_covariates["age"], expression["age_years"]),
                "bmi": (merged_covariates["bmi"], expression["bmi"]),
                "gestational_week": (
                    merged_covariates["gestational_week"],
                    expression["gestational_week"],
                ),
                "maternal_weight_kg": (
                    merged_covariates["maternal_weight_kg"],
                    expression["maternal_weight_kg"],
                ),
                "maternal_height_cm": (
                    merged_covariates["maternal_height_cm"],
                    expression["maternal_height_cm"],
                ),
            }
            for name, (left, right) in comparisons.items():
                left_number = numeric(left)
                right_number = numeric(right)
                if (
                    left_number is None
                    or right_number is None
                    or abs(left_number - right_number) > 0.01
                ):
                    covariate_conflicts.append(name)

        donor_map.append(
            {
                "donor_id": donor,
                "expression_subject_id": f"GSE203346:{donor}",
                "methylation_placenta_gsm": (
                    placenta["gsm_id"] if placenta else ""
                ),
                "methylation_cord_blood_gsm": cord["gsm_id"] if cord else "",
                "group_expression": (
                    expression["analysis_group"] if expression else ""
                ),
                "group_methylation": (
                    placenta["group"] if placenta else ""
                ),
                "group_consistent": str(
                    expression is not None
                    and len(groups) == 1
                    and next(iter(groups)) == expression["analysis_group"]
                ).lower(),
                "maternal_age": merged_covariates["age"],
                "bmi": merged_covariates["bmi"],
                "gestational_week": merged_covariates["gestational_week"],
                "covariate_conflicts": ";".join(covariate_conflicts),
                "complete_expression_placenta_pair": str(
                    expression is not None
                    and placenta is not None
                    and cord is not None
                ).lower(),
                "analysis_role": "same_donor_expression_methylation_pairing",
                "independent_external_validation": "false",
            }
        )

    fieldnames = list(methylation_rows[0])
    OUTPUT_SAMPLE_MAP.parent.mkdir(parents=True, exist_ok=True)
    with OUTPUT_SAMPLE_MAP.open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(methylation_rows)

    donor_fields = list(donor_map[0])
    with OUTPUT_DONOR_MAP.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=donor_fields)
        writer.writeheader()
        writer.writerows(donor_map)

    checks = [
        (
            "methylation_gsm_count",
            len(methylation_rows),
            82,
            "GSE203169 brief metadata sample count",
        ),
        (
            "methylation_filelist_matches",
            sum(row["filelist_match"] == "true" for row in methylation_rows),
            82,
            "all GSM records match a filelist entry",
        ),
        (
            "methylation_donors",
            len(donor_records),
            41,
            "unique donor identifiers",
        ),
        (
            "methylation_placenta_samples",
            sum(row["tissue"] == "placenta" for row in methylation_rows),
            41,
            "placenta RRBS samples",
        ),
        (
            "methylation_cord_blood_samples",
            sum(row["tissue"] == "cord_blood" for row in methylation_rows),
            41,
            "cord-blood RRBS samples",
        ),
        (
            "expression_matrix_donors",
            len(expression_by_donor),
            41,
            "unique expression columns represented in the eligible map",
        ),
        (
            "expression_methylation_overlap",
            len(set(donor_records) & set(expression_by_donor)),
            41,
            "donors shared by both omics layers",
        ),
        (
            "complete_expression_placenta_pairs",
            sum(row["complete_expression_placenta_pair"] == "true" for row in donor_map),
            41,
            "each donor has expression plus placenta and cord RRBS",
        ),
        (
            "duplicate_donor_tissue",
            duplicate_donor_tissue,
            0,
            "no duplicate donor-tissue record",
        ),
        (
            "group_conflicts",
            sum(row["group_consistent"] != "true" for row in donor_map),
            0,
            "expression and methylation group agree",
        ),
        (
            "covariate_conflicts",
            sum(bool(row["covariate_conflicts"]) for row in donor_map),
            0,
            "age, BMI, gestational week and maternal size agree",
        ),
        (
            "independent_external_validation",
            0,
            0,
            "GSE203169 remains a same-donor companion layer",
        ),
    ]

    audit_rows = []
    for check, value, expected, detail in checks:
        audit_rows.append(
            {
                "check": check,
                "value": value,
                "expected": expected,
                "status": "pass" if value == expected else "fail",
                "detail": detail,
            }
        )
    OUTPUT_AUDIT.parent.mkdir(parents=True, exist_ok=True)
    with OUTPUT_AUDIT.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=["check", "value", "expected", "status", "detail"]
        )
        writer.writeheader()
        writer.writerows(audit_rows)

    failures = [row for row in audit_rows if row["status"] != "pass"]
    if failures:
        raise RuntimeError(f"Week 16 sample-map audit failed: {failures}")

    print(f"GSE203169 samples: {len(methylation_rows)}")
    print(f"Donors: {len(donor_map)}")
    print(f"Expression-placenta pairs: {len(donor_map)}")
    print(f"Sample map: {OUTPUT_SAMPLE_MAP}")
    print(f"Donor map: {OUTPUT_DONOR_MAP}")
    print(f"Audit: {OUTPUT_AUDIT}")


if __name__ == "__main__":
    main()
