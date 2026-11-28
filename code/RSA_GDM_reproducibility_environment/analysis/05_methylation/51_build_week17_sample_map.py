#!/usr/bin/env python
"""Build and audit the GSE200659 sample map from GEO GSM metadata."""

from __future__ import annotations

import re
from pathlib import Path

import pandas as pd


PROJECT_ROOT = Path(__file__).resolve().parents[2]
GSM_BRIEF = (
    PROJECT_ROOT
    / "data/metadata/raw/GSE200659/GSE200659_gsm_brief.txt"
)
SAMPLE_MAP = PROJECT_ROOT / "data/metadata/gse200659_sample_map.csv"
SAMPLE_AUDIT = (
    PROJECT_ROOT / "results/tables/week17_gse200659_sample_map_audit.csv"
)


def write_csv_utf8(frame: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, index=False, encoding="utf-8-sig", lineterminator="\n")


def parse_characteristics(lines: list[str]) -> dict[str, str]:
    values: dict[str, str] = {}
    for line in lines:
        key, separator, value = line.partition(":")
        if not separator:
            raise ValueError(f"Malformed sample characteristic: {line}")
        values[key.strip().lower()] = value.strip()
    return values


def parse_gsm_brief(path: Path) -> pd.DataFrame:
    text = path.read_text(encoding="utf-8")
    blocks = re.split(r"(?m)^\^SAMPLE = ", text)[1:]
    records: list[dict[str, object]] = []
    for block in blocks:
        gsm_match = re.search(r"^!Sample_geo_accession = (.+)$", block, re.MULTILINE)
        title_match = re.search(r"^!Sample_title = (.+)$", block, re.MULTILINE)
        platform_match = re.search(
            r"^!Sample_platform_id = (.+)$", block, re.MULTILINE
        )
        tissue_match = re.search(
            r"^!Sample_source_name_ch1 = (.+)$", block, re.MULTILINE
        )
        if not all((gsm_match, title_match, platform_match, tissue_match)):
            raise ValueError("One or more required GSM fields are missing.")

        title = title_match.group(1).strip()
        id_match = re.search(r"\[([^\]]+)\]\s*$", title)
        if id_match is None:
            raise ValueError(f"Matrix identifier is missing from title: {title}")
        matrix_column = id_match.group(1).strip()

        characteristics = parse_characteristics(
            re.findall(
                r"^!Sample_characteristics_ch1 = (.+)$", block, re.MULTILINE
            )
        )
        title_group = "GDM" if "_GDM_Yes_" in title else "Control"
        group = (
            "GDM"
            if characteristics.get("gestational diabetes", "").lower() == "yes"
            else "Control"
        )
        if group != title_group:
            raise ValueError(f"Group conflict between title and metadata: {title}")

        records.append(
            {
                "matrix_column": matrix_column,
                "sample_title": title,
                "gsm_id": gsm_match.group(1).strip(),
                "platform": platform_match.group(1).strip(),
                "tissue": tissue_match.group(1).strip(),
                "group": group,
                "group_code": 1 if group == "GDM" else 0,
                "fetal_sex": characteristics["sex"],
                "sex_code": 1 if characteristics["sex"].lower() == "male" else 0,
                "maternal_age": float(characteristics["maternal age"]),
                "bmi": float(
                    characteristics["pre-pregnancy body mass index"]
                ),
                "primiparity": characteristics["primiparity"],
                "primiparity_code": (
                    1 if characteristics["primiparity"].lower() == "yes" else 0
                ),
                "delivery_mode": characteristics["mode of delivery"],
                "delivery_code": (
                    1
                    if "c-section" in characteristics["mode of delivery"].lower()
                    else 0
                ),
                "gestational_age": float(
                    characteristics["gestational age at birth"]
                ),
                "slide": characteristics["slide"],
            }
        )
    return pd.DataFrame(records)


def build_audit(sample_map: pd.DataFrame) -> pd.DataFrame:
    required = [
        "matrix_column",
        "gsm_id",
        "group",
        "fetal_sex",
        "maternal_age",
        "bmi",
        "primiparity",
        "delivery_mode",
        "gestational_age",
        "slide",
    ]
    groups = sample_map["group"].value_counts().to_dict()
    checks = [
        (
            "sample_metadata_records",
            len(sample_map),
            60,
            len(sample_map) == 60,
            "GSM brief contains one block per included sample",
        ),
        (
            "unique_matrix_columns",
            sample_map["matrix_column"].nunique(),
            len(sample_map),
            sample_map["matrix_column"].is_unique,
            "matrix identifier in square brackets is unique",
        ),
        (
            "unique_gsm_ids",
            sample_map["gsm_id"].nunique(),
            len(sample_map),
            sample_map["gsm_id"].is_unique,
            "one GEO sample accession per participant",
        ),
        (
            "gdm_samples",
            groups.get("GDM", 0),
            30,
            groups.get("GDM", 0) == 30,
            "GDM group count",
        ),
        (
            "control_samples",
            groups.get("Control", 0),
            30,
            groups.get("Control", 0) == 30,
            "Control group count",
        ),
        (
            "platform",
            sample_map["platform"].nunique(),
            1,
            sample_map["platform"].eq("GPL23976").all(),
            "all samples use EPIC GPL23976",
        ),
        (
            "tissue",
            sample_map["tissue"].nunique(),
            1,
            sample_map["tissue"].eq(
                "Placenta tissue from the fetal side"
            ).all(),
            "all samples are fetal-side placenta",
        ),
        (
            "missing_required_fields",
            int(sample_map[required].isna().sum().sum()),
            0,
            sample_map[required].notna().all().all(),
            "no required model covariate is missing",
        ),
        (
            "unique_slides",
            sample_map["slide"].nunique(),
            11,
            sample_map["slide"].nunique() == 11,
            "slide is retained as a categorical adjustment",
        ),
    ]
    return pd.DataFrame(
        [
            {
                "check": check,
                "value": value,
                "expected": expected,
                "status": "pass" if passed else "fail",
                "detail": detail,
            }
            for check, value, expected, passed, detail in checks
        ]
    )


def main() -> None:
    sample_map = parse_gsm_brief(GSM_BRIEF)
    audit = build_audit(sample_map)
    write_csv_utf8(sample_map, SAMPLE_MAP)
    write_csv_utf8(audit, SAMPLE_AUDIT)
    failures = audit.loc[audit["status"] != "pass"]
    if not failures.empty:
        raise RuntimeError(
            "GSE200659 sample-map audit failed:\n"
            + failures.to_string(index=False)
        )
    print(f"Built sample map: {SAMPLE_MAP}")
    print(f"Audit passed: {len(sample_map)} samples, 30 GDM / 30 Control")


if __name__ == "__main__":
    main()
