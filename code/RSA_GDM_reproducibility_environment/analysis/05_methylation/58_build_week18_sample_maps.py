#!/usr/bin/env python
"""Build Week 18 RPL methylation sample maps and platform annotations."""

from __future__ import annotations

import csv
import gzip
import re
from pathlib import Path

import numpy as np
import pandas as pd


PROJECT_ROOT = Path(__file__).resolve().parents[2]
RAW_DIR = PROJECT_ROOT / "data/raw"
METADATA_DIR = PROJECT_ROOT / "data/metadata"
PROCESSED_DIR = PROJECT_ROOT / "data/processed/week18/annotation"
TABLE_DIR = PROJECT_ROOT / "results/tables"

SERIES_MATRICES = {
    "GSE198700": RAW_DIR
    / "GSE198700/GSE198700_series_matrix.txt.gz",
    "GSE43256": RAW_DIR
    / "GSE43256/GSE43256_series_matrix.txt.gz",
    "GSE113600": RAW_DIR
    / "GSE113600/GSE113600_series_matrix.txt.gz",
}

SIGNAL_MATRICES = {
    "GSE198700": RAW_DIR
    / "GSE198700/GSE198700_unmethylated_methylated_signal_intensity.txt.gz",
    "GSE43256": RAW_DIR
    / "GSE43256/GSE43256_methylated_unmethylated_signals.txt.gz",
    "GSE113600": RAW_DIR / "GSE113600/GSE113600_signals.csv.gz",
}

PLATFORM_MANIFESTS = {
    "GPL13534": RAW_DIR
    / "reference/geo/GPL13534_HumanMethylation450_15017482_v.1.1.csv.gz",
    "GPL8490": RAW_DIR
    / "reference/geo/GPL8490_HumanMethylation27_270596_v.1.2.csv.gz",
}


def read_csv_utf8(path: Path, **kwargs: object) -> pd.DataFrame:
    return pd.read_csv(path, encoding="utf-8-sig", **kwargs)


def write_csv_utf8(frame: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, index=False, encoding="utf-8-sig", lineterminator="\n")


def parse_series_matrix(path: Path) -> dict[str, list[str]]:
    attributes: dict[str, list[str]] = {}
    with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as handle:
        for line in handle:
            if not line.startswith("!Sample_"):
                continue
            row = next(csv.reader([line.rstrip("\n")], delimiter="\t"))
            key = row[0]
            values = [value.strip() for value in row[1:]]
            attributes.setdefault(key, []).append(values)
    return attributes


def flattened_characteristics(
    attributes: dict[str, list[str]],
    sample_index: int,
) -> dict[str, str]:
    output: dict[str, str] = {}
    for block in attributes.get("!Sample_characteristics_ch1", []):
        value = block[sample_index] if sample_index < len(block) else ""
        for field in value.split(";"):
            if ":" not in field:
                continue
            key, item = field.split(":", 1)
            output[key.strip().lower()] = item.strip()
    return output


def signal_header_columns(path: Path) -> list[str]:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            row = next(csv.reader([line.rstrip("\n")]))
            if not row:
                continue
            if path.suffix == ".csv":
                return [value.strip() for value in row]
            columns = row[0].split("\t")
            if columns and columns[0] in {"ID_REF", "ID_REF "}:
                return [column.strip() for column in columns if column.strip()]
    raise ValueError(f"No signal header found in {path}")


def build_gse198700() -> tuple[pd.DataFrame, pd.DataFrame]:
    attributes = parse_series_matrix(SERIES_MATRICES["GSE198700"])
    gsm = attributes["!Sample_geo_accession"][0]
    titles = attributes["!Sample_title"][0]
    sources = attributes["!Sample_source_name_ch1"][0]
    descriptions = attributes["!Sample_description"][0]

    if not (len(gsm) == len(titles) == len(sources) == len(descriptions) == 20):
        raise ValueError("GSE198700 metadata arrays do not each contain 20 samples.")

    rows: list[dict[str, object]] = []
    for index, sample_gsm in enumerate(gsm):
        text = " | ".join(
            [titles[index], sources[index], descriptions[index]]
        ).lower()
        if "chorionic villi" in text:
            tissue = "chorionic_villi"
        elif "decidua" in text:
            tissue = "decidua"
        else:
            raise ValueError(f"GSE198700 tissue is ambiguous: {text}")

        if "recurrent miscarriage" in text:
            disease_group = "RPL"
            subject_prefix = "RM"
        elif "artificial abortion control" in text:
            disease_group = "Control"
            subject_prefix = "AA"
        else:
            raise ValueError(f"GSE198700 group is ambiguous: {text}")

        match = re.search(r"(?:patient|control)\s+(\d+)", text)
        if match is None:
            raise ValueError(f"GSE198700 subject number is missing: {text}")
        subject_id = f"GSE198700_{subject_prefix}{int(match.group(1)):02d}"

        rows.append(
            {
                "dataset": "GSE198700",
                "gsm": sample_gsm,
                "title": titles[index],
                "subject_id": subject_id,
                "disease_group": disease_group,
                "tissue": tissue,
                "subject_tissue_key": f"{subject_id}|{tissue}",
                "signal_sample_key": f"SAMPLE {index + 1}",
                "analysis_role": (
                    "primary_chorionic_villi"
                    if tissue == "chorionic_villi"
                    else "paired_decidua_secondary"
                ),
                "pairing_unit": "subject",
                "mapping_status": "mapped",
            }
        )

    sample_map = pd.DataFrame(rows)
    if sample_map["gsm"].nunique() != 20:
        raise ValueError("GSE198700 GSM identifiers are not unique.")
    if sample_map["subject_id"].nunique() != 10:
        raise ValueError("GSE198700 must contain exactly 10 subjects.")
    if sample_map["subject_tissue_key"].nunique() != 20:
        raise ValueError("GSE198700 subject-tissue keys are not unique.")

    subject_counts = sample_map.groupby("subject_id").size()
    tissue_counts = sample_map.groupby(["disease_group", "tissue"]).size()
    checks = [
        ("samples", 20, len(sample_map)),
        ("unique_gsm", 20, sample_map["gsm"].nunique()),
        ("subjects", 10, sample_map["subject_id"].nunique()),
        ("subjects_with_two_tissues", 10, int((subject_counts == 2).sum())),
        ("rpl_villi", 5, int(tissue_counts.get(("RPL", "chorionic_villi"), 0))),
        ("control_villi", 5, int(tissue_counts.get(("Control", "chorionic_villi"), 0))),
        ("rpl_decidua", 5, int(tissue_counts.get(("RPL", "decidua"), 0))),
        ("control_decidua", 5, int(tissue_counts.get(("Control", "decidua"), 0))),
    ]
    audit = pd.DataFrame(
        [
            {
                "dataset": "GSE198700",
                "check": check,
                "value": value,
                "expected": expected,
                "status": "pass" if value == expected else "fail",
            }
            for check, expected, value in checks
        ]
    )
    if (audit["status"] != "pass").any():
        raise ValueError("GSE198700 sample-map audit failed.")
    return sample_map, audit


def build_gse43256() -> tuple[pd.DataFrame, pd.DataFrame]:
    attributes = parse_series_matrix(SERIES_MATRICES["GSE43256"])
    gsm = attributes["!Sample_geo_accession"][0]
    titles = attributes["!Sample_title"][0]
    descriptions = attributes["!Sample_description"][0]
    if not (len(gsm) == len(titles) == len(descriptions) == 20):
        raise ValueError("GSE43256 metadata arrays do not each contain 20 samples.")

    signal_columns = signal_header_columns(SIGNAL_MATRICES["GSE43256"])
    signal_subjects = {
        column.rsplit(".", 1)[0]
        for column in signal_columns
        if column.endswith((".Signal_A", ".Signal_B", ".Detection Pval"))
    }

    rows: list[dict[str, object]] = []
    for index, sample_gsm in enumerate(gsm):
        characteristics = flattened_characteristics(attributes, index)
        outcome = characteristics.get("pregnancy outcome", "").lower()
        title = titles[index].lower()
        if outcome == "elective termination" or "elective termination" in title:
            disease_group = "Control"
        elif outcome == "miscarriage" or "miscarriage" in title:
            disease_group = "RPL"
        else:
            raise ValueError(f"GSE43256 group is ambiguous: {titles[index]}")

        subject_id = descriptions[index].split(";")[0].strip()
        if not subject_id or subject_id not in signal_subjects:
            raise ValueError(
                f"GSE43256 sample description {subject_id!r} is absent from signals."
            )
        sex = characteristics.get("gender", "")
        gestational_age_text = characteristics.get("gestational age", "")
        gestational_age = (
            float(re.search(r"[\d.]+", gestational_age_text).group())
            if re.search(r"[\d.]+", gestational_age_text)
            else np.nan
        )
        rows.append(
            {
                "dataset": "GSE43256",
                "gsm": sample_gsm,
                "title": titles[index],
                "subject_id": f"GSE43256_{subject_id}",
                "disease_group": disease_group,
                "tissue": "chorionic_villi",
                "fetal_sex": sex.lower(),
                "gestational_age_weeks": gestational_age,
                "karyotype": characteristics.get("karyotype", ""),
                "signal_subject_key": subject_id,
                "analysis_role": "external_cpg_direction_support",
                "pairing_unit": "subject",
                "mapping_status": "mapped",
            }
        )

    sample_map = pd.DataFrame(rows)
    checks = [
        ("samples", 20, len(sample_map)),
        ("unique_gsm", 20, sample_map["gsm"].nunique()),
        ("unique_subjects", 20, sample_map["subject_id"].nunique()),
        ("rpl", 10, int((sample_map["disease_group"] == "RPL").sum())),
        ("control", 10, int((sample_map["disease_group"] == "Control").sum())),
        ("karyotype_normal", 20, int((sample_map["karyotype"] == "normal").sum())),
        ("signal_subjects", 20, len(signal_subjects)),
        (
            "gestational_age_available",
            10,
            int(sample_map["gestational_age_weeks"].notna().sum()),
        ),
    ]
    audit = pd.DataFrame(
        [
            {
                "dataset": "GSE43256",
                "check": check,
                "value": value,
                "expected": expected,
                "status": "pass" if value == expected else "fail",
            }
            for check, expected, value in checks
        ]
    )
    if (audit["status"] != "pass").any():
        raise ValueError("GSE43256 sample-map audit failed.")
    return sample_map, audit


def build_gse113600() -> tuple[pd.DataFrame, pd.DataFrame]:
    attributes = parse_series_matrix(SERIES_MATRICES["GSE113600"])
    gsm = attributes["!Sample_geo_accession"][0]
    titles = attributes["!Sample_title"][0]
    if not (len(gsm) == len(titles) == 6):
        raise ValueError("GSE113600 metadata arrays do not each contain 6 samples.")

    rows: list[dict[str, object]] = []
    counters = {"Control": 0, "RPL": 0}
    for index, sample_gsm in enumerate(gsm):
        title = titles[index].lower()
        characteristics = flattened_characteristics(attributes, index)
        condition = characteristics.get("condition", "").lower()
        if "recurrent spontaneous abortion" in condition or "recurrent spontaneous abortion" in title:
            disease_group = "RPL"
        elif "induced abortion" in condition or "induced abortion" in title:
            disease_group = "Control"
        else:
            raise ValueError(f"GSE113600 group is ambiguous: {titles[index]}")
        counters[disease_group] += 1
        prefix = "RPL" if disease_group == "RPL" else "Control"
        rows.append(
            {
                "dataset": "GSE113600",
                "gsm": sample_gsm,
                "title": titles[index],
                "subject_id": f"GSE113600_{prefix}{counters[disease_group]:02d}",
                "disease_group": disease_group,
                "tissue": "decidua",
                "signal_sample_key": f"SAMPLE {index + 1}",
                "analysis_role": "descriptive_only",
                "pairing_unit": "sample",
                "mapping_status": "mapped",
            }
        )
    sample_map = pd.DataFrame(rows)
    checks = [
        ("samples", 6, len(sample_map)),
        ("unique_gsm", 6, sample_map["gsm"].nunique()),
        ("rpl", 4, int((sample_map["disease_group"] == "RPL").sum())),
        ("control", 2, int((sample_map["disease_group"] == "Control").sum())),
        ("decidua", 6, int((sample_map["tissue"] == "decidua").sum())),
    ]
    audit = pd.DataFrame(
        [
            {
                "dataset": "GSE113600",
                "check": check,
                "value": value,
                "expected": expected,
                "status": "pass" if value == expected else "fail",
            }
            for check, expected, value in checks
        ]
    )
    if (audit["status"] != "pass").any():
        raise ValueError("GSE113600 sample-map audit failed.")
    return sample_map, audit


def build_annotation(
    path: Path,
    platform: str,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    manifest = pd.read_csv(
        path,
        skiprows=7,
        low_memory=False,
        encoding="utf-8-sig",
    )
    if platform == "GPL13534":
        required = [
            "IlmnID",
            "CHR",
            "MAPINFO",
            "Genome_Build",
            "UCSC_RefGene_Name",
            "UCSC_RefGene_Group",
        ]
        if not set(required).issubset(manifest.columns):
            raise ValueError("GPL13534 manifest schema is incomplete.")
        frame = manifest[
            [
                "IlmnID",
                "CHR",
                "MAPINFO",
                "Genome_Build",
                "UCSC_RefGene_Name",
                "UCSC_RefGene_Group",
            ]
        ].copy()
        frame.columns = [
            "probe_id",
            "chr",
            "pos",
            "coordinate_build",
            "gene_symbols",
            "gene_regions",
        ]
    elif platform == "GPL8490":
        required = [
            "IlmnID",
            "Chr",
            "MapInfo",
            "GenomeBuild",
            "Symbol",
            "Distance_to_TSS",
        ]
        if not set(required).issubset(manifest.columns):
            raise ValueError("GPL8490 manifest schema is incomplete.")
        frame = manifest[
            [
                "IlmnID",
                "Chr",
                "MapInfo",
                "GenomeBuild",
                "Symbol",
                "Distance_to_TSS",
            ]
        ].copy()
        frame.columns = [
            "probe_id",
            "chr",
            "pos",
            "coordinate_build",
            "gene_symbols",
            "distance_to_tss",
        ]
        frame["gene_regions"] = frame["distance_to_tss"].map(
            lambda value: "" if pd.isna(value) else f"TSS_distance_{int(value)}"
        )
        frame = frame[
            [
                "probe_id",
                "chr",
                "pos",
                "coordinate_build",
                "gene_symbols",
                "gene_regions",
            ]
        ]
    else:
        raise ValueError(f"Unsupported platform: {platform}")

    frame["probe_id"] = frame["probe_id"].astype(str).str.strip()
    frame["chr"] = frame["chr"].astype(str).str.strip().str.replace("chr", "", regex=False)
    frame["pos"] = pd.to_numeric(frame["pos"], errors="coerce")
    frame["gene_symbols"] = frame["gene_symbols"].fillna("").astype(str)
    frame["gene_regions"] = frame["gene_regions"].fillna("").astype(str)
    frame = frame[
        frame["probe_id"].str.startswith("cg")
        & frame["chr"].isin([str(value) for value in range(1, 23)])
        & frame["pos"].notna()
    ].copy()
    frame["pos"] = frame["pos"].astype(np.int64)
    frame["chr_num"] = frame["chr"].astype(int)
    frame = frame.drop_duplicates("probe_id", keep="first").sort_values(
        ["chr_num", "pos", "probe_id"]
    )
    frame = frame.drop(columns=["chr_num"])
    output = PROCESSED_DIR / f"{platform.lower()}_annotation.tsv.gz"
    output.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(output, sep="\t", index=False, compression="gzip")

    audit = pd.DataFrame(
        [
            {
                "platform": platform,
                "check": "manifest_rows",
                "value": len(manifest),
                "status": "pass" if len(manifest) > 0 else "fail",
            },
            {
                "platform": platform,
                "check": "autosomal_unique_probes",
                "value": frame["probe_id"].nunique(),
                "status": "pass" if frame["probe_id"].nunique() > 20_000 else "fail",
            },
            {
                "platform": platform,
                "check": "coordinate_build_recorded",
                "value": ";".join(sorted(frame["coordinate_build"].astype(str).unique())),
                "status": (
                    "pass"
                    if frame["coordinate_build"].notna().all()
                    else "fail"
                ),
            },
        ]
    )
    if (audit["status"] != "pass").any():
        raise ValueError(f"{platform} annotation audit failed.")
    return frame, audit


def main() -> None:
    METADATA_DIR.mkdir(parents=True, exist_ok=True)
    TABLE_DIR.mkdir(parents=True, exist_ok=True)

    sample_results = {
        "GSE198700": build_gse198700(),
        "GSE43256": build_gse43256(),
        "GSE113600": build_gse113600(),
    }
    for dataset, (sample_map, audit) in sample_results.items():
        write_csv_utf8(
            sample_map,
            METADATA_DIR / f"{dataset.lower()}_sample_map.csv",
        )
        write_csv_utf8(
            audit,
            TABLE_DIR / f"week18_{dataset.lower()}_sample_map_audit.csv",
        )

    annotation_audits: list[pd.DataFrame] = []
    for platform, path in PLATFORM_MANIFESTS.items():
        frame, audit = build_annotation(path, platform)
        annotation_audits.append(audit)
        print(f"{platform}: {len(frame):,} autosomal CpG probes")
    write_csv_utf8(
        pd.concat(annotation_audits, ignore_index=True),
        TABLE_DIR / "week18_platform_annotation_audit.csv",
    )

    print("Week 18 sample maps and annotations built")
    print("GSE198700: 10 subjects / 20 paired tissues")
    print("GSE43256: 10 RPL / 10 Control")
    print("GSE113600: 4 RPL / 2 Control descriptive only")


if __name__ == "__main__":
    main()
