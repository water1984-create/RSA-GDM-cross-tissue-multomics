from __future__ import annotations

import argparse
import gzip
import hashlib
import math
import re
from collections import OrderedDict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler


PROJECT_ROOT = Path(__file__).resolve().parents[2]
RAW_ROOT = PROJECT_ROOT / "data" / "raw"
METADATA_ROOT = PROJECT_ROOT / "data" / "metadata"
RESULTS_ROOT = PROJECT_ROOT / "results" / "tables"
FIGURES_ROOT = PROJECT_ROOT / "figures"
PROCESSED_ROOT = PROJECT_ROOT / "data" / "processed" / "qc"
DOCS_ROOT = PROJECT_ROOT / "docs"

SEED = 20261114
MIN_DETECTED_FRACTION = 0.25
HVG_COUNT = 2_000
PCA_COMPONENTS = 5

DATASET_CONFIG = {
    "GSE165004": {
        "axis": "RPL",
        "role": "primary_discovery",
        "matrix": RAW_ROOT / "GSE165004" / "GSE165004_series_matrix.txt.gz",
        "loader": "series",
        "normalization": "Agilent background-corrected and limma quantile-normalized log2 expression",
    },
    "GSE183555": {
        "axis": "RPL",
        "role": "external_directional_replication",
        "matrix": RAW_ROOT / "GSE183555" / "GSE183555_endometrial_gland_raw_count_data.csv.gz",
        "loader": "csv_count",
        "normalization": "raw counts converted to log2(CPM+1) after 25% samples with CPM>=1",
    },
    "GSE65099": {
        "axis": "RPL",
        "role": "conditional_external_replication",
        "matrix": RAW_ROOT / "GSE65099" / "GSE65099_Lucas-Brosens_Processed_Data_TPMs.txt.gz",
        "loader": "gse65099_tpm",
        "normalization": "TPM converted to log2(TPM+1) after 25% samples with TPM>=1",
    },
    "GSE203346": {
        "axis": "GDM",
        "role": "primary_discovery",
        "matrix": RAW_ROOT / "GSE203346" / "GSE203346_Normalized_log2TPM_matrix.txt.gz",
        "loader": "gse203346",
        "normalization": "supplied log2(TPM+1), filtered at >=25% samples with expression>0",
    },
    "GSE70493": {
        "axis": "GDM",
        "role": "external_replication",
        "matrix": RAW_ROOT / "GSE70493" / "GSE70493_series_matrix.txt.gz",
        "loader": "series",
        "normalization": "Affymetrix RMA background correction, quantile normalization and log2 expression",
    },
}

DATASET_ORDER = ["GSE165004", "GSE183555", "GSE65099", "GSE203346", "GSE70493"]

APPROVED_REPLICATE_DECISION_DATE = "2026-11-15"
APPROVED_REPLICATE_DECISION_BY = "王婧"
WEEK4_ACCEPTANCE_ID = "W4-ACC-20261115-102233"
WEEK4_ACCEPTANCE_RECORDED_AT = "2026-11-15T10:22:33+08:00"
WEEK4_CONFIRMATION_DATE = "2026-11-15"
APPROVED_REPLICATE_SELECTION = {
    "GSE203346:17A020366:placenta": {
        "strategy": "A",
        "retained_gsm_ids": ("GSM6167370",),
        "omitted_gsm_ids": ("GSM6167371",),
        "rationale": (
            "保留技术表现更稳定的文库；GSM6167371 检出率约 0.735%，"
            "不进入供者级聚合。"
        ),
    },
    "GSE203346:17A031043:placenta": {
        "strategy": "A",
        "retained_gsm_ids": ("GSM6167387",),
        "omitted_gsm_ids": ("GSM6167388",),
        "rationale": (
            "保留技术表现更稳定的文库；GSM6167388 检出率约 0.155%，"
            "不进入供者级聚合。"
        ),
    },
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Week 4 P0 expression quality control.")
    parser.add_argument(
        "--project-root",
        type=Path,
        default=PROJECT_ROOT,
        help="Project root. Defaults to the repository containing this script.",
    )
    parser.add_argument(
        "--skip-matrices",
        action="store_true",
        help="Do not write regenerated gene-filtered expression matrices.",
    )
    return parser.parse_args()


def ensure_directories(project_root: Path) -> None:
    for path in (
        project_root / "results" / "tables",
        project_root / "figures",
        project_root / "data" / "processed" / "qc",
        project_root / "docs",
    ):
        path.mkdir(parents=True, exist_ok=True)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def read_series_metadata(path: Path) -> dict[str, list[str]]:
    metadata: dict[str, list[str]] = {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("!series_matrix_table_begin"):
                break
            if not line.startswith("!"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            key = fields[0]
            values = [value.strip().strip('"') for value in fields[1:] if value.strip().strip('"')]
            if values:
                metadata.setdefault(key, []).extend(values)
    return metadata


def read_series_matrix(path: Path) -> tuple[pd.DataFrame, dict[str, list[str]]]:
    metadata = read_series_metadata(path)
    with gzip.open(path, "rt", encoding="utf-8", errors="replace", newline="") as handle:
        for line in handle:
            if line.startswith("!series_matrix_table_begin"):
                break
        else:
            raise ValueError(f"series matrix table marker not found: {path}")

        header = [
            field.strip().strip('"')
            for field in next(handle).rstrip("\r\n").split("\t")
        ]
        frame = pd.read_csv(
            handle,
            sep="\t",
            header=None,
            names=header,
            index_col=0,
            dtype={header[0]: str},
            low_memory=False,
        )

    if frame.shape[1] != len(header) - 1:
        raise ValueError(
            f"series matrix header/data mismatch in {path}: "
            f"header={len(header) - 1}, data={frame.shape[1]}"
        )
    frame.index = frame.index.astype(str)
    frame = frame.apply(pd.to_numeric, errors="coerce")
    frame = frame.dropna(axis=1, how="all")
    return frame, metadata


def read_gse203346(path: Path) -> tuple[pd.DataFrame, dict[str, list[str]]]:
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        header_line = next(handle)
        header = re.split(r"\s+", header_line.strip())
        if not header or header[0] != "gene":
            raise ValueError(f"unexpected GSE203346 header: {header_line[:200]}")
        sample_names = header[1:]
        n_samples = len(sample_names)

        capacity = 70_000
        values = np.empty((capacity, n_samples), dtype=np.float32)
        feature_ids: list[str] = []
        symbols: list[str] = []
        row_count = 0

        for line_number, raw_line in enumerate(handle, start=2):
            line = raw_line.strip()
            if not line:
                continue
            fields = line.split()
            if len(fields) < n_samples + 1:
                raise ValueError(
                    f"GSE203346 line {line_number} has {len(fields)} fields; "
                    f"expected at least {n_samples + 1}"
                )
            if row_count >= values.shape[0]:
                values = np.vstack((values, np.empty_like(values)))
            values[row_count] = np.asarray(fields[-n_samples:], dtype=np.float32)
            feature_ids.append(fields[0])
            symbols.append(" ".join(fields[1:-n_samples]))
            row_count += 1

    frame = pd.DataFrame(
        values[:row_count],
        index=pd.Index(feature_ids, name="feature_id"),
        columns=sample_names,
    )
    symbol_map = pd.Series(symbols, index=frame.index, name="gene_symbol")
    metadata = {
        "!Series_platform_id": ["GPL24676"],
        "!Series_title": [
            "Expression profiles of placenta and umbilical cord blood with or without gestational diabetes mellitus (GDM)"
        ],
        "!Sample_instrument_model": ["Illumina NovaSeq 6000"],
        "!Sample_data_processing": [
            "STAR/kallisto processing; supplied normalized log2TPM matrix"
        ],
        "_gene_symbol": symbol_map,
    }
    return frame, metadata


def read_gse65099_tpm(path: Path) -> tuple[pd.DataFrame, dict[str, list[str]]]:
    frame = pd.read_csv(
        path,
        sep="\t",
        skiprows=1,
        index_col=0,
        compression="gzip",
        engine="python",
    )
    frame.columns = [str(column).strip() for column in frame.columns]
    keep_columns = [
        column
        for column in frame.columns
        if column and not column.lower().startswith("unnamed")
    ]
    frame = frame.loc[:, keep_columns]
    frame = frame.dropna(axis=1, how="all")
    frame.index = frame.index.astype(str)
    frame = frame.apply(pd.to_numeric, errors="coerce")
    metadata = {
        "!Series_platform_id": ["GPL11154"],
        "!Series_title": ["Loss of endometrial plasticity in recurrent pregnancy loss (RNA-Seq)"],
        "!Sample_instrument_model": ["Illumina HiSeq 2000"],
        "!Sample_data_processing": ["HTSeq/TopHat hg19 processing; supplied TPM matrix"],
    }
    return frame, metadata


def read_csv_count(path: Path) -> tuple[pd.DataFrame, dict[str, list[str]]]:
    frame = pd.read_csv(path, index_col=0, compression="gzip")
    frame.index = frame.index.astype(str)
    frame = frame.apply(pd.to_numeric, errors="coerce")
    metadata = {
        "!Series_platform_id": ["GPL21697"],
        "!Series_title": [
            "RNA sequencing of endometrial glands during the implantation window in women with recurrent pregnancy loss"
        ],
        "!Sample_instrument_model": ["NextSeq 550"],
        "!Sample_data_processing": ["STAR 2.7.3a GRCh38 processing; supplied raw gene counts"],
    }
    return frame, metadata


def load_sample_map(project_root: Path) -> pd.DataFrame:
    frames = [
        pd.read_csv(project_root / "data" / "metadata" / "rpl_sample_map.csv", dtype=str),
        pd.read_csv(project_root / "data" / "metadata" / "gdm_sample_map.csv", dtype=str),
    ]
    sample_map = pd.concat(frames, ignore_index=True)
    sample_map = sample_map.fillna("")
    required = {
        "dataset_accession",
        "gsm_id",
        "source_subject_id",
        "tissue",
        "analysis_group",
        "replicate_group_id",
        "technical_replicate_index",
        "technical_replicate_count",
        "inclusion_status",
    }
    missing = required.difference(sample_map.columns)
    if missing:
        raise ValueError(f"sample map missing fields: {sorted(missing)}")
    return sample_map


def load_column_map(project_root: Path) -> pd.DataFrame:
    column_map = pd.read_csv(
        project_root / "data" / "metadata" / "processed_matrix_column_map.csv",
        dtype=str,
    ).fillna("")
    duplicated_within_dataset = column_map.duplicated(
        ["dataset_accession", "matrix_column_name"],
        keep=False,
    )
    if duplicated_within_dataset.any():
        duplicated = column_map.loc[
            duplicated_within_dataset,
            ["dataset_accession", "matrix_column_name"],
        ].drop_duplicates()
        raise ValueError(
            "processed matrix columns are not unique within an accession: "
            f"{duplicated.to_dict(orient='records')}"
        )
    return column_map


def rename_supplementary_columns(
    frame: pd.DataFrame,
    accession: str,
    column_map: pd.DataFrame,
) -> pd.DataFrame:
    current = column_map.loc[column_map["dataset_accession"] == accession]
    mapping = dict(zip(current["matrix_column_name"], current["gsm_id"]))
    missing = set(frame.columns).difference(mapping)
    if missing:
        raise ValueError(f"{accession} matrix columns lack GSM mapping: {sorted(missing)}")
    renamed = frame.rename(columns=mapping)
    if renamed.columns.duplicated().any():
        raise ValueError(f"{accession} contains duplicate GSM columns after mapping")
    return renamed


def load_dataset(
    project_root: Path,
    accession: str,
    column_map: pd.DataFrame,
) -> tuple[pd.DataFrame, dict[str, list[str]]]:
    config = DATASET_CONFIG[accession]
    path = project_root / config["matrix"].relative_to(PROJECT_ROOT)
    loader = config["loader"]
    if loader == "series":
        frame, metadata = read_series_matrix(path)
    elif loader == "gse203346":
        frame, metadata = read_gse203346(path)
    elif loader == "gse65099_tpm":
        frame, metadata = read_gse65099_tpm(path)
    elif loader == "csv_count":
        frame, metadata = read_csv_count(path)
    else:
        raise ValueError(f"unknown loader: {loader}")

    if loader != "series":
        frame = rename_supplementary_columns(frame, accession, column_map)
    return frame, metadata


def clean_duplicate_features(frame: pd.DataFrame) -> tuple[pd.DataFrame, int, int]:
    input_features = len(frame.index)
    duplicated = frame.index.duplicated(keep=False)
    duplicated_feature_count = int(pd.Index(frame.index[duplicated]).nunique())
    if duplicated_feature_count:
        collapsed = frame.groupby(level=0, sort=False).median(numeric_only=True)
    else:
        collapsed = frame.copy()
    collapsed = collapsed.loc[~collapsed.index.duplicated(keep="first")]
    return collapsed, duplicated_feature_count, input_features


def fill_remaining_missing(frame: pd.DataFrame) -> tuple[pd.DataFrame, int]:
    missing_values = int(frame.isna().sum().sum())
    if not missing_values:
        return frame, 0
    row_medians = frame.median(axis=1, skipna=True)
    filled = frame.T.fillna(row_medians).T.fillna(0.0)
    return filled, missing_values


def prepare_expression(
    raw: pd.DataFrame,
    accession: str,
) -> dict[str, object]:
    raw, duplicated_feature_count, input_features = clean_duplicate_features(raw)
    n_samples = raw.shape[1]
    minimum_detected = max(1, math.ceil(MIN_DETECTED_FRACTION * n_samples))
    mode = DATASET_CONFIG[accession]["loader"]

    finite_counts = raw.notna().sum(axis=1)
    row_variance = raw.var(axis=1, skipna=True)

    if mode == "csv_count":
        if (raw.fillna(0) < 0).any().any():
            raise ValueError(f"{accession} has negative raw counts")
        library_sums = raw.sum(axis=0, skipna=True)
        if (library_sums <= 0).any():
            raise ValueError(f"{accession} contains zero-total libraries")
        cpm = raw.div(library_sums, axis=1) * 1_000_000
        detected = cpm >= 1
        detected_counts = detected.sum(axis=1)
        keep = (detected_counts >= minimum_detected) & (finite_counts >= minimum_detected)
        transformed = np.log2(cpm.loc[keep].clip(lower=0) + 1)
        detection_fraction = detected.loc[keep].mean(axis=1)
        filter_description = f"CPM>=1 in >={minimum_detected}/{n_samples} samples"
    elif mode == "gse65099_tpm":
        if (raw.fillna(0) < 0).any().any():
            raise ValueError(f"{accession} has negative TPM values")
        library_sums = raw.sum(axis=0, skipna=True)
        detected = raw >= 1
        detected_counts = detected.sum(axis=1)
        keep = (detected_counts >= minimum_detected) & (finite_counts >= minimum_detected)
        transformed = np.log2(raw.loc[keep].clip(lower=0) + 1)
        detection_fraction = detected.loc[keep].mean(axis=1)
        filter_description = f"TPM>=1 in >={minimum_detected}/{n_samples} samples"
    elif mode == "gse203346":
        if (raw.fillna(0) < 0).any().any():
            raise ValueError(f"{accession} has negative normalized expression")
        library_sums = raw.sum(axis=0, skipna=True)
        detected = raw > 0
        detected_counts = detected.sum(axis=1)
        keep = (detected_counts >= minimum_detected) & (finite_counts >= minimum_detected)
        transformed = raw.loc[keep].copy()
        detection_fraction = detected.loc[keep].mean(axis=1)
        filter_description = f"expression>0 in >={minimum_detected}/{n_samples} samples"
    else:
        library_sums = raw.sum(axis=0, skipna=True)
        detection_fraction = (raw > 0).mean(axis=1)
        keep = (finite_counts >= math.ceil(0.5 * n_samples)) & (row_variance > 0)
        transformed = raw.loc[keep].copy()
        filter_description = "finite in >=50% samples and positive variance"

    if transformed.empty:
        raise ValueError(f"{accession} has no features after QC filtering")
    transformed, imputed_values = fill_remaining_missing(transformed)
    return {
        "raw": raw,
        "transformed": transformed,
        "library_sums": library_sums,
        "detection_fraction": detection_fraction,
        "input_features": input_features,
        "duplicated_feature_count": duplicated_feature_count,
        "filtered_features": len(transformed.index),
        "imputed_values": imputed_values,
        "minimum_detected": minimum_detected,
        "filter_description": filter_description,
    }


def aggregate_by_subject(
    frame: pd.DataFrame,
    samples: list[str],
    sample_map: pd.DataFrame,
) -> pd.DataFrame:
    selected = frame.loc[:, samples]
    key_frame = sample_map.set_index("gsm_id").loc[samples]
    subject_series = key_frame["source_subject_id"]
    grouped = selected.T.groupby(subject_series, sort=False).median(numeric_only=True).T
    return grouped


def select_libraries_for_subject_aggregation(
    samples: list[str],
    sample_map: pd.DataFrame,
) -> list[str]:
    selected_samples = list(samples)
    selected_set = set(selected_samples)
    for replicate_group_id, decision in APPROVED_REPLICATE_SELECTION.items():
        replicate_map = sample_map.loc[
            sample_map["replicate_group_id"] == replicate_group_id
        ]
        if replicate_map.empty:
            raise ValueError(
                f"approved technical replicate group is absent from the sample map: "
                f"{replicate_group_id}"
            )
        replicate_gsms = set(replicate_map["gsm_id"])
        retained_gsms = set(decision["retained_gsm_ids"])
        omitted_gsms = set(decision["omitted_gsm_ids"])
        if retained_gsms.union(omitted_gsms) != replicate_gsms:
            raise ValueError(
                f"approved technical replicate decision does not cover all source "
                f"libraries for {replicate_group_id}: retained={sorted(retained_gsms)}, "
                f"omitted={sorted(omitted_gsms)}, source={sorted(replicate_gsms)}"
            )
        if not selected_set.intersection(replicate_gsms):
            continue
        selected_samples = [
            sample
            for sample in selected_samples
            if sample not in replicate_gsms or sample in retained_gsms
        ]
        selected_set = set(selected_samples)
    return selected_samples


def group_metadata(
    sample_map: pd.DataFrame,
    accession: str,
    level: str,
    sample_ids: list[str],
    tissue: str | None,
    selected_library_ids: list[str] | None = None,
) -> pd.DataFrame:
    dataset_map = sample_map.loc[sample_map["dataset_accession"] == accession].copy()
    if tissue is not None:
        dataset_map = dataset_map.loc[dataset_map["tissue"] == tissue].copy()

    if level == "library":
        selected = dataset_map.set_index("gsm_id").loc[sample_ids].copy()
        selected["sample_id"] = selected.index
        selected["gsm_id"] = selected.index
        selected["library_count"] = 1
    else:
        if selected_library_ids is not None:
            dataset_map = dataset_map.loc[
                dataset_map["gsm_id"].isin(selected_library_ids)
            ].copy()
        dataset_map["library_count"] = 1
        selected = (
            dataset_map.sort_values(["source_subject_id", "technical_replicate_index"])
            .groupby("source_subject_id", sort=False, as_index=False)
            .agg(
                {
                    "analysis_group": "first",
                    "tissue": "first",
                    "inclusion_status": "first",
                    "gsm_id": lambda values: ";".join(values),
                    "library_count": "sum",
                    "technical_replicate_count": "max",
                }
            )
        )
        selected = selected.set_index("source_subject_id").loc[sample_ids].copy()
        selected["sample_id"] = selected.index
        selected["gsm_id"] = selected["gsm_id"]
        selected["library_count"] = selected["library_count"].astype(int)

    selected["dataset_accession"] = accession
    selected["analysis_level"] = level
    if tissue is not None:
        selected["tissue"] = tissue
    return selected.reset_index(drop=True)


def robust_center_scale(values: np.ndarray) -> tuple[np.ndarray, float, float]:
    values = np.asarray(values, dtype=float)
    finite = values[np.isfinite(values)]
    if finite.size == 0:
        return values, np.nan, np.nan
    center = float(np.median(finite))
    mad = float(np.median(np.abs(finite - center)))
    scale = 1.4826 * mad
    if not np.isfinite(scale) or scale <= np.finfo(float).eps:
        scale = float(np.std(finite, ddof=1)) if finite.size > 1 else 0.0
    if not np.isfinite(scale) or scale <= np.finfo(float).eps:
        scale = 1.0
    return (values - center) / scale, center, scale


def select_hvg(transformed: pd.DataFrame, count: int = HVG_COUNT) -> pd.DataFrame:
    variances = transformed.var(axis=1, skipna=True).replace([np.inf, -np.inf], np.nan)
    variances = variances.dropna().sort_values(ascending=False)
    selected_ids = variances.head(min(count, len(variances))).index
    if len(selected_ids) < 3:
        raise ValueError("fewer than three variable features are available for PCA")
    return transformed.loc[selected_ids]


def pca_scores(
    transformed: pd.DataFrame,
    metadata: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    hvg = select_hvg(transformed)
    sample_by_feature = hvg.T
    n_samples, n_features = sample_by_feature.shape
    n_components = min(PCA_COMPONENTS, n_samples - 1, n_features)
    if n_components < 2:
        raise ValueError("insufficient samples/features for a two-dimensional PCA")

    scaled = StandardScaler().fit_transform(sample_by_feature)
    assert scaled.shape == (n_samples, n_features)
    model = PCA(n_components=n_components, random_state=SEED)
    scores = model.fit_transform(scaled)
    assert scores.shape == (n_samples, n_components)

    score_frame = pd.DataFrame(
        scores,
        columns=[f"PC{index + 1}" for index in range(n_components)],
    )
    score_frame.insert(0, "sample_id", metadata["sample_id"].to_numpy())
    for column in (
        "dataset_accession",
        "analysis_level",
        "tissue",
        "analysis_group",
        "gsm_id",
        "library_count",
    ):
        score_frame[column] = metadata[column].to_numpy()

    variance_frame = pd.DataFrame(
        {
            "PC": [f"PC{index + 1}" for index in range(n_components)],
            "explained_variance": model.explained_variance_,
            "explained_variance_ratio": model.explained_variance_ratio_,
            "cumulative_variance_ratio": np.cumsum(model.explained_variance_ratio_),
            "n_samples": n_samples,
            "n_features_used": n_features,
        }
    )
    return score_frame, variance_frame


def correlation_analysis(
    transformed: pd.DataFrame,
    metadata: pd.DataFrame,
    accession: str,
    tissue: str,
    level: str,
) -> tuple[np.ndarray, pd.DataFrame]:
    hvg = select_hvg(transformed)
    sample_by_feature = hvg.T.to_numpy(dtype=float)
    sample_by_feature = np.nan_to_num(sample_by_feature, nan=0.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        correlation = np.corrcoef(sample_by_feature)
    correlation = np.clip(correlation, -1.0, 1.0)
    np.fill_diagonal(correlation, np.nan)

    rows = []
    sample_ids = metadata["sample_id"].tolist()
    groups = metadata["analysis_group"].tolist()
    gsm_ids = metadata["gsm_id"].tolist()
    for left in range(len(sample_ids)):
        for right in range(left + 1, len(sample_ids)):
            value = correlation[left, right]
            if not np.isfinite(value):
                continue
            rows.append(
                {
                    "dataset_accession": accession,
                    "tissue": tissue,
                    "analysis_level": level,
                    "sample_id_1": sample_ids[left],
                    "sample_id_2": sample_ids[right],
                    "gsm_id_1": gsm_ids[left],
                    "gsm_id_2": gsm_ids[right],
                    "analysis_group_1": groups[left],
                    "analysis_group_2": groups[right],
                    "same_group": groups[left] == groups[right],
                    "pearson_r": value,
                }
            )
    return correlation, pd.DataFrame(rows)


def technical_replicate_table(
    transformed: pd.DataFrame,
    sample_map: pd.DataFrame,
    accession: str,
) -> pd.DataFrame:
    dataset_map = sample_map.loc[
        (sample_map["dataset_accession"] == accession)
        & (sample_map["technical_replicate_count"].astype(int) > 1)
    ].copy()
    if dataset_map.empty:
        return pd.DataFrame()

    hvg = select_hvg(transformed)
    sample_by_feature = hvg.T.to_numpy(dtype=float)
    sample_by_feature = np.nan_to_num(sample_by_feature, nan=0.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        correlation = np.clip(np.corrcoef(sample_by_feature), -1.0, 1.0)
    positions = {sample: index for index, sample in enumerate(transformed.columns)}

    rows = []
    for replicate_group, group in dataset_map.groupby("replicate_group_id", sort=True):
        group = group.sort_values("technical_replicate_index")
        samples = group["gsm_id"].tolist()
        for left, right in zip(samples[:-1], samples[1:]):
            rows.append(
                {
                    "dataset_accession": accession,
                    "tissue": group["tissue"].iloc[0],
                    "source_subject_id": group["source_subject_id"].iloc[0],
                    "analysis_group": group["analysis_group"].iloc[0],
                    "replicate_group_id": replicate_group,
                    "gsm_id_1": left,
                    "gsm_id_2": right,
                    "technical_replicate_index_1": group.loc[
                        group["gsm_id"] == left, "technical_replicate_index"
                    ].iloc[0],
                    "technical_replicate_index_2": group.loc[
                        group["gsm_id"] == right, "technical_replicate_index"
                    ].iloc[0],
                    "pearson_r": correlation[positions[left], positions[right]],
                }
            )
    return pd.DataFrame(rows)


def technical_replicate_decision_table(replicates: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for replicate_group_id, decision in APPROVED_REPLICATE_SELECTION.items():
        matches = (
            replicates.loc[replicates["replicate_group_id"] == replicate_group_id]
            if not replicates.empty
            else pd.DataFrame()
        )
        if matches.empty:
            raise ValueError(
                f"approved technical replicate group lacks a replicate comparison: "
                f"{replicate_group_id}"
            )
        first = matches.iloc[0]
        rows.append(
            {
                "dataset_accession": first["dataset_accession"],
                "tissue": first["tissue"],
                "source_subject_id": first["source_subject_id"],
                "replicate_group_id": replicate_group_id,
                "strategy": decision["strategy"],
                "retained_gsm_ids": ";".join(decision["retained_gsm_ids"]),
                "omitted_gsm_ids": ";".join(decision["omitted_gsm_ids"]),
                "minimum_pearson_r": matches["pearson_r"].min(),
                "decision_by": APPROVED_REPLICATE_DECISION_BY,
                "decision_date": APPROVED_REPLICATE_DECISION_DATE,
                "decision_status": "approved",
                "rationale": decision["rationale"],
            }
        )
    return pd.DataFrame(rows)


def plot_pca(
    scores: pd.DataFrame,
    variance: pd.DataFrame,
    accession: str,
    tissue: str,
    level: str,
    subset: str,
    output_path: Path,
) -> None:
    plot_data = scores.copy()
    groups = list(OrderedDict.fromkeys(plot_data["analysis_group"].tolist()))
    colors = {
        "Control": "#2C7FB8",
        "RPL": "#D95F02",
        "GDM": "#C51B7D",
        "UIF": "#6A3D9A",
    }
    markers = {"Control": "o", "RPL": "^", "GDM": "s", "UIF": "D"}
    variance_lookup = variance.set_index("PC")

    figure, axes = plt.subplots(1, 2, figsize=(11, 4.8), constrained_layout=True)
    panels = [("PC1", "PC2"), ("PC3", "PC4")]
    for axis, (x_pc, y_pc) in zip(axes, panels):
        if x_pc not in plot_data or y_pc not in plot_data:
            axis.axis("off")
            continue
        for group in groups:
            selected = plot_data.loc[plot_data["analysis_group"] == group]
            axis.scatter(
                selected[x_pc],
                selected[y_pc],
                s=38,
                alpha=0.82,
                color=colors.get(group, None),
                marker=markers.get(group, "o"),
                edgecolor="white",
                linewidth=0.5,
                label=group,
            )
        x_ratio = 100 * variance_lookup.loc[x_pc, "explained_variance_ratio"]
        y_ratio = 100 * variance_lookup.loc[y_pc, "explained_variance_ratio"]
        axis.set_xlabel(f"{x_pc} ({x_ratio:.1f}%)")
        axis.set_ylabel(f"{y_pc} ({y_ratio:.1f}%)")
        axis.axhline(0, color="#C8C8C8", linewidth=0.6, zorder=0)
        axis.axvline(0, color="#C8C8C8", linewidth=0.6, zorder=0)
        axis.spines[["top", "right"]].set_visible(False)
    axes[0].legend(frameon=False, fontsize=8, loc="best")
    figure.suptitle(f"{accession} | {tissue} | {level} | {subset}", fontsize=11)
    figure.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close(figure)


def plot_correlation(
    correlation: np.ndarray,
    metadata: pd.DataFrame,
    accession: str,
    tissue: str,
    level: str,
    subset: str,
    output_path: Path,
) -> None:
    order_frame = metadata.copy()
    order_frame["group_order"] = order_frame["analysis_group"].map(
        {"Control": 0, "RPL": 1, "GDM": 2, "UIF": 3}
    ).fillna(9)
    order = order_frame.sort_values(["group_order", "sample_id"]).index.to_numpy()
    matrix = correlation[np.ix_(order, order)]
    labels = order_frame.iloc[order]["sample_id"].tolist()

    figure_size = max(6.8, min(11.5, 0.18 * len(labels) + 4))
    figure, axis = plt.subplots(figsize=(figure_size, figure_size), constrained_layout=True)
    finite = matrix[np.isfinite(matrix)]
    lower = max(0.0, float(np.quantile(finite, 0.01))) if finite.size else 0.0
    image = axis.imshow(matrix, cmap="viridis", vmin=lower, vmax=1.0, interpolation="nearest")
    figure.colorbar(image, ax=axis, fraction=0.046, pad=0.04, label="Pearson r")
    if len(labels) <= 30:
        tick_interval = 1
    else:
        tick_interval = max(1, math.ceil(len(labels) / 24))
    ticks = np.arange(0, len(labels), tick_interval)
    axis.set_xticks(ticks)
    axis.set_yticks(ticks)
    axis.set_xticklabels([labels[index] for index in ticks], rotation=90, fontsize=6)
    axis.set_yticklabels([labels[index] for index in ticks], fontsize=6)
    axis.set_title(f"{accession} sample correlation | {tissue} | {level} | {subset}")
    figure.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close(figure)


def add_robust_sample_flags(
    metrics: pd.DataFrame,
    correlation: np.ndarray,
    n_samples: int,
) -> pd.DataFrame:
    metrics = metrics.copy()
    sample_count = len(metrics)
    group_array = metrics["analysis_group"].to_numpy()
    median_corr_tissue = np.full(sample_count, np.nan)
    median_corr_group = np.full(sample_count, np.nan)
    for index in range(sample_count):
        tissue_values = np.delete(correlation[index, :], index)
        finite_tissue = tissue_values[np.isfinite(tissue_values)]
        if finite_tissue.size:
            median_corr_tissue[index] = float(np.median(finite_tissue))
        group_mask = group_array == group_array[index]
        group_mask[index] = False
        group_values = correlation[index, group_mask]
        finite_group = group_values[np.isfinite(group_values)]
        if finite_group.size:
            median_corr_group[index] = float(np.median(finite_group))
    metrics["median_corr_tissue"] = median_corr_tissue
    metrics["median_corr_group"] = median_corr_group

    numeric_columns = [
        "pc_robust_distance",
        "group_center_distance_robust",
    ]
    for column in numeric_columns:
        if column not in metrics:
            metrics[column] = 0.0

    flags_by_index: dict[int, str] = {}
    statuses_by_index: dict[int, str] = {}
    actions_by_index: dict[int, str] = {}
    for group, group_frame in metrics.groupby("analysis_group", sort=False):
        indices = group_frame.index
        detection_ref = metrics.loc[indices, "detection_fraction"]
        median_ref = metrics.loc[indices, "transformed_median"]
        iqr_ref = metrics.loc[indices, "transformed_iqr"]
        corr_ref = metrics.loc[indices, "median_corr_group"]
        corr_median = float(corr_ref.median()) if corr_ref.notna().any() else 0.0
        corr_mad = (
            float(1.4826 * np.median(np.abs(corr_ref.dropna() - corr_median)))
            if corr_ref.notna().any()
            else 0.0
        )
        group_corr_threshold = max(0.50, corr_median - 4.0 * corr_mad)
        detection_median = (
            float(detection_ref.median()) if detection_ref.notna().any() else 0.0
        )
        detection_mad = (
            float(
                1.4826
                * np.median(np.abs(detection_ref.dropna() - detection_median))
            )
            if detection_ref.notna().any()
            else 0.0
        )
        group_detection_threshold = max(
            0.01,
            detection_median - 4.0 * detection_mad,
        )
        median_z, _, _ = robust_center_scale(median_ref.to_numpy())
        iqr_z, _, _ = robust_center_scale(iqr_ref.to_numpy())

        for position, index in enumerate(indices):
            row = metrics.loc[index]
            row_flags: list[str] = []
            if row["missing_fraction"] > 0.05:
                row_flags.append("missing_values")
            if (
                row["normalization_mode"] not in {"array_log2"}
                and row["detection_fraction"] < group_detection_threshold
                and row["detection_fraction"] < 0.75 * max(detection_median, 1e-6)
            ):
                row_flags.append("low_detection")
            if abs(median_z[position]) > 4.0:
                row_flags.append("median_shift")
            if (
                iqr_z[position] < -4.0
                and row["transformed_iqr"]
                < 0.5 * max(float(iqr_ref.median()), 1e-6)
            ):
                row_flags.append("low_iqr")
            if (
                np.isfinite(row["median_corr_group"])
                and row["median_corr_group"] < group_corr_threshold
                and (corr_median - row["median_corr_group"]) > 0.05
            ):
                row_flags.append("low_sample_correlation")
            if row["pc_robust_distance"] > 5.0:
                row_flags.append("pca_distance")
            if row["group_center_distance_robust"] > 5.0:
                row_flags.append("group_center_distance")

            critical_pattern = (
                "pca_distance" in row_flags
                and "low_sample_correlation" in row_flags
                and (
                    "low_detection" in row_flags
                    or "low_iqr" in row_flags
                )
            )
            if not row_flags:
                status = "pass"
                action = "retain"
            elif critical_pattern:
                status = "exclude_candidate"
                action = "manual_review_before_any_exclusion"
            else:
                status = "review"
                action = "manual_review"
            flags_by_index[index] = ";".join(row_flags)
            statuses_by_index[index] = status
            actions_by_index[index] = action

    metrics["qc_flags"] = metrics.index.map(flags_by_index)
    metrics["qc_flag_count"] = metrics["qc_flags"].map(
        lambda value: 0 if not value else len(value.split(";"))
    )
    metrics["quality_review_status"] = metrics.index.map(statuses_by_index)
    metrics["recommended_action"] = metrics.index.map(actions_by_index)
    return metrics


def annotate_replicate_flags(
    metrics: pd.DataFrame,
    replicate_pairs: pd.DataFrame,
    accession: str,
    level: str,
    tissue: str,
) -> pd.DataFrame:
    metrics = metrics.copy()
    metrics["replicate_pair_min_r"] = np.nan
    if replicate_pairs.empty or level != "library":
        return metrics

    selected_pairs = replicate_pairs.loc[replicate_pairs["tissue"] == tissue]
    if selected_pairs.empty:
        return metrics
    minima = (
        selected_pairs.groupby("replicate_group_id")["pearson_r"].min().to_dict()
    )
    subjects = (
        selected_pairs.groupby("replicate_group_id")["source_subject_id"].first().to_dict()
    )
    subject_to_min = {subjects[key]: value for key, value in minima.items()}
    metrics["replicate_pair_min_r"] = metrics["source_subject_id"].map(subject_to_min)

    for index in metrics.index:
        minimum = metrics.loc[index, "replicate_pair_min_r"]
        if np.isfinite(minimum) and minimum < 0.8:
            old_flags = metrics.loc[index, "qc_flags"]
            new_flags = "low_replicate_correlation"
            metrics.loc[index, "qc_flags"] = (
                new_flags if not old_flags else old_flags + ";" + new_flags
            )
            metrics.loc[index, "qc_flag_count"] = int(metrics.loc[index, "qc_flag_count"]) + 1
            if metrics.loc[index, "quality_review_status"] == "pass":
                metrics.loc[index, "quality_review_status"] = "review"
                metrics.loc[index, "recommended_action"] = "manual_review"
    return metrics


def build_metrics_for_stratum(
    transformed: pd.DataFrame,
    raw: pd.DataFrame,
    samples: list[str],
    metadata: pd.DataFrame,
    accession: str,
    tissue: str,
    level: str,
    replicate_pairs: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, np.ndarray]:
    selected_transformed = transformed.loc[:, samples]
    selected_raw = raw.loc[:, samples]
    score_frame, variance_frame = pca_scores(selected_transformed, metadata)
    correlation, correlation_long = correlation_analysis(
        selected_transformed,
        metadata,
        accession,
        tissue,
        level,
    )

    metrics_rows = []
    for sample_index, sample_id in enumerate(samples):
        transformed_values = selected_transformed[sample_id].to_numpy(dtype=float)
        raw_values = selected_raw[sample_id].to_numpy(dtype=float)
        finite = transformed_values[np.isfinite(transformed_values)]
        if finite.size == 0:
            raise ValueError(f"{accession} {sample_id} has no finite expression values")
        q1, q3 = np.quantile(finite, [0.25, 0.75])
        metadata_row = metadata.iloc[sample_index]
        metrics_rows.append(
            {
                "dataset_accession": accession,
                "axis": DATASET_CONFIG[accession]["axis"],
                "planned_role": DATASET_CONFIG[accession]["role"],
                "analysis_level": level,
                "tissue": tissue,
                "sample_id": sample_id,
                "gsm_id": metadata_row["gsm_id"],
                "source_subject_id": (
                    sample_id
                    if level == "subject_aggregate"
                    else metadata_row.get("source_subject_id", "")
                ),
                "analysis_group": metadata_row["analysis_group"],
                "library_count": int(metadata_row["library_count"]),
                "matrix_feature_count": len(selected_transformed.index),
                "finite_feature_count": int(finite.size),
                "missing_fraction": float(1.0 - finite.size / len(transformed_values)),
                "detection_fraction": float(
                    np.count_nonzero(raw_values > 0) / raw_values.size
                ),
                "raw_median": float(np.nanmedian(raw_values)),
                "raw_iqr": float(
                    np.nanquantile(raw_values, 0.75) - np.nanquantile(raw_values, 0.25)
                ),
                "raw_sum": float(np.nansum(raw_values)),
                "transformed_median": float(np.median(finite)),
                "transformed_iqr": float(q3 - q1),
                "transformed_sd": float(np.std(finite, ddof=1)) if finite.size > 1 else 0.0,
                "transformed_min": float(np.min(finite)),
                "transformed_max": float(np.max(finite)),
                "normalization_mode": (
                    "array_log2"
                    if DATASET_CONFIG[accession]["loader"] == "series"
                    else DATASET_CONFIG[accession]["loader"]
                ),
            }
        )

    metrics = pd.DataFrame(metrics_rows)
    pc_positions = [column for column in score_frame.columns if re.fullmatch(r"PC\d+", column)]
    for pc in pc_positions:
        metrics[pc.lower()] = score_frame[pc].to_numpy()

    robust_pc_parts = []
    for pc in pc_positions:
        robust_z, _, _ = robust_center_scale(score_frame[pc].to_numpy())
        robust_pc_parts.append(robust_z)
    metrics["pc_robust_distance"] = np.sqrt(
        np.sum(np.vstack(robust_pc_parts).T**2, axis=1)
    )

    group_center_distances = np.zeros(len(metrics))
    for group_name, group_frame in score_frame.groupby("analysis_group", sort=False):
        positions = group_frame.index.to_numpy()
        group_values = group_frame[pc_positions].to_numpy(dtype=float)
        center = np.median(group_values, axis=0)
        distances = np.sqrt(np.sum((group_values - center) ** 2, axis=1))
        robust_z, _, _ = robust_center_scale(distances)
        group_center_distances[positions] = robust_z
    metrics["group_center_distance_robust"] = group_center_distances

    metrics = add_robust_sample_flags(metrics, correlation, len(samples))
    metrics = annotate_replicate_flags(
        metrics,
        replicate_pairs,
        accession,
        level,
        tissue,
    )

    score_frame.insert(1, "subset", metadata["subset"].iloc[0])
    variance_frame.insert(0, "subset", metadata["subset"].iloc[0])
    variance_frame.insert(0, "analysis_level", level)
    variance_frame.insert(0, "tissue", tissue)
    variance_frame.insert(0, "dataset_accession", accession)
    correlation_long.insert(1, "subset", metadata["subset"].iloc[0])
    return metrics, score_frame, variance_frame, correlation_long


def dataset_strata(
    accession: str,
    transformed: pd.DataFrame,
    raw: pd.DataFrame,
    sample_map: pd.DataFrame,
) -> list[dict[str, object]]:
    dataset_map = sample_map.loc[sample_map["dataset_accession"] == accession]
    tissues = list(OrderedDict.fromkeys(dataset_map["tissue"].tolist()))
    levels = ["library"]
    if (dataset_map["technical_replicate_count"].astype(int) > 1).any():
        levels.append("subject_aggregate")

    strata = []
    for tissue in tissues:
        tissue_map = dataset_map.loc[dataset_map["tissue"] == tissue].copy()
        tissue_library_samples = [
            sample
            for sample in transformed.columns
            if sample in set(tissue_map["gsm_id"])
        ]
        subject_matrix = None
        subject_library_samples = select_libraries_for_subject_aggregation(
            tissue_library_samples,
            sample_map,
        )
        if "subject_aggregate" in levels:
            subject_matrix = aggregate_by_subject(
                transformed,
                subject_library_samples,
                sample_map,
            )

        for level in levels:
            if level == "library":
                samples = tissue_library_samples
                working_frame = transformed
                working_raw = raw
            else:
                assert subject_matrix is not None
                samples = subject_matrix.columns.tolist()
                working_frame = subject_matrix
                working_raw = aggregate_by_subject(
                    raw,
                    subject_library_samples,
                    sample_map,
                )

            metadata = group_metadata(
                sample_map,
                accession,
                level,
                samples,
                tissue,
                selected_library_ids=(
                    subject_library_samples if level == "subject_aggregate" else None
                ),
            )
            metadata["subset"] = "all"
            strata.append(
                {
                    "tissue": tissue,
                    "level": level,
                    "subset": "all",
                    "samples": samples,
                    "transformed": working_frame,
                    "raw": working_raw,
                    "metadata": metadata,
                }
            )

            if accession == "GSE165004" and level == "library" and subset_needed(tissue_map):
                primary_metadata = metadata.loc[
                    metadata["analysis_group"].isin(["Control", "RPL"])
                ].copy()
                primary_samples = primary_metadata["sample_id"].tolist()
                primary_metadata["subset"] = "primary_Control_RPL"
                strata.append(
                    {
                        "tissue": tissue,
                        "level": level,
                        "subset": "primary_Control_RPL",
                        "samples": primary_samples,
                        "transformed": working_frame,
                        "raw": working_raw,
                        "metadata": primary_metadata,
                    }
                )
    return strata


def subset_needed(tissue_map: pd.DataFrame) -> bool:
    return tissue_map["analysis_group"].nunique() > 2


def input_integrity_table(
    accession: str,
    loaded_matrix: pd.DataFrame,
    sample_map: pd.DataFrame,
    metadata: dict[str, list[str]],
) -> dict[str, object]:
    dataset_map = sample_map.loc[sample_map["dataset_accession"] == accession]
    expected_gsm = dataset_map["gsm_id"].tolist()
    matrix_gsm = loaded_matrix.columns.tolist()
    map_present = set(expected_gsm) == set(matrix_gsm)
    platform = metadata.get("!Series_platform_id", [""])[0]
    instrument = ";".join(OrderedDict.fromkeys(metadata.get("!Sample_instrument_model", [])))
    tissue_counts = dataset_map.groupby("tissue", sort=False).size().astype(str)
    group_counts = dataset_map.groupby("analysis_group", sort=False).size().astype(str)
    return {
        "dataset_accession": accession,
        "axis": DATASET_CONFIG[accession]["axis"],
        "planned_role": DATASET_CONFIG[accession]["role"],
        "platform_id": platform,
        "instrument_model": instrument,
        "sample_map_gsm_count": len(expected_gsm),
        "matrix_column_count": len(matrix_gsm),
        "gsm_set_match": "true" if map_present else "false",
        "unique_subject_count": dataset_map["source_subject_id"].nunique(),
        "tissue_counts": ";".join(f"{key}:{value}" for key, value in tissue_counts.items()),
        "group_counts": ";".join(f"{key}:{value}" for key, value in group_counts.items()),
        "series_metadata_status": "readable",
        "integrity_status": "pass" if map_present else "fail",
    }


def platform_check_table(
    project_root: Path,
    integrity: pd.DataFrame,
) -> pd.DataFrame:
    covariate_path = project_root / "data" / "metadata" / "covariate_availability.csv"
    covariates = pd.read_csv(covariate_path, dtype=str).fillna("")
    batch_rows = covariates.loc[
        covariates["variable"].eq("library_or_array_batch")
    ].set_index("dataset_accession")
    rows = []
    for _, row in integrity.iterrows():
        accession = row["dataset_accession"]
        actual_platform = row["platform_id"]
        note = batch_rows.loc[accession, "detail"] if accession in batch_rows.index else ""
        if actual_platform and re.search(rf"\b{re.escape(actual_platform)}\b", note):
            match_status = "match"
        elif actual_platform and re.search(r"\bGPL\d+\b", note):
            match_status = "metadata_conflict"
        else:
            match_status = "platform_missing_from_covariate_note"
        rows.append(
            {
                "dataset_accession": accession,
                "series_platform_id": actual_platform,
                "instrument_model": row["instrument_model"],
                "covariate_platform_note": note,
                "platform_check_status": match_status,
            }
        )
    return pd.DataFrame(rows)


def build_recommendations(
    metrics: pd.DataFrame,
    replicates: pd.DataFrame,
) -> pd.DataFrame:
    rows = []
    preferred_level = {
        "GSE165004": "library",
        "GSE183555": "library",
        "GSE65099": "library",
        "GSE203346": "subject_aggregate",
        "GSE70493": "subject_aggregate",
    }
    for accession in DATASET_ORDER:
        dataset_metrics = metrics.loc[metrics["dataset_accession"] == accession]
        level = preferred_level[accession]
        primary_level = dataset_metrics.loc[dataset_metrics["analysis_level"] == level]
        if accession == "GSE165004":
            selection = primary_level.loc[
                primary_level["subset"].eq("primary_Control_RPL")
                & primary_level["analysis_group"].isin(["Control", "RPL"])
            ]
            planned_note = "48 Control/RPL subject libraries; UIF excluded from primary comparison"
        elif accession == "GSE203346":
            selection = primary_level.loc[primary_level["tissue"] == "placenta"]
            planned_note = "41 donor-level placental samples after replicate aggregation; cord blood separate"
        else:
            selection = primary_level
            planned_note = f"{len(primary_level)} mapped samples enter planned QC view"

        review_n = int(selection["quality_review_status"].eq("review").sum())
        candidate_n = int(selection["quality_review_status"].eq("exclude_candidate").sum())
        pass_n = int(selection["quality_review_status"].eq("pass").sum())
        dataset_replicates = (
            replicates.loc[replicates["dataset_accession"] == accession, "pearson_r"]
            if not replicates.empty
            else pd.Series(dtype=float)
        )
        minimum_replicate_r = (
            float(dataset_replicates.min()) if not dataset_replicates.empty else np.nan
        )
        if candidate_n:
            recommendation = "review_exclusion_candidates_before_main_analysis"
        elif np.isfinite(minimum_replicate_r) and minimum_replicate_r < 0.8:
            recommendation = "GO_with_technical_duplicate_review_before_subject_aggregation"
        elif review_n:
            recommendation = "GO_with_manual_review; retain all pending sensitivity analysis"
        else:
            recommendation = "GO; no sample-level QC exclusion proposed"
        rows.append(
            {
                "dataset_accession": accession,
                "axis": DATASET_CONFIG[accession]["axis"],
                "planned_role": DATASET_CONFIG[accession]["role"],
                "preferred_analysis_level": level,
                "planned_analysis_samples": planned_note,
                "samples_assessed_for_role": len(selection),
                "qc_pass_count": pass_n,
                "review_count": review_n,
                "exclude_candidate_count": candidate_n,
                "automatic_exclusions": 0,
                "minimum_technical_replicate_r": minimum_replicate_r,
                "recommendation": recommendation,
                "decision_status": "technical_GO_pending_human_confirmation",
            }
        )
    return pd.DataFrame(rows)


def write_feature_summary(
    summaries: list[dict[str, object]],
) -> pd.DataFrame:
    return pd.DataFrame(summaries)


def write_outputs(
    project_root: Path,
    skip_matrices: bool,
) -> dict[str, pd.DataFrame | str | int]:
    np.random.seed(SEED)
    sample_map = load_sample_map(project_root)
    column_map = load_column_map(project_root)

    all_metrics = []
    all_score_frames = []
    all_variance_frames = []
    all_correlation_frames = []
    all_replicate_frames = []
    feature_summaries = []
    integrity_rows = []
    plotted_strata = []

    raw_cache: dict[str, pd.DataFrame] = {}
    transformed_cache: dict[str, pd.DataFrame] = {}
    metadata_cache: dict[str, dict[str, list[str]]] = {}

    for accession in DATASET_ORDER:
        loaded, metadata = load_dataset(project_root, accession, column_map)
        prepared = prepare_expression(loaded, accession)
        transformed = prepared["transformed"]
        raw = prepared["raw"]
        assert isinstance(transformed, pd.DataFrame)
        assert isinstance(raw, pd.DataFrame)
        assert transformed.shape[1] == raw.shape[1]
        expected_gsm = set(
            sample_map.loc[sample_map["dataset_accession"] == accession, "gsm_id"]
        )
        observed_gsm = set(transformed.columns)
        if observed_gsm != expected_gsm:
            raise ValueError(
                f"{accession} transformed matrix GSM mismatch: "
                f"missing={sorted(expected_gsm - observed_gsm)}, "
                f"extra={sorted(observed_gsm - expected_gsm)}"
            )

        raw_cache[accession] = raw
        transformed_cache[accession] = transformed
        metadata_cache[accession] = metadata
        integrity_rows.append(
            input_integrity_table(accession, loaded, sample_map, metadata)
        )

        hvgs = select_hvg(transformed)
        feature_summaries.append(
            {
                "dataset_accession": accession,
                "axis": DATASET_CONFIG[accession]["axis"],
                "normalization": DATASET_CONFIG[accession]["normalization"],
                "input_features": prepared["input_features"],
                "duplicated_feature_ids": prepared["duplicated_feature_count"],
                "filtered_features": prepared["filtered_features"],
                "features_after_duplicate_collapse": prepared["filtered_features"],
                "minimum_detected_samples": prepared["minimum_detected"],
                "filter_rule": prepared["filter_description"],
                "remaining_missing_values_imputed": prepared["imputed_values"],
                "hvg_features_for_pca_correlation": len(hvgs.index),
            }
        )

        replicate_pairs = technical_replicate_table(transformed, sample_map, accession)
        if not replicate_pairs.empty:
            all_replicate_frames.append(replicate_pairs)

        for stratum in dataset_strata(accession, transformed, raw, sample_map):
            tissue = str(stratum["tissue"])
            level = str(stratum["level"])
            subset = str(stratum["subset"])
            samples = list(stratum["samples"])
            stratum_transformed = stratum["transformed"]
            stratum_raw = stratum["raw"]
            stratum_metadata = stratum["metadata"]
            assert isinstance(stratum_transformed, pd.DataFrame)
            assert isinstance(stratum_raw, pd.DataFrame)
            assert isinstance(stratum_metadata, pd.DataFrame)
            if not set(samples).issubset(stratum_transformed.columns):
                raise ValueError(
                    f"{accession} {tissue} {level} {subset} matrix lacks requested samples"
                )
            if stratum_metadata.shape[0] != len(samples):
                raise ValueError(
                    f"{accession} {tissue} {level} {subset} metadata mismatch: "
                    f"samples={len(samples)}, metadata={stratum_metadata.shape[0]}"
                )

            metrics, score_frame, variance_frame, correlation_long = (
                build_metrics_for_stratum(
                    stratum_transformed,
                    stratum_raw,
                    samples,
                    stratum_metadata,
                    accession,
                    tissue,
                    level,
                    replicate_pairs,
                )
            )
            metrics.insert(0, "subset", subset)
            all_metrics.append(metrics)
            all_score_frames.append(score_frame)
            all_variance_frames.append(variance_frame)
            all_correlation_frames.append(correlation_long)

            pca_prefix = f"p0_qc_pca_{accession}_{tissue}_{level}_{subset}".replace(" ", "_")
            corr_prefix = f"p0_qc_correlation_{accession}_{tissue}_{level}_{subset}".replace(" ", "_")
            plot_pca(
                score_frame,
                variance_frame,
                accession,
                tissue,
                level,
                subset,
                project_root / "figures" / f"{pca_prefix}.png",
            )
            correlation, _ = correlation_analysis(
                stratum_transformed,
                stratum_metadata,
                accession,
                tissue,
                level,
            )
            plot_correlation(
                correlation,
                stratum_metadata,
                accession,
                tissue,
                level,
                subset,
                project_root / "figures" / f"{corr_prefix}.png",
            )
            plotted_strata.append(
                f"{accession}|{tissue}|{level}|{subset}|{len(samples)}"
            )

        if not skip_matrices:
            safe_accession = accession.replace("/", "_")
            transformed.to_csv(
                project_root
                / "data"
                / "processed"
                / "qc"
                / f"{safe_accession}_gene_filtered_qc_matrix.tsv.gz",
                sep="\t",
                compression="gzip",
                float_format="%.6g",
            )

    metrics = pd.concat(all_metrics, ignore_index=True)
    scores = pd.concat(all_score_frames, ignore_index=True)
    variance = pd.concat(all_variance_frames, ignore_index=True)
    correlations = pd.concat(all_correlation_frames, ignore_index=True)
    replicates = (
        pd.concat(all_replicate_frames, ignore_index=True)
        if all_replicate_frames
        else pd.DataFrame()
    )
    replicate_decisions = technical_replicate_decision_table(replicates)
    features = write_feature_summary(feature_summaries)
    integrity = pd.DataFrame(integrity_rows)
    platform_checks = platform_check_table(project_root, integrity)
    recommendations = build_recommendations(metrics, replicates)
    recommendations.loc[
        recommendations["dataset_accession"] == "GSE203346",
        "decision_status",
    ] = "replicate_strategy_A_approved;full_QC_acceptance_pending"
    recommendations.loc[
        recommendations["dataset_accession"] == "GSE203346",
        "recommendation",
    ] = "GO_with_approved_strategy_A; retain all review flags in sensitivity analysis"
    flags = metrics.loc[
        ~metrics["quality_review_status"].eq("pass"),
        [
            "dataset_accession",
            "subset",
            "tissue",
            "analysis_level",
            "sample_id",
            "gsm_id",
            "analysis_group",
            "qc_flags",
            "qc_flag_count",
            "quality_review_status",
            "recommended_action",
            "median_corr_group",
            "pc_robust_distance",
            "group_center_distance_robust",
        ],
    ].copy()

    outputs = {
        "p0_qc_sample_metrics.csv": metrics,
        "p0_qc_feature_summary.csv": features,
        "p0_qc_input_integrity.csv": integrity,
        "p0_qc_platform_checks.csv": platform_checks,
        "p0_qc_pca_variance.csv": variance,
        "p0_qc_pca_scores.csv": scores,
        "p0_qc_correlations_long.csv": correlations,
        "p0_qc_flags.csv": flags,
        "p0_qc_technical_replicates.csv": replicates,
        "p0_qc_replicate_decisions.csv": replicate_decisions,
        "p0_qc_recommendations.csv": recommendations,
    }
    if not skip_matrices:
        outputs["regenerated_expression_matrices"] = str(
            project_root / "data" / "processed" / "qc"
        )

    for filename, frame in outputs.items():
        if isinstance(frame, pd.DataFrame):
            frame.to_csv(
                project_root / "results" / "tables" / filename,
                index=False,
                encoding="utf-8",
                na_rep="",
            )

    write_week4_reports(
        project_root,
        metrics,
        variance,
        integrity,
        platform_checks,
        replicates,
        replicate_decisions,
        recommendations,
        flags,
        plotted_strata,
    )

    generated_paths: list[Path] = []
    generated_paths.extend(
        project_root / "results" / "tables" / name
        for name, value in outputs.items()
        if isinstance(value, pd.DataFrame)
    )
    generated_paths.extend(sorted((project_root / "figures").glob("p0_qc_*.png")))
    generated_paths.extend(
        [
            project_root / "docs" / "qc_primary_datasets.md",
            project_root / "docs" / "week4_go_no_go_g1.md",
            project_root / "docs" / "week4_human_review_checklist.md",
            project_root / "docs" / "week4_acceptance.md",
            project_root / "docs" / "week4_strategy_decision.md",
        ]
    )
    manifest_path = project_root / "results" / "tables" / "p0_qc_sha256sums_v1.txt"
    with manifest_path.open("w", encoding="ascii", newline="\n") as handle:
        for path in generated_paths:
            if path.is_file():
                handle.write(
                    f"{sha256_file(path)}  {path.relative_to(project_root).as_posix()}\n"
                )

    return {
        "metrics": len(metrics),
        "samples": metrics["sample_id"].nunique(),
        "flags": len(flags),
        "plots": len(plotted_strata) * 2,
        "output_dir": str(project_root / "results" / "tables"),
    }


def markdown_table(frame: pd.DataFrame, columns: list[str]) -> str:
    if frame.empty:
        return "_None._"
    selected = frame.loc[:, columns].copy()
    header = "| " + " | ".join(columns) + " |"
    separator = "|" + "|".join("---" for _ in columns) + "|"
    lines = [header, separator]
    for _, row in selected.iterrows():
        values = []
        for value in row:
            if isinstance(value, (float, np.floating)):
                text = "" if not np.isfinite(value) else f"{value:.3f}"
            else:
                text = str(value)
            values.append(text.replace("|", "/"))
        lines.append("| " + " | ".join(values) + " |")
    return "\n".join(lines)


def write_week4_reports(
    project_root: Path,
    metrics: pd.DataFrame,
    variance: pd.DataFrame,
    integrity: pd.DataFrame,
    platform_checks: pd.DataFrame,
    replicates: pd.DataFrame,
    replicate_decisions: pd.DataFrame,
    recommendations: pd.DataFrame,
    flags: pd.DataFrame,
    plotted_strata: list[str],
) -> None:
    docs = project_root / "docs"
    current_date = "2026-11-15"
    candidate_flags = flags.loc[flags["quality_review_status"] == "exclude_candidate"]
    review_flags = flags.loc[flags["quality_review_status"] == "review"]
    platform_conflicts = platform_checks.loc[
        ~platform_checks["platform_check_status"].eq("match")
    ]
    pc1 = variance.loc[variance["PC"] == "PC1"]
    stratum_rows = []
    for _, row in pc1.iterrows():
        stratum_metrics = metrics.loc[
            (metrics["dataset_accession"] == row["dataset_accession"])
            & (metrics["tissue"] == row["tissue"])
            & (metrics["analysis_level"] == row["analysis_level"])
            & (metrics["subset"] == row["subset"])
        ]
        group_counts = stratum_metrics.groupby("analysis_group").size()
        stratum_rows.append(
            {
                "dataset": row["dataset_accession"],
                "tissue": row["tissue"],
                "level": row["analysis_level"],
                "subset": row["subset"],
                "n": len(stratum_metrics),
                "groups": "; ".join(f"{key}:{value}" for key, value in group_counts.items()),
                "PC1_pct": 100 * row["explained_variance_ratio"],
                "PC2_pct": 100 * variance.loc[
                    (variance["dataset_accession"] == row["dataset_accession"])
                    & (variance["tissue"] == row["tissue"])
                    & (variance["analysis_level"] == row["analysis_level"])
                    & (variance["subset"] == row["subset"])
                    & (variance["PC"] == "PC2"),
                    "explained_variance_ratio",
                ].iloc[0],
                "median_group_corr": stratum_metrics["median_corr_group"].median(),
            }
        )
    stratum_summary = pd.DataFrame(stratum_rows)

    platform_md = markdown_table(
        platform_checks,
        [
            "dataset_accession",
            "series_platform_id",
            "instrument_model",
            "platform_check_status",
        ],
    )
    integrity_md = markdown_table(
        integrity,
        [
            "dataset_accession",
            "sample_map_gsm_count",
            "matrix_column_count",
            "gsm_set_match",
            "unique_subject_count",
            "tissue_counts",
            "integrity_status",
        ],
    )
    stratum_md = markdown_table(
        stratum_summary,
        [
            "dataset",
            "tissue",
            "level",
            "subset",
            "n",
            "groups",
            "PC1_pct",
            "PC2_pct",
            "median_group_corr",
        ],
    )
    recommendation_md = markdown_table(
        recommendations,
        [
            "dataset_accession",
            "preferred_analysis_level",
            "samples_assessed_for_role",
            "qc_pass_count",
            "review_count",
            "exclude_candidate_count",
            "automatic_exclusions",
            "minimum_technical_replicate_r",
            "recommendation",
        ],
    )
    decision_md = markdown_table(
        replicate_decisions,
        [
            "source_subject_id",
            "replicate_group_id",
            "strategy",
            "retained_gsm_ids",
            "omitted_gsm_ids",
            "minimum_pearson_r",
            "decision_by",
            "decision_date",
            "decision_status",
        ],
    )

    if replicates.empty:
        replicates_md = "_No technical replicate pairs are present in the P0 expression matrices._"
        replicate_decision = (
            "No paired-library consistency estimate applies to this week's P0 files."
        )
        poor_duplicate_text = "No technical replicate discordance was identified."
        duplicate_detail_md = "_No technical replicate discordance was identified._"
        duplicate_choice_md = "_No technical replicate strategy decision is required._"
    else:
        replicate_summary = (
            replicates.groupby(["dataset_accession", "source_subject_id"], sort=True)
            .agg(
                pairs=("pearson_r", "size"),
                minimum_r=("pearson_r", "min"),
                median_r=("pearson_r", "median"),
            )
            .reset_index()
        )
        replicates_md = markdown_table(
            replicate_summary,
            ["dataset_accession", "source_subject_id", "pairs", "minimum_r", "median_r"],
        )
        minimum_replicate_r = float(replicates["pearson_r"].min())
        if minimum_replicate_r >= 0.8:
            replicate_decision = (
                "所有技术重复对的 Pearson r 均不低于 0.80，"
                "按受试者或供者取中位数进行聚合在技术上成立。"
            )
            poor_duplicate_text = "未发现技术重复不一致。"
            duplicate_detail_md = "_No technical replicate discordance was identified._"
            duplicate_choice_md = "_No technical replicate strategy decision is required._"
        else:
            poor_duplicate_subjects = sorted(
                replicates.loc[
                    replicates.groupby("replicate_group_id")["pearson_r"].transform("min")
                    < 0.8,
                    "replicate_group_id",
                ].unique()
            )
            replicate_decision = (
                "至少一对技术重复的 Pearson r 小于 0.80；"
                "受影响文库的技术重复处理策略已由王婧确认。"
            )
            poor_duplicate_text = (
                "已确认技术重复策略 A："
                + "；".join(poor_duplicate_subjects)
                + "，仅供者级聚合保留技术表现更稳定的文库。"
            )
            low_replicate_pairs = replicates.loc[replicates["pearson_r"] < 0.8].copy()
            duplicate_detail_rows = []
            for _, pair in low_replicate_pairs.iterrows():
                library_metrics = []
                for gsm_id in (pair["gsm_id_1"], pair["gsm_id_2"]):
                    matches = metrics.loc[
                        (metrics["dataset_accession"] == pair["dataset_accession"])
                        & (metrics["tissue"] == pair["tissue"])
                        & (metrics["analysis_level"] == "library")
                        & (metrics["gsm_id"] == gsm_id)
                    ]
                    if matches.empty:
                        library_metrics.append((np.nan, "not_available"))
                    else:
                        match = matches.iloc[0]
                        library_metrics.append(
                            (
                                float(match["detection_fraction"]) * 100,
                                match["quality_review_status"],
                            )
                        )
                duplicate_detail_rows.append(
                    {
                        "source_subject_id": pair["source_subject_id"],
                        "gsm_id_1": pair["gsm_id_1"],
                        "detection_1_pct": library_metrics[0][0],
                        "status_1": library_metrics[0][1],
                        "gsm_id_2": pair["gsm_id_2"],
                        "detection_2_pct": library_metrics[1][0],
                        "status_2": library_metrics[1][1],
                        "pearson_r": pair["pearson_r"],
                    }
                )
            duplicate_detail_md = markdown_table(
                pd.DataFrame(duplicate_detail_rows),
                [
                    "source_subject_id",
                    "gsm_id_1",
                    "detection_1_pct",
                    "status_1",
                    "gsm_id_2",
                    "detection_2_pct",
                    "status_2",
                    "pearson_r",
                ],
            )
            duplicate_choice_lines = [
                (
                    f"- [x] `{row['source_subject_id']}`：已确认策略 "
                    f"{row['strategy']}；保留 `{row['retained_gsm_ids']}`，"
                    f"`{row['omitted_gsm_ids']}` 不进入供者级聚合。"
                )
                for _, row in replicate_decisions.iterrows()
                if row["replicate_group_id"] in set(low_replicate_pairs["replicate_group_id"])
            ]
            undecided_groups = set(low_replicate_pairs["replicate_group_id"]).difference(
                set(replicate_decisions["replicate_group_id"])
            )
            if undecided_groups:
                raise ValueError(
                    "low-correlation technical replicate groups lack an approved "
                    f"selection: {sorted(undecided_groups)}"
                )
            duplicate_choice_md = "\n".join(duplicate_choice_lines)

    if flags.empty:
        flag_md = "_No sample-level review flags were generated._"
    else:
        flag_md = markdown_table(
            flags,
            [
                "dataset_accession",
                "subset",
                "tissue",
                "analysis_level",
                "sample_id",
                "analysis_group",
                "qc_flags",
                "quality_review_status",
            ],
        )

    report = f"""# P0 主数据集表达质量控制报告

**项目：** RSA_GDM_project
**任务：** WP1-07 主数据集平台、PCA、样本相关、离群和低质量检查
**执行日期：** {current_date}
**状态：** 自动技术 QC 完成；技术重复策略 A 已确认；第 4 周正式验收已签署

---

## 1. 范围与边界

本报告覆盖 5 个 P0 表达队列：`GSE165004`、`GSE183555`、`GSE65099`、`GSE203346` 和 `GSE70493`。本周只进行数据完整性、平台、表达分布、PCA、样本相关、技术重复和离群标志评估，不进行差异表达、通路、WGCNA、单细胞、甲基化、MR 或共定位分析。

所有原始矩阵保持只读。重新生成的基因过滤矩阵位于 `data/processed/qc/`，可由 `analysis/01_qc/04_p0_expression_qc.py` 再生成。

---

## 2. 输入与映射完整性

{integrity_md}

5 个数据集的样本映射 GSM 集合与表达矩阵列集合完全一致。`GSE203346` 在供者级分析中按 `source_subject_id + tissue` 聚合，其中 `17A020366` 和 `17A031043` 按王婧批准的策略 A 仅使用技术表现更稳定的单个文库；`GSE70493` 在供者级分析中按 `source_subject_id` 取中位数。GSM 数没有被解释为独立受试者数。

---

## 3. 平台核验

{platform_md}

平台信息以 series matrix 的 `!Series_platform_id` 和 `!Sample_instrument_model` 为准。第 3 周 `covariate_availability.csv` 中 `GSE165004` 和 `GSE183555` 的平台备注存在登记错误，本周已在源脚本中修正并重新生成：前者应为 `GPL16699`，后者应为 `GPL21697`。该修正不改变任何已签署的样本、分组、重复或矩阵列映射。

---

## 4. QC 规则

1. 芯片数据使用作者提供的背景校正、分位数标准化 log2 表达值；
2. `GSE183555` 使用原始 count 计算 CPM，要求至少在 25% 样本中 `CPM>=1`，再计算 `log2(CPM+1)`；
3. `GSE65099` 使用 TPM，要求至少在 25% 样本中 `TPM>=1`，再计算 `log2(TPM+1)`；
4. `GSE203346` 使用作者提供的 `log2(TPM+1)`，要求至少在 25% 样本中表达值大于 0；
5. 各数据集分别计算，不跨平台合并原始值；
6. PCA 和样本相关使用每个分析层前 2,000 个高变特征；
7. PCA 前对特征进行中心化和标准化，最多保留 5 个主成分；
8. 技术文库先做文库级 QC，再按供者或受试者取中位数；
9. 异常阈值采用组内中位数/MAD、样本相关和 PCA 稳健距离共同判断；
10. 自动结果只标记 `review` 或 `exclude_candidate`，不自动删除样本。

---

## 5. 分析层和 PCA 概览

{stratum_md}

共生成 {len(plotted_strata)} 个 PCA 分析层和对应的样本相关热图。技术重复同时以文库级和供者级展示，以便区分“文库技术异常”和“受试者生物学异常”。

---

## 6. 技术重复一致性

{replicates_md}

{replicate_decision}

### 人工批准的技术重复处理

{decision_md}

说明：策略 A 只影响受试者或供者级聚合。所有原始文库和文库级 QC 记录继续保留；被省略的 `GSM6167371` 和 `GSM6167388` 不进入相应供者的胎盘聚合值。

---

## 7. QC 标志

自动标志总数：{len(flags)}；其中 `review` 为 {len(review_flags)}，`exclude_candidate` 为 {len(candidate_flags)}。

{flag_md}

`exclude_candidate` 不是已排除样本。任何排除必须由王婧复核原始 metadata、表达分布、PCA 和相关图后确认，并在主分析中同时报告排除前后结果。

---

## 8. 纳排建议

{recommendation_md}

本轮没有自动排除任何样本，也没有从原始或文库级矩阵中删除样本。王婧已确认对两个低一致性技术重复供者采用策略 A：`17A020366` 仅用 `GSM6167370` 生成供者级聚合值，`17A031043` 仅用 `GSM6167387` 生成供者级聚合值。`GSE165004` 主比较严格保留 Control 与 RPL 的 48 个受试者，UIF 的 24 个样本只用于独立描述；`GSE203346` 主分析仍为胎盘 41 名供者，脐带血 41 名供者单独处理；`GSE65099` 的 C8 继续保留并进入包含、排除和仅 C8 三种敏感性分析。

{poor_duplicate_text}

---

## 9. 限制和解释边界

1. `GSE165004` 只能核实队列层面的年龄小于 35 岁和周期第 19–21 天，缺少逐人年龄、BMI 和精确取样日；
2. `GSE183555` 缺少精确临床协变量，且属于子宫内膜腺体；
3. `GSE65099` 的 M10 BMI 缺失，C8 表型标签冲突；
4. `GSE203346` 的胎盘和脐带血必须分开分析，且同一供者多组织不是独立受试者；
5. `GSE70493` 缺少年龄、BMI、孕周等协变量，34/63 个 `Sample_description` 与分组冲突；
6. QC 聚类或组间分离本身不构成差异表达证据；
7. 本周未评估差异表达、共表达模块、细胞组成或因果机制。

---

## 10. 输出文件

- `results/tables/p0_qc_sample_metrics.csv`
- `results/tables/p0_qc_feature_summary.csv`
- `results/tables/p0_qc_input_integrity.csv`
- `results/tables/p0_qc_platform_checks.csv`
- `results/tables/p0_qc_pca_variance.csv`
- `results/tables/p0_qc_pca_scores.csv`
- `results/tables/p0_qc_correlations_long.csv`
- `results/tables/p0_qc_flags.csv`
- `results/tables/p0_qc_technical_replicates.csv`
- `results/tables/p0_qc_replicate_decisions.csv`
- `results/tables/p0_qc_recommendations.csv`
- `results/tables/p0_qc_sha256sums_v1.txt`
- `figures/p0_qc_pca_*.png`
- `figures/p0_qc_correlation_*.png`

脚本入口：

```powershell
python analysis/01_qc/04_p0_expression_qc.py
```
"""
    (docs / "qc_primary_datasets.md").write_text(report, encoding="utf-8")

    if candidate_flags.empty:
        candidate_sentence = (
            "没有样本同时满足预设的 exclusion-candidate 条件。"
        )
    else:
        candidate_sentence = (
            f"共有 {len(candidate_flags)} 条样本级记录同时满足预设的 exclusion-candidate "
            "条件；任何排除均须先经人工复核。"
        )

    go_no_go = f"""# 第 4 周 Go/No-go G1 技术结论

**日期：** {current_date}
**技术状态：** GO with restrictions
**人类确认状态：** 已由王婧正式验收；签署编号 {WEEK4_ACCEPTANCE_ID}
**自动排除：** 0

---

## 1. 映射与完整性门槛

- [x] 5 个 P0 表达队列的 sample map GSM 集合与矩阵列集合一致；
- [x] `GSE203346` 的 84 个 GSM、41 名供者、43 个胎盘文库和 41 个脐带血文库保持可追溯；
- [x] `GSE70493` 的 63 个 GSM 和 55 名受试者保持可追溯；
- [x] 技术重复已生成文库级检查；两个低一致性供者已按王婧确认的策略 A 锁定供者级输入；
- [x] `GSE65099` 的 C8 敏感性规则未改变；
- [x] 本周未打开 P1/P2 结果数据。

## 2. 结论

**G1 技术结论为 `GO with restrictions`。**

两个主发现队列可进入下一阶段的主分析建模，但必须保留以下限制：

1. `GSE165004` 的主比较只包括 Control 与 RPL 的 48 名受试者；UIF 不进入主比较；
2. `GSE165004` 的年龄、BMI 和精确取样日只能在队列层面描述，不能用未提供的逐人协变量建模；
3. `GSE203346` 的主分析只使用胎盘供者级矩阵，脐带血单独分析；
4. `GSE203346` 的 41 名供者不能被 84 个 GSM 替代；
5. `GSE70493` 的外部复现以 55 名受试者为推断单位，不把技术文库计为独立样本；
6. `GSE65099` 必须报告包含 C8、排除 C8 和仅 C8 三种敏感性结果；
7. 所有 QC `review` 标志保留并进入敏感性分析，不因图形外观自动删除。
8. `GSE203346` 的 `17A020366` 和 `17A031043` 仅供者级聚合采用策略 A；文库级 QC 保留全部原始文库。

## 3. QC 复核事项

{candidate_sentence}

共标记 {len(flags)} 个需要人工查看的样本级记录，其中 exclusion candidate 为 {len(candidate_flags)} 个。完整清单见 `results/tables/p0_qc_flags.csv`。

{poor_duplicate_text}

{duplicate_detail_md}

{duplicate_choice_md}

王婧已确认两个供者均采用策略 A。`17A020366` 仅供者级聚合使用 `GSM6167370`，`17A031043` 仅供者级聚合使用 `GSM6167387`；两个低检出文库仍保留在文库级 QC 和原始矩阵中，可完整追溯。

## 4. 进入下一阶段的条件

- [x] 王婧确认无样本需要排除，或明确列出获批排除样本及理由；
- [x] 王婧为 `GSE203346:17A020366` 确认策略 A；
- [x] 王婧为 `GSE203346:17A031043` 确认策略 A；
- [x] 王婧确认 `GSE165004` 的 48 人主比较和队列级期相解释；
- [x] 王婧确认 `GSE203346` 胎盘 41 名供者与脐带血 41 名供者拆分；
- [x] 王婧确认 G1 为 `GO with restrictions`。

人工验收已完成，可进入第 5 周主分析建模。正式签署记录见 `docs/week4_signature_record.md`。
"""
    (docs / "week4_go_no_go_g1.md").write_text(go_no_go, encoding="utf-8")

    checklist = f"""# 第 4 周人工复核清单

**日期：** {current_date}
**负责人：** 王婧
**状态：** 已复核并完成正式验收；签署编号 {WEEK4_ACCEPTANCE_ID}

---

## 1. 必须查看的文件

- [x] `docs/qc_primary_datasets.md`
- [x] `docs/week4_go_no_go_g1.md`
- [x] `results/tables/p0_qc_input_integrity.csv`
- [x] `results/tables/p0_qc_platform_checks.csv`
- [x] `results/tables/p0_qc_sample_metrics.csv`
- [x] `results/tables/p0_qc_flags.csv`
- [x] `results/tables/p0_qc_technical_replicates.csv`
- [x] `results/tables/p0_qc_replicate_decisions.csv`
- [x] `results/tables/p0_qc_recommendations.csv`

## 2. 关键确认点

- [x] `GSE165004` 主比较只使用 Control 与 RPL 的 48 名受试者，UIF 仅独立描述；
- [x] 接受 `GSE165004` 只能核实队列层面的年龄和周期期相；
- [x] `GSE203346` 胎盘主分析为 41 名供者，脐带血 41 名供者单独分析；
- [x] 确认两个低一致性技术重复供者采用策略 A，普通重复仍按中位数聚合；
- [x] `GSE203346:17A020366` 仅供者级聚合使用 `GSM6167370`；
- [x] `GSE203346:17A031043` 仅供者级聚合使用 `GSM6167387`；
- [x] `GSE70493` 外部复现以 55 名受试者为推断单位；
- [x] `GSE65099` 的 C8 继续执行包含、排除和仅 C8 三种敏感性分析；
- [x] 本轮任何 `exclude_candidate` 均未自动排除；
- [x] 如无进一步排除，确认所有可映射样本进入主分析或预设敏感性分析。

## 3. 技术重复供者处理决策

{duplicate_detail_md}

处理策略：

- A：使用质量较高且技术表现更稳定的单个文库；
- B：按供者取中位数，并对该供者执行 leave-one-library-out 敏感性分析；
- C：排除该供者。

王婧已确认两个供者均采用策略 A。

已确认的处理：

{duplicate_choice_md}

## 4. QC 标志复核

{flag_md}

{poor_duplicate_text}

## 5. 已确认原文

> 本人王婧已审阅《RSA_GDM_project 第 4 周 P0 主数据集表达质量控制报告》，日期 2026-11-15，确认 5 个 P0 表达队列的输入完整性和 QC 标志；确认 `GSE203346:17A020366` 和 `GSE203346:17A031043` 均采用策略 A，仅供者级聚合保留技术表现更稳定的单个文库；确认 GSE165004 的 48 人主比较、GSE203346 的胎盘 41 名供者与脐带血拆分，并同意以 `GO with restrictions` 进入第 5 周分析。

**记录时间：** {WEEK4_ACCEPTANCE_RECORDED_AT}

**签署方式：** 项目内部电子确认（Codex 对话原文）
"""
    (docs / "week4_human_review_checklist.md").write_text(
        checklist,
        encoding="utf-8",
    )

    acceptance = f"""# 第 4 周任务包技术验收记录

**任务包：** WP1-07 P0 主数据集表达 QC
**执行日期：** {current_date}
**技术状态：** 已完成
**人工复核：** 已完成
**正式验收：** 已签署，编号 {WEEK4_ACCEPTANCE_ID}

---

## 1. 技术交付

- [x] 核对 5 个 P0 表达队列的平台和仪器；
- [x] 核对 sample map 与矩阵列 GSM 集合；
- [x] 生成样本中位表达、IQR、检出率、缺失率和文库总量；
- [x] 生成文库级和受试者级 PCA；
- [x] 生成样本相关矩阵和长表；
- [x] 检查 `GSE203346` 和 `GSE70493` 的技术重复；
- [x] 生成 QC `review` 和 `exclude_candidate` 标志；
- [x] 生成可追溯纳排建议；
- [x] 生成 P0 基因过滤矩阵；
- [x] 生成 SHA256 输出清单；
- [x] 未运行差异表达、通路、WGCNA、单细胞、甲基化或遗传分析。

## 2. 自动 QC 数量

- 样本级分析记录：{len(metrics)}
- 被标记的复核记录：{len(flags)}
- exclusion candidate 记录：{len(candidate_flags)}
- 自动排除样本：0
- PCA/相关图：{len(plotted_strata) * 2}

## 3. 当前结论

自动技术 QC 已完成，G1 技术结论为 `GO with restrictions`。王婧已于 {WEEK4_CONFIRMATION_DATE} 完成正式验收，确认 5 个 P0 队列的输入完整性和 QC 标志、两个供者采用策略 A、`GSE165004` 的 48 人主比较以及 `GSE203346` 的胎盘与脐带血拆分。项目可进入第 5 周主分析建模。
"""
    (docs / "week4_acceptance.md").write_text(acceptance, encoding="utf-8")

    strategy_decision = f"""# 第 4 周技术重复处理决定

**决定编号：** W4-REP-{current_date.replace('-', '')}
**日期：** {current_date}
**决定人：** 王婧
**决定来源：** 项目对话中的明确确认：“A：保留技术表现更稳定的单个文库。”
**状态：** 已确认并写入 QC 流程

---

## 决定内容

- `GSE203346:17A020366:placenta`：采用策略 A，仅供者级聚合保留 `GSM6167370`；`GSM6167371` 不进入供者级聚合。
- `GSE203346:17A031043:placenta`：采用策略 A，仅供者级聚合保留 `GSM6167387`；`GSM6167388` 不进入供者级聚合。
- 两个被省略文库仍保留在原始矩阵和文库级 QC 中，不视为从研究数据中自动删除。
- `GSE203346` 胎盘供者级推断单位仍为 41 名供者。

## 已批准的处理表

{decision_md}

## 执行边界

策略 A 只改变两个低一致性技术重复供者的供者级聚合输入，不改变第 3 周已签署的 GSM-受试者-组织映射，也不改变其他常规技术重复的中位数聚合规则。
"""
    (docs / "week4_strategy_decision.md").write_text(
        strategy_decision,
        encoding="utf-8",
    )


def main() -> None:
    args = parse_args()
    project_root = args.project_root.resolve()
    ensure_directories(project_root)
    summary = write_outputs(project_root, args.skip_matrices)
    print("Week 4 P0 expression QC completed")
    for key, value in summary.items():
        print(f"{key}: {value}")


if __name__ == "__main__":
    main()
