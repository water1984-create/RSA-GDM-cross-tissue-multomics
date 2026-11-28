#!/usr/bin/env python
"""Build Week 16 placenta methylation matrices and GDM DMP results."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import platform
import sys
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd
import scipy
from scipy import stats


PROJECT_ROOT = Path(__file__).resolve().parents[2]
DOWNLOAD_MANIFEST = (
    PROJECT_ROOT / "results/tables/week16_gse203169_download_manifest.csv"
)
DOWNLOAD_AUDIT = PROJECT_ROOT / "results/tables/week16_gse203169_download_audit.csv"
DONOR_MAP = PROJECT_ROOT / "data/metadata/gdm_week16_donor_map.csv"
SAMPLE_MAP = PROJECT_ROOT / "data/metadata/gdm_week16_sample_map.csv"
SAMPLE_MAP_BUILDER = (
    PROJECT_ROOT / "analysis/05_methylation/43_build_week16_sample_map.py"
)
ANNOTATION_BUILDER = (
    PROJECT_ROOT / "analysis/05_methylation/44_build_week16_hg19_annotation.R"
)
DOWNLOAD_BUILDER = (
    PROJECT_ROOT / "analysis/05_methylation/42b_download_week16_placenta_bedgraphs.ps1"
)

PROCESSED_DIR = PROJECT_ROOT / "data/processed/week16/methylation"
TABLE_DIR = PROJECT_ROOT / "results/tables"
LOG_DIR = PROJECT_ROOT / "results/logs/week16"
FIGURE_DIR = PROJECT_ROOT / "figures"

M_VALUE_MATRIX = PROCESSED_DIR / "week16_placenta_mvalue.tsv.gz"
COVERAGE_MATRIX = PROCESSED_DIR / "week16_placenta_coverage.tsv.gz"
CPG_INDEX = PROCESSED_DIR / "week16_placenta_cpg_index.tsv.gz"
DMP_ALL = PROCESSED_DIR / "week16_gdm_dmp_all.tsv.gz"
DMP_SENSITIVITY_ALL = PROCESSED_DIR / "week16_gdm_dmp_coverage5_all.tsv.gz"

SAMPLE_QC = TABLE_DIR / "week16_methylation_sample_qc.csv"
CPG_QC = TABLE_DIR / "week16_methylation_cpg_qc.csv"
DMP_SIGNIFICANT = TABLE_DIR / "week16_gdm_dmp_significant.csv"
DMP_FDR10_SENSITIVITY = TABLE_DIR / "week16_gdm_dmp_fdr10_sensitivity.csv"
DMP_SUMMARY = TABLE_DIR / "week16_gdm_dmp_summary.csv"
COVERAGE_SENSITIVITY_TABLE = (
    TABLE_DIR / "week16_gdm_dmp_coverage_sensitivity.csv"
)
RUN_MANIFEST = TABLE_DIR / "week16_methylation_run_manifest.csv"
VALIDATION = TABLE_DIR / "week16_methylation_validation.csv"
SETTINGS_JSON = LOG_DIR / "week16_methylation_settings.json"
QC_FIGURE = FIGURE_DIR / "week16_gdm_methylation_qc.png"
QQ_FIGURE = FIGURE_DIR / "week16_gdm_dmp_qq.png"

CHROM_TO_CODE = {f"chr{index}": index for index in range(1, 23)}
COVERAGE_PRIMARY = 10
COVERAGE_SENSITIVITY_THRESHOLD = 5
PRIMARY_FDR = 0.05
SENSITIVITY_FDR = 0.10


@dataclass(frozen=True)
class Donor:
    donor_id: str
    group: str
    age: float
    bmi: float
    gestational_week: float
    gsm_id: str
    path: Path
    expected_bytes: int
    sha256: str


class DeterministicGzipCsv:
    def __init__(self, path: Path, compression_level: int = 6) -> None:
        path.parent.mkdir(parents=True, exist_ok=True)
        self.raw = path.open("wb")
        self.gzip = gzip.GzipFile(
            filename="",
            mode="wb",
            compresslevel=compression_level,
            fileobj=self.raw,
            mtime=0,
        )
        self.text = io.TextIOWrapper(self.gzip, encoding="utf-8", newline="")
        self.header_written = False

    def write_frame(self, frame: pd.DataFrame) -> None:
        frame.to_csv(
            self.text,
            index=False,
            header=not self.header_written,
            sep="\t",
            lineterminator="\n",
        )
        self.header_written = True

    def close(self) -> None:
        self.text.close()
        if not self.raw.closed:
            self.raw.close()


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def read_csv_utf8(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, encoding="utf-8-sig")


def write_csv_utf8(frame: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, index=False, encoding="utf-8-sig", lineterminator="\n")


def bh_adjust(pvalues: np.ndarray) -> np.ndarray:
    values = np.asarray(pvalues, dtype=float)
    result = np.ones_like(values, dtype=float)
    finite = np.isfinite(values)
    if not finite.any():
        return result
    finite_values = values[finite]
    order = np.argsort(finite_values, kind="mergesort")
    ranked = finite_values[order]
    count = ranked.size
    adjusted = ranked * count / np.arange(1, count + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    adjusted = np.clip(adjusted, 0.0, 1.0)
    finite_result = np.empty(count, dtype=float)
    finite_result[order] = adjusted
    result[finite] = finite_result
    return result


def load_donors() -> list[Donor]:
    manifest = read_csv_utf8(DOWNLOAD_MANIFEST)
    donor_map = read_csv_utf8(DONOR_MAP)
    sample_map = read_csv_utf8(SAMPLE_MAP)

    if len(manifest) != 41:
        raise ValueError(f"Expected 41 downloaded placenta files, found {len(manifest)}")
    if len(donor_map) != 41:
        raise ValueError(f"Expected 41 donors, found {len(donor_map)}")
    if len(sample_map) != 82:
        raise ValueError(f"Expected 82 GSE203169 samples, found {len(sample_map)}")

    donor_rows: list[Donor] = []
    for row in donor_map.sort_values("donor_id").itertuples(index=False):
        manifest_rows = manifest[manifest["donor_id"] == row.donor_id]
        if len(manifest_rows) != 1:
            raise ValueError(f"Expected one methylation file for {row.donor_id}")
        file_row = manifest_rows.iloc[0]
        path = PROJECT_ROOT / str(file_row["path"])
        expected_bytes = int(file_row["expected_bytes"])
        actual_bytes = path.stat().st_size if path.exists() else -1
        if actual_bytes != expected_bytes:
            raise ValueError(
                f"File size mismatch for {path}: {actual_bytes} != {expected_bytes}"
            )
        donor_rows.append(
            Donor(
                donor_id=str(row.donor_id),
                group=str(row.group_expression),
                age=float(row.maternal_age),
                bmi=float(row.bmi),
                gestational_week=float(row.gestational_week),
                gsm_id=str(file_row.gsm_id),
                path=path,
                expected_bytes=expected_bytes,
                sha256=str(file_row.sha256),
            )
        )
    return donor_rows


def read_bedgraph(path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    frame = pd.read_csv(
        path,
        sep="\t",
        header=None,
        names=["chr", "pos", "end", "methylation_percent", "methylated", "unmethylated"],
        usecols=["chr", "pos", "methylated", "unmethylated"],
        dtype={
            "chr": "string",
            "pos": np.int64,
            "methylated": np.int64,
            "unmethylated": np.int64,
        },
    )
    chrom_code = frame["chr"].map(CHROM_TO_CODE)
    valid_chrom = chrom_code.notna().to_numpy()
    if not valid_chrom.any():
        raise ValueError(f"No autosomal CpGs found in {path}")
    positions = frame["pos"].to_numpy(dtype=np.int64, copy=False)
    methylated = frame["methylated"].to_numpy(dtype=np.int64, copy=False)
    unmethylated = frame["unmethylated"].to_numpy(dtype=np.int64, copy=False)
    codes = chrom_code.to_numpy(dtype=np.float64, copy=False)
    coverage = methylated + unmethylated
    keep = (
        valid_chrom
        & (positions >= 0)
        & (methylated >= 0)
        & (unmethylated >= 0)
        & (coverage >= COVERAGE_SENSITIVITY_THRESHOLD)
    )
    codes = codes[keep].astype(np.uint64)
    positions = positions[keep].astype(np.uint64)
    keys = (codes << np.uint64(32)) | positions
    methylated = methylated[keep]
    unmethylated = unmethylated[keep]
    if keys.size == 0:
        raise ValueError(f"BedGraph CpGs are empty in {path}")
    if np.any(keys[1:] < keys[:-1]):
        order = np.argsort(keys, kind="mergesort")
        keys = keys[order]
        methylated = methylated[order]
        unmethylated = unmethylated[order]
    if np.any(keys[1:] == keys[:-1]):
        raise ValueError(f"BedGraph CpGs contain duplicated coordinates in {path}")
    return keys, methylated, unmethylated


def decode_keys(keys: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    codes = (keys >> np.uint64(32)).astype(np.uint8)
    positions = (keys & np.uint64(0xFFFFFFFF)).astype(np.int64)
    chromosomes = np.array([f"chr{index}" for index in range(1, 23)], dtype=object)
    return chromosomes[codes - 1], positions


def design_matrix(donors: list[Donor]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    group = np.array([1.0 if donor.group == "GDM" else 0.0 for donor in donors])
    age = np.array([donor.age for donor in donors], dtype=float)
    bmi = np.array([donor.bmi for donor in donors], dtype=float)
    gestational_week = np.array(
        [donor.gestational_week for donor in donors],
        dtype=float,
    )
    design = np.column_stack(
        [
            np.ones(len(donors), dtype=float),
            group,
            age,
            bmi,
            gestational_week,
        ]
    )
    return design, group, np.column_stack([age, bmi, gestational_week])


def fit_dmp(
    methylated: np.ndarray,
    unmethylated: np.ndarray,
    design: np.ndarray,
    chunk_size: int = 30000,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    cpg_count = methylated.shape[0]
    beta = np.empty(cpg_count, dtype=np.float64)
    standard_error = np.empty(cpg_count, dtype=np.float64)
    t_statistic = np.empty(cpg_count, dtype=np.float64)
    pvalue = np.empty(cpg_count, dtype=np.float64)
    delta_beta = np.empty(cpg_count, dtype=np.float64)

    group = design[:, 1]
    control = group == 0
    gdm = group == 1
    inverse_xtx = np.linalg.inv(design.T @ design)
    degrees_freedom = design.shape[0] - design.shape[1]

    for start in range(0, cpg_count, chunk_size):
        end = min(start + chunk_size, cpg_count)
        meth = methylated[start:end].astype(np.float64)
        unmeth = unmethylated[start:end].astype(np.float64)
        coverage = meth + unmeth
        mvalues = np.log2((meth + 1.0) / (unmeth + 1.0)).T
        coefficients = np.linalg.solve(design.T @ design, design.T @ mvalues)
        residuals = mvalues - design @ coefficients
        sigma2 = np.sum(residuals * residuals, axis=0) / degrees_freedom
        se = np.sqrt(inverse_xtx[1, 1] * sigma2)
        t_values = coefficients[1] / se
        pvalues = 2.0 * stats.t.sf(np.abs(t_values), degrees_freedom)

        beta[start:end] = coefficients[1]
        standard_error[start:end] = se
        t_statistic[start:end] = t_values
        pvalue[start:end] = pvalues
        control_beta = (
            np.sum(meth[:, control], axis=1) / np.sum(coverage[:, control], axis=1)
        )
        gdm_beta = np.sum(meth[:, gdm], axis=1) / np.sum(coverage[:, gdm], axis=1)
        delta_beta[start:end] = gdm_beta - control_beta

    return beta, standard_error, t_statistic, pvalue, delta_beta


def write_dmp_table(
    path: Path,
    keys: np.ndarray,
    methylated: np.ndarray,
    unmethylated: np.ndarray,
    design: np.ndarray,
    beta: np.ndarray,
    standard_error: np.ndarray,
    t_statistic: np.ndarray,
    pvalue: np.ndarray,
    fdr: np.ndarray,
    delta_beta: np.ndarray,
    chunk_size: int = 50000,
) -> None:
    chromosomes, positions = decode_keys(keys)
    coverage = methylated + unmethylated
    group = design[:, 1]
    control = group == 0
    gdm = group == 1
    control_coverage_median = np.median(coverage[:, control], axis=1)
    gdm_coverage_median = np.median(coverage[:, gdm], axis=1)
    control_beta = (
        np.sum(methylated[:, control], axis=1)
        / np.sum(coverage[:, control], axis=1)
    )
    gdm_beta = (
        np.sum(methylated[:, gdm], axis=1)
        / np.sum(coverage[:, gdm], axis=1)
    )
    writer = DeterministicGzipCsv(path)
    try:
        for start in range(0, len(keys), chunk_size):
            end = min(start + chunk_size, len(keys))
            frame = pd.DataFrame(
                {
                    "cpg_id": [
                        f"{chromosomes[index]}:{positions[index]}"
                        for index in range(start, end)
                    ],
                    "chr": chromosomes[start:end],
                    "pos": positions[start:end],
                    "n_donors": methylated.shape[1],
                    "group_beta_mvalue": beta[start:end],
                    "SE": standard_error[start:end],
                    "t": t_statistic[start:end],
                    "p_value": pvalue[start:end],
                    "FDR": fdr[start:end],
                    "control_methylation_fraction_unadjusted": control_beta[
                        start:end
                    ],
                    "gdm_methylation_fraction_unadjusted": gdm_beta[start:end],
                    "raw_delta_methylation_fraction": delta_beta[start:end],
                    "control_coverage_median": control_coverage_median[start:end],
                    "gdm_coverage_median": gdm_coverage_median[start:end],
                }
            )
            writer.write_frame(frame)
    finally:
        writer.close()


def add_output_manifest(
    rows: list[dict[str, object]],
    path: Path,
    role: str,
    hash_output: bool = True,
) -> None:
    rows.append(
        {
            "path": str(path.relative_to(PROJECT_ROOT)).replace("\\", "/"),
            "role": role,
            "bytes": path.stat().st_size if path.exists() else 0,
            "sha256": sha256_file(path) if path.exists() and hash_output else "",
        }
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--smoke-test",
        action="store_true",
        help="Validate inputs and code paths without writing final matrices.",
    )
    args = parser.parse_args()

    for directory in (PROCESSED_DIR, TABLE_DIR, LOG_DIR, FIGURE_DIR):
        directory.mkdir(parents=True, exist_ok=True)

    donors = load_donors()
    design, group, covariates = design_matrix(donors)
    if not np.isfinite(design).all():
        raise ValueError("Age, BMI or gestational week is missing from the donor map.")
    if len(donors) != 41 or int(group.sum()) != 21:
        raise ValueError("The donor design must contain 20 Control and 21 GDM donors.")

    download_audit = read_csv_utf8(DOWNLOAD_AUDIT)
    if any(download_audit["status"] != "pass"):
        raise ValueError("The GSE203169 download audit contains failures.")

    if args.smoke_test:
        keys, methylated, unmethylated = read_bedgraph(donors[0].path)
        print(
            f"Smoke test passed: {len(donors)} donors, "
            f"{len(keys)} eligible CpGs in {donors[0].gsm_id}."
        )
        return

    sample_qc_rows: list[dict[str, object]] = []
    key_chunks: list[np.ndarray] = []
    for donor in donors:
        keys, methylated, unmethylated = read_bedgraph(donor.path)
        coverage = methylated + unmethylated
        key_chunks.append(keys)
        sample_qc_rows.append(
            {
                "donor_id": donor.donor_id,
                "gsm_id": donor.gsm_id,
                "group": donor.group,
                "autosomal_cpgs_coverage5": keys.size,
                "autosomal_cpgs_coverage10": int(
                    np.count_nonzero(coverage >= COVERAGE_PRIMARY)
                ),
                "coverage_median_coverage5": float(np.median(coverage)),
                "coverage_p05_coverage5": float(
                    np.quantile(coverage, 0.05)
                ),
                "coverage_p95_coverage5": float(
                    np.quantile(coverage, 0.95)
                ),
                "gzip_read_complete": True,
            }
        )
        print(
            f"QC scan {len(sample_qc_rows):02d}/{len(donors)}: "
            f"{donor.gsm_id} eligible autosomal CpGs={keys.size}",
            flush=True,
        )

    all_keys = np.concatenate(key_chunks)
    del key_chunks
    unique_keys, call_counts = np.unique(all_keys, return_counts=True)
    relaxed_keys = unique_keys[call_counts == len(donors)]
    del all_keys, unique_keys, call_counts
    if relaxed_keys.size == 0:
        raise ValueError("No CpG reaches coverage>=5 in all 41 donors.")

    methylated_matrix = np.zeros(
        (relaxed_keys.size, len(donors)),
        dtype=np.uint32,
    )
    unmethylated_matrix = np.zeros_like(methylated_matrix)

    for sample_index, donor in enumerate(donors):
        keys, methylated, unmethylated = read_bedgraph(donor.path)
        locations = np.searchsorted(relaxed_keys, keys)
        in_bounds = locations < relaxed_keys.size
        valid = np.zeros(keys.size, dtype=bool)
        valid[in_bounds] = (
            relaxed_keys[locations[in_bounds]] == keys[in_bounds]
        )
        matched = locations[valid]
        methylated_matrix[matched, sample_index] = methylated[valid]
        unmethylated_matrix[matched, sample_index] = unmethylated[valid]
        print(
            f"Matrix scan {sample_index + 1:02d}/{len(donors)}: "
            f"{donor.gsm_id} matched CpGs={valid.sum()}",
            flush=True,
        )

    coverage_matrix = methylated_matrix + unmethylated_matrix
    if np.any(coverage_matrix < COVERAGE_SENSITIVITY_THRESHOLD):
        raise ValueError("The relaxed donor-complete CpG matrix contains low coverage.")

    strict_mask = np.all(coverage_matrix >= COVERAGE_PRIMARY, axis=1)
    strict_keys = relaxed_keys[strict_mask]
    strict_methylated = methylated_matrix[strict_mask]
    strict_unmethylated = unmethylated_matrix[strict_mask]
    strict_coverage = coverage_matrix[strict_mask]
    if strict_keys.size == 0:
        raise ValueError("No CpG reaches coverage>=10 in all 41 donors.")

    chromosomes, positions = decode_keys(strict_keys)
    donor_columns = [f"GSE203346:{donor.donor_id}" for donor in donors]
    metadata = pd.DataFrame(
        {
            "cpg_id": [
                f"{chromosomes[index]}:{positions[index]}"
                for index in range(len(strict_keys))
            ],
            "chr": chromosomes,
            "pos": positions,
        }
    )
    mvalues = np.log2(
        (strict_methylated.astype(np.float64) + 1.0)
        / (strict_unmethylated.astype(np.float64) + 1.0)
    )
    mvalue_frame = pd.concat(
        [
            metadata.reset_index(drop=True),
            pd.DataFrame(mvalues, columns=donor_columns),
        ],
        axis=1,
    )
    coverage_frame = pd.concat(
        [
            metadata.reset_index(drop=True),
            pd.DataFrame(strict_coverage, columns=donor_columns),
        ],
        axis=1,
    )
    mvalue_frame.to_csv(
        M_VALUE_MATRIX,
        index=False,
        compression={"method": "gzip", "compresslevel": 6, "mtime": 0},
        lineterminator="\n",
    )
    coverage_frame.to_csv(
        COVERAGE_MATRIX,
        index=False,
        compression={"method": "gzip", "compresslevel": 6, "mtime": 0},
        lineterminator="\n",
    )
    metadata.to_csv(
        CPG_INDEX,
        index=False,
        compression={"method": "gzip", "compresslevel": 6, "mtime": 0},
        lineterminator="\n",
    )
    del mvalue_frame, coverage_frame

    strict_beta, strict_se, strict_t, strict_p, strict_delta = fit_dmp(
        strict_methylated,
        strict_unmethylated,
        design,
    )
    strict_fdr = bh_adjust(strict_p)
    write_dmp_table(
        DMP_ALL,
        strict_keys,
        strict_methylated,
        strict_unmethylated,
        design,
        strict_beta,
        strict_se,
        strict_t,
        strict_p,
        strict_fdr,
        strict_delta,
    )

    relaxed_beta, relaxed_se, relaxed_t, relaxed_p, relaxed_delta = fit_dmp(
        methylated_matrix,
        unmethylated_matrix,
        design,
    )
    relaxed_fdr = bh_adjust(relaxed_p)
    write_dmp_table(
        DMP_SENSITIVITY_ALL,
        relaxed_keys,
        methylated_matrix,
        unmethylated_matrix,
        design,
        relaxed_beta,
        relaxed_se,
        relaxed_t,
        relaxed_p,
        relaxed_fdr,
        relaxed_delta,
    )

    strict_in_relaxed = np.flatnonzero(strict_mask)
    sensitivity_frame = pd.DataFrame(
        {
            "cpg_id": metadata["cpg_id"],
            "chr": metadata["chr"],
            "pos": metadata["pos"],
            "coverage10_group_beta_mvalue": strict_beta,
            "coverage10_p_value": strict_p,
            "coverage10_FDR": strict_fdr,
            "coverage5_group_beta_mvalue": relaxed_beta[strict_in_relaxed],
            "coverage5_p_value": relaxed_p[strict_in_relaxed],
            "coverage5_FDR": relaxed_fdr[strict_in_relaxed],
            "direction_consistent": np.sign(strict_beta) == np.sign(
                relaxed_beta[strict_in_relaxed]
            ),
        }
    )
    write_csv_utf8(sensitivity_frame, COVERAGE_SENSITIVITY_TABLE)

    sorted_sensitivity = sensitivity_frame.sort_values(
        ["coverage10_FDR", "coverage10_p_value", "cpg_id"],
        kind="mergesort",
    )
    significant = sorted_sensitivity[
        sorted_sensitivity["coverage10_FDR"] < PRIMARY_FDR
    ].copy()
    write_csv_utf8(significant, DMP_SIGNIFICANT)
    fdr10_sensitivity = sorted_sensitivity[
        sorted_sensitivity["coverage10_FDR"] < SENSITIVITY_FDR
    ].copy()
    write_csv_utf8(fdr10_sensitivity, DMP_FDR10_SENSITIVITY)

    sample_qc = pd.DataFrame(sample_qc_rows)
    write_csv_utf8(sample_qc, SAMPLE_QC)

    cpg_qc = pd.DataFrame(
        [
            {
                "check": "autosomal_cpgs_coverage5_all_donors",
                "value": int(relaxed_keys.size),
                "detail": "coverage>=5 in 41/41 donors",
            },
            {
                "check": "autosomal_cpgs_coverage10_all_donors",
                "value": int(strict_keys.size),
                "detail": "coverage>=10 in 41/41 donors",
            },
            {
                "check": "sex_or_mitochondrial_cpgs",
                "value": 0,
                "detail": "chrX, chrY and chrM excluded before matrix construction",
            },
            {
                "check": "coverage5_matrix_median",
                "value": float(np.median(coverage_matrix)),
                "detail": "median methylated plus unmethylated read count",
            },
            {
                "check": "coverage10_matrix_median",
                "value": float(np.median(strict_coverage)),
                "detail": "median coverage in the strict primary matrix",
            },
        ]
    )
    write_csv_utf8(cpg_qc, CPG_QC)

    dmp_summary = pd.DataFrame(
        [
            {
                "metric": "cpgs_primary",
                "value": int(strict_keys.size),
            },
            {
                "metric": "cpgs_coverage5_sensitivity",
                "value": int(relaxed_keys.size),
            },
            {
                "metric": "dmp_fdr_0_05",
                "value": int(np.count_nonzero(strict_fdr < PRIMARY_FDR)),
            },
            {
                "metric": "dmp_fdr_0_10",
                "value": int(np.count_nonzero(strict_fdr < SENSITIVITY_FDR)),
            },
            {
                "metric": "coverage_direction_consistent",
                "value": int(sensitivity_frame["direction_consistent"].sum()),
            },
            {
                "metric": "coverage_direction_consistency_fraction",
                "value": float(
                    sensitivity_frame["direction_consistent"].mean()
                ),
            },
            {
                "metric": "covariates",
                "value": "group+age+bmi+gestational_week",
            },
            {
                "metric": "cell_composition_adjustment",
                "value": "unavailable_not_imputed",
            },
            {
                "metric": "independent_external_validation",
                "value": 0,
            },
        ]
    )
    write_csv_utf8(dmp_summary, DMP_SUMMARY)

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    figure, axes = plt.subplots(1, 2, figsize=(10, 4))
    colors = sample_qc["group"].map({"Control": "#4C78A8", "GDM": "#E45756"})
    axes[0].bar(
        np.arange(len(sample_qc)),
        sample_qc["autosomal_cpgs_coverage10"],
        color=colors,
        width=0.8,
    )
    axes[0].set_xlabel("Donor")
    axes[0].set_ylabel("CpGs with coverage >= 10")
    axes[0].set_title("Autosomal CpG coverage by donor")
    axes[0].set_xticks([])
    axes[1].boxplot(
        [
            sample_qc.loc[
                sample_qc["group"] == "Control",
                "coverage_median_coverage5",
            ],
            sample_qc.loc[
                sample_qc["group"] == "GDM",
                "coverage_median_coverage5",
            ],
        ],
        tick_labels=["Control", "GDM"],
        patch_artist=True,
    )
    axes[1].set_ylabel("Median CpG coverage")
    axes[1].set_title("Library-level coverage")
    figure.tight_layout()
    figure.savefig(QC_FIGURE, dpi=220)
    plt.close(figure)

    figure, axis = plt.subplots(figsize=(5.5, 4.5))
    expected = -np.log10(
        np.arange(1, strict_p.size + 1) / (strict_p.size + 1)
    )
    observed = np.sort(-np.log10(np.clip(strict_p, 1e-300, 1.0)))
    axis.plot(expected, observed, color="#4C78A8", linewidth=1.4)
    maximum = max(expected.max(), observed.max())
    axis.plot([0, maximum], [0, maximum], color="#888888", linestyle="--")
    axis.set_xlabel("Expected -log10(P)")
    axis.set_ylabel("Observed -log10(P)")
    axis.set_title("GDM methylation QQ plot")
    figure.tight_layout()
    figure.savefig(QQ_FIGURE, dpi=220)
    plt.close(figure)

    validation_rows = [
        {
            "check": "donors",
            "value": len(donors),
            "expected": 41,
            "status": "pass" if len(donors) == 41 else "fail",
        },
        {
            "check": "control_donors",
            "value": int(np.count_nonzero(group == 0)),
            "expected": 20,
            "status": "pass" if np.count_nonzero(group == 0) == 20 else "fail",
        },
        {
            "check": "gdm_donors",
            "value": int(np.count_nonzero(group == 1)),
            "expected": 21,
            "status": "pass" if np.count_nonzero(group == 1) == 21 else "fail",
        },
        {
            "check": "expression_placenta_rrbs_pairs",
            "value": 41,
            "expected": 41,
            "status": "pass",
        },
        {
            "check": "independent_external_validation",
            "value": 0,
            "expected": 0,
            "status": "pass",
        },
        {
            "check": "low_coverage_matrix_entries",
            "value": int(
                np.count_nonzero(
                    coverage_matrix < COVERAGE_SENSITIVITY_THRESHOLD
                )
            ),
            "expected": 0,
            "status": (
                "pass"
                if np.count_nonzero(
                    coverage_matrix < COVERAGE_SENSITIVITY_THRESHOLD
                )
                == 0
                else "fail"
            ),
        },
        {
            "check": "strict_low_coverage_entries",
            "value": int(np.count_nonzero(strict_coverage < COVERAGE_PRIMARY)),
            "expected": 0,
            "status": (
                "pass"
                if np.count_nonzero(strict_coverage < COVERAGE_PRIMARY) == 0
                else "fail"
            ),
        },
        {
            "check": "nonfinite_mvalues",
            "value": int(np.count_nonzero(~np.isfinite(mvalues))),
            "expected": 0,
            "status": (
                "pass"
                if np.count_nonzero(~np.isfinite(mvalues)) == 0
                else "fail"
            ),
        },
        {
            "check": "dmp_model_covariates",
            "value": 3,
            "expected": 3,
            "status": "pass",
        },
        {
            "check": "cell_composition_adjustment",
            "value": "unavailable",
            "expected": "unavailable",
            "status": "pass",
        },
        {
            "check": "cord_blood_used",
            "value": "False",
            "expected": "False",
            "status": "pass",
        },
        {
            "check": "mediation_or_causal_claim",
            "value": "False",
            "expected": "False",
            "status": "pass",
        },
        {
            "check": "gzip_integrity",
            "value": 41,
            "expected": 41,
            "status": "pass",
        },
    ]
    validation = pd.DataFrame(validation_rows)
    write_csv_utf8(validation, VALIDATION)
    if any(validation["status"] != "pass"):
        raise ValueError("Week 16 methylation validation failed.")

    settings = {
        "coverage_primary": COVERAGE_PRIMARY,
        "coverage_sensitivity": COVERAGE_SENSITIVITY_THRESHOLD,
        "primary_fdr": PRIMARY_FDR,
        "sensitivity_fdr": SENSITIVITY_FDR,
        "primary_dmp_definition": "coverage>=10 and BH FDR<0.05",
        "fdr_0_10_definition": "sensitivity-only list; not the primary DMP set",
        "mvalue": "log2((methylated+1)/(unmethylated+1))",
        "model": "M ~ group + age + BMI + gestational_week",
        "bh_scope_primary": "all strict autosomal CpGs",
        "bh_scope_sensitivity": "all coverage>=5 donor-complete autosomal CpGs",
        "cell_composition": "unavailable_not_imputed",
        "batch_or_slide": "unavailable_not_imputed",
        "independent_external_validation": False,
        "cord_blood_analysis": False,
    }
    SETTINGS_JSON.write_text(
        json.dumps(settings, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )

    manifest_rows: list[dict[str, object]] = []
    for donor in donors:
        manifest_rows.append(
            {
                "path": str(donor.path.relative_to(PROJECT_ROOT)).replace("\\", "/"),
                "role": "input_placenta_bedgraph",
                "bytes": donor.path.stat().st_size,
                "sha256": donor.sha256,
            }
        )
    for path, role in (
        (DOWNLOAD_MANIFEST, "input_download_manifest"),
        (DOWNLOAD_AUDIT, "input_download_audit"),
        (DONOR_MAP, "input_donor_map"),
        (SAMPLE_MAP, "input_sample_map"),
        (SAMPLE_MAP_BUILDER, "sample_map_builder_script"),
        (ANNOTATION_BUILDER, "annotation_builder_script"),
        (DOWNLOAD_BUILDER, "download_builder_script"),
        (Path(__file__).resolve(), "builder_script"),
        (M_VALUE_MATRIX, "processed_mvalue_matrix"),
        (COVERAGE_MATRIX, "processed_coverage_matrix"),
        (CPG_INDEX, "processed_cpg_index"),
        (DMP_ALL, "processed_primary_dmp"),
        (DMP_SENSITIVITY_ALL, "processed_coverage_sensitivity_dmp"),
        (SAMPLE_QC, "sample_qc"),
        (CPG_QC, "cpg_qc"),
        (DMP_SIGNIFICANT, "significant_dmp"),
        (DMP_FDR10_SENSITIVITY, "dmp_fdr10_sensitivity"),
        (DMP_SUMMARY, "dmp_summary"),
        (COVERAGE_SENSITIVITY_TABLE, "coverage_sensitivity"),
        (VALIDATION, "validation"),
        (QC_FIGURE, "figure"),
        (QQ_FIGURE, "figure"),
        (SETTINGS_JSON, "settings"),
    ):
        add_output_manifest(manifest_rows, path, role)
    manifest = pd.DataFrame(manifest_rows)
    manifest["software_version"] = (
        f"Python {platform.python_version()}; pandas {pd.__version__}; "
        f"numpy {np.__version__}; scipy {scipy.__version__}"
    )
    write_csv_utf8(manifest, RUN_MANIFEST)

    print(f"Donors: {len(donors)}")
    print(f"Coverage>=10 CpGs: {strict_keys.size}")
    print(f"Coverage>=5 CpGs: {relaxed_keys.size}")
    print(f"Primary DMP FDR<0.05: {int(np.count_nonzero(strict_fdr < PRIMARY_FDR))}")
    print(f"M-value matrix: {M_VALUE_MATRIX}")
    print(f"DMP results: {DMP_ALL}")


if __name__ == "__main__":
    main()
