#!/usr/bin/env python
"""Run Week 16 donor-paired placental methylation-expression analysis."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import platform
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy import stats


PROJECT_ROOT = Path(__file__).resolve().parents[2]
M_VALUE_MATRIX = (
    PROJECT_ROOT
    / "data/processed/week16/methylation/week16_placenta_mvalue.tsv.gz"
)
COVERAGE_MATRIX = (
    PROJECT_ROOT
    / "data/processed/week16/methylation/week16_placenta_coverage.tsv.gz"
)
CPG_INDEX = (
    PROJECT_ROOT
    / "data/processed/week16/methylation/week16_placenta_cpg_index.tsv.gz"
)
EXPRESSION_MATRIX = (
    PROJECT_ROOT
    / "data/processed/discovery/GSE203346_gdm_primary_gene_matrix.tsv.gz"
)
ANNOTATION = (
    PROJECT_ROOT
    / "data/processed/week16/annotation/hg19_longest_transcript_annotation.tsv"
)
DONOR_MAP = PROJECT_ROOT / "data/metadata/gdm_week16_donor_map.csv"
SAMPLE_MAP_AUDIT = (
    PROJECT_ROOT / "results/tables/week16_gdm_eqtm_sample_map_audit.csv"
)
ANNOTATION_AUDIT = (
    PROJECT_ROOT / "results/tables/week16_gene_annotation_audit.csv"
)
SAMPLE_MAP = PROJECT_ROOT / "data/metadata/gdm_week16_sample_map.csv"
SAMPLE_MAP_BUILDER = (
    PROJECT_ROOT / "analysis/05_methylation/43_build_week16_sample_map.py"
)
ANNOTATION_BUILDER = (
    PROJECT_ROOT / "analysis/05_methylation/44_build_week16_hg19_annotation.R"
)
DMP_SIGNIFICANT = PROJECT_ROOT / "results/tables/week16_gdm_dmp_significant.csv"
GDM_CANDIDATES = PROJECT_ROOT / "results/tables/lock_v1/gdm_candidate_genes.csv"
GDM_PATHWAYS_LOCK = (
    PROJECT_ROOT / "results/tables/lock_v1/gdm_candidate_pathways.csv"
)
GDM_PATHWAYS = PROJECT_ROOT / "results/tables/gdm_pathways.csv"

TABLE_DIR = PROJECT_ROOT / "results/tables"
LOG_DIR = PROJECT_ROOT / "results/logs/week16"
FIGURE_DIR = PROJECT_ROOT / "figures"

EQTM_ALL = TABLE_DIR / "week16_eqtm_all_pairs.csv"
EQTM_NOMINAL = TABLE_DIR / "week16_eqtm_nominal_signals.csv"
EQTM_GENE_SUMMARY = TABLE_DIR / "week16_eqtm_gene_summary.csv"
EQTM_LODO = TABLE_DIR / "week16_eqtm_lodo_stability.csv"
EQTM_CANDIDATES = TABLE_DIR / "gdm_eqtm_candidates.csv"
EQTM_PROGRAM_OVERLAP = TABLE_DIR / "week16_eqtm_program_overlap.csv"
DMP_EQTM_OVERLAP = TABLE_DIR / "week16_gdm_dmp_eqtm_overlap.csv"
EQTM_SUMMARY = TABLE_DIR / "week16_eqtm_summary.csv"
EQTM_VALIDATION = TABLE_DIR / "week16_eqtm_validation.csv"
EQTM_RUN_MANIFEST = TABLE_DIR / "week16_eqtm_run_manifest.csv"
EQTM_SETTINGS = LOG_DIR / "week16_eqtm_settings.json"
EQTM_FIGURE = FIGURE_DIR / "week16_gdm_eqtm_coupling.png"

EQTM_FDR = 0.10
LODO_P_MAX = 0.05
PROMOTER_WINDOW = 2000
EXTENSION_WINDOW = 1000000
MAX_EXTENSION_CPGS = 10
EXPRESSION_MEAN_MIN = 0.5
EXPRESSION_SD_MIN = 0.05
EXPRESSION_DETECTED_MIN = 20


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


def residualizer(covariates: np.ndarray) -> np.ndarray:
    inverse = np.linalg.inv(covariates.T @ covariates)
    return np.eye(covariates.shape[0]) - covariates @ inverse @ covariates.T


def rank_residual(values: np.ndarray, residual_matrix: np.ndarray) -> np.ndarray:
    ranks = stats.rankdata(values, method="average")
    return residual_matrix @ ranks


def partial_spearman_from_ranks(
    expression_rank_residual: np.ndarray,
    methylation_rank_residual: np.ndarray,
    degrees_freedom: int,
) -> tuple[np.ndarray, np.ndarray]:
    numerator = methylation_rank_residual @ expression_rank_residual
    denominator = np.sqrt(
        np.sum(methylation_rank_residual**2, axis=1)
        * np.sum(expression_rank_residual**2)
    )
    with np.errstate(divide="ignore", invalid="ignore"):
        rho = numerator / denominator
    rho = np.clip(rho, -0.999999999, 0.999999999)
    with np.errstate(divide="ignore", invalid="ignore"):
        t_values = rho * np.sqrt(degrees_freedom / (1.0 - rho**2))
    pvalues = 2.0 * stats.t.sf(np.abs(t_values), degrees_freedom)
    pvalues[~np.isfinite(rho)] = 1.0
    rho[~np.isfinite(rho)] = 0.0
    return rho, pvalues


def partial_spearman_single(
    expression_values: np.ndarray,
    methylation_values: np.ndarray,
    covariates: np.ndarray,
    residual_matrix: np.ndarray | None = None,
) -> tuple[float, float]:
    if residual_matrix is None:
        residual_matrix = residualizer(covariates)
    expression_residual = rank_residual(expression_values, residual_matrix)
    methylation_residual = rank_residual(methylation_values, residual_matrix)
    rho, pvalue = partial_spearman_from_ranks(
        expression_residual,
        methylation_residual.reshape(1, -1),
        covariates.shape[0] - covariates.shape[1] - 1,
    )
    return float(rho[0]), float(pvalue[0])


def interval_indices(
    chromosome_positions: np.ndarray,
    chromosome_indices: np.ndarray,
    start: int,
    end: int,
) -> np.ndarray:
    left = np.searchsorted(chromosome_positions, start, side="left")
    right = np.searchsorted(chromosome_positions, end, side="right")
    return chromosome_indices[left:right]


def build_cis_pairs(
    annotation: pd.DataFrame,
    cpg_index: pd.DataFrame,
) -> pd.DataFrame:
    cpg_positions = cpg_index["pos"].to_numpy(dtype=np.int64)
    positions_by_chromosome: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    for chromosome, frame in cpg_index.groupby("chr", sort=False):
        order = np.argsort(frame["pos"].to_numpy(dtype=np.int64), kind="mergesort")
        positions = frame["pos"].to_numpy(dtype=np.int64)[order]
        indices = frame.index.to_numpy(dtype=np.int64)[order]
        positions_by_chromosome[str(chromosome)] = (positions, indices)

    gene_rows: list[str] = []
    cpg_rows: list[int] = []
    regions: list[str] = []
    distances: list[int] = []

    for gene in annotation.itertuples(index=False):
        interval_data = positions_by_chromosome.get(str(gene.chr))
        if interval_data is None:
            continue
        positions, indices = interval_data
        direct_start = min(int(gene.gene_start), int(gene.tss) - PROMOTER_WINDOW)
        direct_end = max(int(gene.gene_end), int(gene.tss) + PROMOTER_WINDOW)
        direct = interval_indices(
            positions,
            indices,
            direct_start,
            direct_end,
        )
        if direct.size > 0:
            gene_rows.extend([str(gene.gene_symbol)] * direct.size)
            cpg_rows.extend(direct.tolist())
            regions.extend(["direct_tss2kb_or_gene_body"] * direct.size)
            distances.extend(
                np.abs(cpg_positions[direct] - int(gene.tss)).tolist()
            )

        if direct.size < 2:
            extended = interval_indices(
                positions,
                indices,
                int(gene.tss) - EXTENSION_WINDOW,
                int(gene.tss) + EXTENSION_WINDOW,
            )
            direct_set = set(int(index) for index in direct)
            extended = np.array(
                [int(index) for index in extended if int(index) not in direct_set],
                dtype=np.int64,
            )
            if extended.size > 0:
                nearest_order = np.argsort(
                    np.abs(cpg_positions[extended] - int(gene.tss)),
                    kind="mergesort",
                )[:MAX_EXTENSION_CPGS]
                nearest = extended[nearest_order]
                gene_rows.extend([str(gene.gene_symbol)] * nearest.size)
                cpg_rows.extend(nearest.tolist())
                regions.extend(["extended_cis_1mb"] * nearest.size)
                distances.extend(
                    np.abs(cpg_positions[nearest] - int(gene.tss)).tolist()
                )

    return pd.DataFrame(
        {
            "gene_symbol": gene_rows,
            "cpg_row_index": cpg_rows,
            "cis_region": regions,
            "distance_to_tss": distances,
        }
    )


def load_expression(donor_ids: list[str]) -> pd.DataFrame:
    expression = pd.read_csv(EXPRESSION_MATRIX, sep="\t")
    expression.columns = [str(column) for column in expression.columns]
    expression = expression.set_index("gene_symbol")
    expression = expression[
        ~expression.index.duplicated(keep="first")
    ].copy()
    donor_columns = [f"GSE203346:{donor_id}" for donor_id in donor_ids]
    missing = [column for column in donor_columns if column not in expression.columns]
    if missing:
        raise ValueError(f"Expression matrix is missing donor columns: {missing}")
    expression = expression[donor_columns].apply(pd.to_numeric, errors="coerce")
    if expression.isna().any().any():
        raise ValueError("Expression matrix contains missing or non-numeric values.")
    detected = (expression > 0).sum(axis=1)
    eligible = (
        (expression.mean(axis=1) >= EXPRESSION_MEAN_MIN)
        & (expression.std(axis=1, ddof=1) >= EXPRESSION_SD_MIN)
        & (detected >= EXPRESSION_DETECTED_MIN)
    )
    return expression.loc[eligible].copy()


def add_manifest(
    rows: list[dict[str, object]],
    path: Path,
    role: str,
) -> None:
    rows.append(
        {
            "path": str(path.relative_to(PROJECT_ROOT)).replace("\\", "/"),
            "role": role,
            "bytes": path.stat().st_size if path.exists() else 0,
            "sha256": sha256_file(path) if path.exists() else "",
        }
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--smoke-test", action="store_true")
    args = parser.parse_args()

    required = [
        M_VALUE_MATRIX,
        COVERAGE_MATRIX,
        CPG_INDEX,
        EXPRESSION_MATRIX,
        ANNOTATION,
        DONOR_MAP,
        SAMPLE_MAP_AUDIT,
    ]
    for path in required:
        if not path.exists():
            raise FileNotFoundError(f"Required Week 16 input is missing: {path}")

    for directory in (TABLE_DIR, LOG_DIR, FIGURE_DIR):
        directory.mkdir(parents=True, exist_ok=True)

    donor_map = read_csv_utf8(DONOR_MAP).sort_values("donor_id")
    if len(donor_map) != 41:
        raise ValueError(f"Expected 41 donors, found {len(donor_map)}")
    donor_ids = donor_map["donor_id"].astype(str).tolist()
    groups = donor_map["group_expression"].astype(str).to_numpy()
    if np.count_nonzero(groups == "Control") != 20 or np.count_nonzero(groups == "GDM") != 21:
        raise ValueError("Week 16 donor map must contain 20 Control and 21 GDM donors.")
    external_flags = (
        donor_map["independent_external_validation"]
        .astype(str)
        .str.lower()
    )
    if (external_flags != "false").any():
        raise ValueError("GSE203169 must not be marked as independent external validation.")
    sample_map_audit = read_csv_utf8(SAMPLE_MAP_AUDIT)
    if any(sample_map_audit["status"] != "pass"):
        raise ValueError("The Week 16 sample-map audit contains failures.")

    covariates = np.column_stack(
        [
            np.ones(len(donor_map)),
            (donor_map["group_expression"].to_numpy() == "GDM").astype(float),
            donor_map["maternal_age"].to_numpy(dtype=float),
            donor_map["bmi"].to_numpy(dtype=float),
            donor_map["gestational_week"].to_numpy(dtype=float),
        ]
    )
    if not np.isfinite(covariates).all():
        raise ValueError("Age, BMI or gestational week is incomplete.")
    residual_matrix = residualizer(covariates)
    partial_df = len(donor_ids) - covariates.shape[1] - 1

    cpg_index = pd.read_csv(
        CPG_INDEX,
        compression="gzip",
        usecols=["cpg_id", "chr", "pos"],
    ).reset_index(drop=True)
    mvalue_frame = pd.read_csv(
        M_VALUE_MATRIX,
        compression="gzip",
        usecols=[f"GSE203346:{donor_id}" for donor_id in donor_ids],
    )
    if len(mvalue_frame) != len(cpg_index):
        raise ValueError("CpG index and M-value matrix row counts differ.")
    mvalues = mvalue_frame.to_numpy(dtype=np.float32)
    cpg_index["matrix_row_index"] = np.arange(len(cpg_index), dtype=np.int64)
    if not np.isfinite(mvalues).all():
        raise ValueError("M-value matrix contains non-finite values.")

    coverage_frame = pd.read_csv(
        COVERAGE_MATRIX,
        compression="gzip",
        usecols=[f"GSE203346:{donor_id}" for donor_id in donor_ids],
    )
    coverage = coverage_frame.to_numpy(dtype=np.int32)
    if coverage.shape != mvalues.shape or np.min(coverage) < 10:
        raise ValueError("Coverage matrix is inconsistent with the M-value matrix.")

    expression = load_expression(donor_ids)
    annotation = pd.read_csv(ANNOTATION, sep="\t")
    annotation = annotation[
        annotation["gene_symbol"].isin(expression.index)
    ].copy()
    annotation = annotation[
        annotation["chr"].isin([f"chr{index}" for index in range(1, 23)])
    ].copy()
    if args.smoke_test:
        print(
            f"Smoke test passed: {len(donor_ids)} donors, "
            f"{len(cpg_index)} CpGs, {len(expression)} expressed genes."
        )
        return

    print(
        f"Building cis pairs for {len(annotation)} expressed, annotated genes "
        f"and {len(cpg_index)} CpGs...",
        flush=True,
    )
    pairs = build_cis_pairs(annotation, cpg_index)
    if pairs.empty:
        raise ValueError("No cis gene-CpG pairs were constructed.")
    pairs = pairs.merge(
        annotation[
            ["gene_symbol", "gene_name", "chr", "tss", "strand"]
        ],
        on="gene_symbol",
        how="left",
        validate="many_to_one",
    )
    pairs["cpg_id"] = cpg_index["cpg_id"].to_numpy()[pairs["cpg_row_index"]]
    print(f"Constructed {len(pairs)} direct/extended cis pairs.", flush=True)

    expression_rank_residual: dict[str, np.ndarray] = {}
    for gene_symbol, row in expression.iterrows():
        expression_rank_residual[str(gene_symbol)] = rank_residual(
            row.to_numpy(dtype=float),
            residual_matrix,
        )

    rho_values = np.empty(len(pairs), dtype=float)
    pvalues = np.empty(len(pairs), dtype=float)
    pair_groups = pairs.groupby("gene_symbol", sort=False).groups
    for gene_number, (gene_symbol, positions) in enumerate(
        pair_groups.items(),
        start=1,
    ):
        row_indices = positions.to_numpy(dtype=np.int64)
        cpg_rows = pairs.loc[positions, "cpg_row_index"].to_numpy(dtype=np.int64)
        methylation = mvalues[cpg_rows, :].astype(float)
        methylation_ranks = stats.rankdata(methylation, axis=1, method="average")
        methylation_rank_residual = methylation_ranks @ residual_matrix
        rho, pvalue = partial_spearman_from_ranks(
            expression_rank_residual[str(gene_symbol)],
            methylation_rank_residual,
            partial_df,
        )
        rho_values[row_indices] = rho
        pvalues[row_indices] = pvalue
        if gene_number % 1000 == 0:
            print(
                f"eQTM direct-cis scan {gene_number}/{len(pair_groups)} genes",
                flush=True,
            )
    pairs["partial_spearman_rho"] = rho_values
    pairs["p_value"] = pvalues
    pairs["FDR"] = np.nan
    pairs["FDR_scope"] = ""

    direct = pairs["cis_region"] == "direct_tss2kb_or_gene_body"
    extended = ~direct
    pairs.loc[direct, "FDR"] = bh_adjust(pairs.loc[direct, "p_value"].to_numpy())
    pairs.loc[direct, "FDR_scope"] = "BH_over_direct_cis_pairs"
    extension_fdr = bh_adjust(pairs.loc[extended, "p_value"].to_numpy())
    pairs.loc[extended, "FDR"] = extension_fdr
    pairs.loc[extended, "FDR_scope"] = "BH_over_extended_cis_pairs"

    pairs = pairs.sort_values(
        ["cis_region", "FDR", "p_value", "gene_symbol", "cpg_id"],
        kind="mergesort",
    )
    direct = pairs["cis_region"] == "direct_tss2kb_or_gene_body"
    extended = ~direct
    pairs.to_csv(EQTM_ALL, index=False, encoding="utf-8-sig", lineterminator="\n")

    nominal = pairs[direct].sort_values(
        ["p_value", "FDR", "gene_symbol", "cpg_id"],
        kind="mergesort",
    ).head(5000)
    write_csv_utf8(nominal, EQTM_NOMINAL)

    direct_pairs = pairs[direct].copy()
    direct_pairs["negative_fdr"] = (
        (direct_pairs["FDR"] < EQTM_FDR)
        & (direct_pairs["partial_spearman_rho"] < 0)
    )
    direct_pairs["positive_fdr"] = (
        (direct_pairs["FDR"] < EQTM_FDR)
        & (direct_pairs["partial_spearman_rho"] > 0)
    )

    gene_summary_rows: list[dict[str, object]] = []
    candidate_pair_indices: list[int] = []
    for gene_symbol, frame in direct_pairs.groupby("gene_symbol", sort=False):
        negative_count = int(frame["negative_fdr"].sum())
        positive_count = int(frame["positive_fdr"].sum())
        dominant_direction = ""
        dominant_count = 0
        if negative_count >= 2 and negative_count >= positive_count:
            dominant_direction = "negative"
            dominant_count = negative_count
            candidate_pair_indices.extend(
                frame.index[frame["negative_fdr"]].tolist()
            )
        if positive_count >= 2 and positive_count > negative_count:
            dominant_direction = "positive"
            dominant_count = positive_count
            candidate_pair_indices.extend(
                frame.index[frame["positive_fdr"]].tolist()
            )
        best = frame.loc[frame["p_value"].idxmin()]
        gene_summary_rows.append(
            {
                "gene_symbol": gene_symbol,
                "gene_name": frame.iloc[0]["gene_name"],
                "chr": frame.iloc[0]["chr"],
                "tss": int(frame.iloc[0]["tss"]),
                "strand": frame.iloc[0]["strand"],
                "direct_cpg_pairs": int(len(frame)),
                "fdr_0_1_cpgs": int(
                    np.count_nonzero(frame["FDR"] < EQTM_FDR)
                ),
                "negative_fdr_cpgs": negative_count,
                "positive_fdr_cpgs": positive_count,
                "dominant_significant_direction": dominant_direction,
                "two_cpg_same_direction_candidate": dominant_count >= 2,
                "best_partial_spearman_rho": float(best["partial_spearman_rho"]),
                "best_p_value": float(best["p_value"]),
                "best_FDR": float(best["FDR"]),
            }
        )
    gene_summary = pd.DataFrame(gene_summary_rows)

    candidate_pair_indices = sorted(set(candidate_pair_indices))
    print(
        f"Candidate CpG-expression pairs entering 41-fold LODO: "
        f"{len(candidate_pair_indices)}",
        flush=True,
    )
    lodo_residual_matrices: list[np.ndarray] = []
    for excluded_donor in range(len(donor_ids)):
        keep = np.ones(len(donor_ids), dtype=bool)
        keep[excluded_donor] = False
        lodo_residual_matrices.append(residualizer(covariates[keep]))

    lodo_rows: list[dict[str, object]] = []
    for lodo_number, pair_index in enumerate(candidate_pair_indices, start=1):
        pair = pairs.loc[pair_index]
        gene_symbol = str(pair["gene_symbol"])
        cpg_row = int(pair["cpg_row_index"])
        expression_values = expression.loc[gene_symbol].to_numpy(dtype=float)
        methylation_values = mvalues[cpg_row, :].astype(float)
        fold_rhos: list[float] = []
        fold_pvalues: list[float] = []
        for excluded_donor in range(len(donor_ids)):
            keep = np.ones(len(donor_ids), dtype=bool)
            keep[excluded_donor] = False
            fold_rho, fold_p = partial_spearman_single(
                expression_values[keep],
                methylation_values[keep],
                covariates[keep],
                lodo_residual_matrices[excluded_donor],
            )
            fold_rhos.append(fold_rho)
            fold_pvalues.append(fold_p)
        fold_rhos_array = np.asarray(fold_rhos)
        fold_pvalues_array = np.asarray(fold_pvalues)
        expected_sign = np.sign(float(pair["partial_spearman_rho"]))
        sign_consistent = bool(
            np.all(np.sign(fold_rhos_array) == expected_sign)
        )
        lodo_stable = bool(
            sign_consistent and np.all(fold_pvalues_array < LODO_P_MAX)
        )
        lodo_rows.append(
            {
                "gene_symbol": gene_symbol,
                "gene_name": pair["gene_name"],
                "chr": pair["chr"],
                "tss": int(pair["tss"]),
                "cpg_id": pair["cpg_id"],
                "cis_region": pair["cis_region"],
                "distance_to_tss": int(pair["distance_to_tss"]),
                "partial_spearman_rho": float(
                    pair["partial_spearman_rho"]
                ),
                "p_value": float(pair["p_value"]),
                "FDR": float(pair["FDR"]),
                "lodo_folds": len(fold_rhos),
                "lodo_rho_min": float(fold_rhos_array.min()),
                "lodo_rho_max": float(fold_rhos_array.max()),
                "lodo_p_max": float(fold_pvalues_array.max()),
                "lodo_sign_consistent": sign_consistent,
                "lodo_stable": lodo_stable,
            }
        )
        if lodo_number % 100 == 0:
            print(
                f"LODO stability {lodo_number}/{len(candidate_pair_indices)} pairs",
                flush=True,
            )
    lodo = pd.DataFrame(lodo_rows)
    write_csv_utf8(lodo, EQTM_LODO)

    stable_pairs = pd.DataFrame()
    if not lodo.empty:
        stable_pairs = lodo[lodo["lodo_stable"]].copy()
        stable_pairs["direction"] = np.where(
            stable_pairs["partial_spearman_rho"] < 0,
            "negative",
            "positive",
        )
        stable_counts = stable_pairs.groupby(
            ["gene_symbol", "direction"],
            as_index=False,
        ).size().rename(columns={"size": "stable_lodo_pairs"})
        qualified = stable_counts[stable_counts["stable_lodo_pairs"] >= 2].copy()
    else:
        stable_counts = pd.DataFrame(
            columns=["gene_symbol", "direction", "stable_lodo_pairs"]
        )
        qualified = stable_counts.copy()

    if not qualified.empty:
        candidate_rows: list[dict[str, object]] = []
        for row in qualified.itertuples(index=False):
            summary_row = gene_summary[
                gene_summary["gene_symbol"] == row.gene_symbol
            ].iloc[0]
            direction_pairs = stable_pairs[
                (stable_pairs["gene_symbol"] == row.gene_symbol)
                & (stable_pairs["direction"] == row.direction)
            ]
            candidate_rows.append(
                {
                    "gene_symbol": row.gene_symbol,
                    "gene_name": summary_row["gene_name"],
                    "chr": summary_row["chr"],
                    "tss": summary_row["tss"],
                    "strand": summary_row["strand"],
                    "direction": row.direction,
                    "exploratory_lodo_stable_cpg_count": int(
                        row.stable_lodo_pairs
                    ),
                    "direct_cpg_pairs": int(summary_row["direct_cpg_pairs"]),
                    "min_FDR": float(direction_pairs["FDR"].min()),
                    "cell_composition_adjustment": "unavailable_not_imputed",
                    "external_independent_support": "not_available",
                    "formal_stable_coupling": "false",
                    "evidence_label": (
                        "exploratory_lodo_stable_same_donor_signal_not_formal_coupling"
                    ),
                }
            )
        candidates = pd.DataFrame(candidate_rows)
    else:
        candidates = pd.DataFrame(
            columns=[
                "gene_symbol",
                "gene_name",
                "chr",
                "tss",
                "strand",
                "direction",
                "exploratory_lodo_stable_cpg_count",
                "direct_cpg_pairs",
                "min_FDR",
                "cell_composition_adjustment",
                "external_independent_support",
                "formal_stable_coupling",
                "evidence_label",
            ]
        )
    write_csv_utf8(candidates, EQTM_CANDIDATES)

    gene_summary["exploratory_lodo_stable_cpgs"] = 0
    gene_summary["exploratory_lodo_stable_gene"] = False
    if not stable_counts.empty:
        total_stable_counts = stable_counts.groupby(
            "gene_symbol",
            as_index=False,
        )["stable_lodo_pairs"].sum()
        for row in total_stable_counts.itertuples(index=False):
            mask = gene_summary["gene_symbol"] == row.gene_symbol
            gene_summary.loc[mask, "exploratory_lodo_stable_cpgs"] = int(
                row.stable_lodo_pairs
            )
            gene_summary.loc[mask, "exploratory_lodo_stable_gene"] = (
                int(row.stable_lodo_pairs) >= 2
            )
    write_csv_utf8(gene_summary, EQTM_GENE_SUMMARY)

    pathways_lock = read_csv_utf8(GDM_PATHWAYS_LOCK)
    pathways = read_csv_utf8(GDM_PATHWAYS)
    pathways = pathways_lock.merge(
        pathways[["pathway", "leading_edge_genes", "direction"]],
        on="pathway",
        how="left",
        validate="one_to_one",
        suffixes=("_frozen", "_result"),
    )
    program_rows: list[dict[str, object]] = []
    for row in pathways.itertuples(index=False):
        genes = set(
            str(getattr(row, "leading_edge_genes", "")).split(";")
        )
        genes.discard("")
        program_gene_summary = gene_summary[
            gene_summary["gene_symbol"].isin(genes)
        ]
        program_rows.append(
            {
                "pathway": row.pathway,
                "collection": row.collection,
                "frozen_direction": row.direction_frozen,
                "leading_edge_genes": len(genes),
                "genes_with_direct_cpg_pairs": int(
                    len(program_gene_summary)
                ),
                "two_cpg_same_direction_genes": int(
                    program_gene_summary[
                        "two_cpg_same_direction_candidate"
                    ].sum()
                ),
                "exploratory_lodo_stable_genes": int(
                    program_gene_summary[
                        "exploratory_lodo_stable_gene"
                    ].sum()
                ),
                "exploratory_lodo_stable_gene_symbols": ";".join(
                    sorted(
                        program_gene_summary.loc[
                            program_gene_summary[
                                "exploratory_lodo_stable_gene"
                            ],
                            "gene_symbol",
                        ]
                    )
                ),
            }
        )
    program_overlap = pd.DataFrame(program_rows)
    write_csv_utf8(program_overlap, EQTM_PROGRAM_OVERLAP)

    if DMP_SIGNIFICANT.exists() and DMP_SIGNIFICANT.stat().st_size > 0:
        dmp = read_csv_utf8(DMP_SIGNIFICANT)
    else:
        dmp = pd.DataFrame()
    if dmp.empty:
        dmp_overlap = pd.DataFrame(
            columns=[
                "gene_symbol",
                "significant_dmp_cpgs_in_direct_cis",
                "eqtm_fdr_0_1_cpgs",
                "exploratory_lodo_stable_cpgs",
                "exploratory_lodo_stable_gene",
            ]
        )
    else:
        dmp_gene = direct_pairs[
            direct_pairs["cpg_id"].isin(set(dmp["cpg_id"]))
        ].groupby("gene_symbol").size().rename("significant_dmp_cpgs_in_direct_cis")
        dmp_overlap = gene_summary.join(dmp_gene, on="gene_symbol")
        dmp_overlap = dmp_overlap[
            dmp_overlap["significant_dmp_cpgs_in_direct_cis"].fillna(0) > 0
        ][
            [
                "gene_symbol",
                "significant_dmp_cpgs_in_direct_cis",
                "fdr_0_1_cpgs",
                "exploratory_lodo_stable_cpgs",
                "exploratory_lodo_stable_gene",
            ]
        ].copy()
        dmp_overlap = dmp_overlap.rename(
            columns={"fdr_0_1_cpgs": "eqtm_fdr_0_1_cpgs"}
        )
    write_csv_utf8(dmp_overlap, DMP_EQTM_OVERLAP)

    summary = pd.DataFrame(
        [
            {"metric": "eligible_expressed_genes", "value": len(expression)},
            {"metric": "annotated_eligible_genes", "value": len(annotation)},
            {"metric": "direct_cis_pairs", "value": int(direct.sum())},
            {"metric": "extended_cis_pairs", "value": int(extended.sum())},
            {
                "metric": "direct_pairs_fdr_0_1",
                "value": int(np.count_nonzero(direct_pairs["FDR"] < EQTM_FDR)),
            },
            {
                "metric": "two_cpg_same_direction_genes",
                "value": int(
                    gene_summary["two_cpg_same_direction_candidate"].sum()
                ),
            },
            {
                "metric": "exploratory_lodo_stable_pairs",
                "value": int(len(stable_pairs)),
            },
            {
                "metric": "exploratory_lodo_stable_genes",
                "value": int(len(candidates)),
            },
            {
                "metric": "formal_stable_coupling_genes",
                "value": 0,
            },
            {"metric": "frozen_gdm_candidate_genes", "value": len(read_csv_utf8(GDM_CANDIDATES))},
            {"metric": "independent_external_validation", "value": 0},
            {"metric": "cell_composition_adjustment", "value": "unavailable"},
            {
                "metric": "formal_stability_blocker",
                "value": (
                    "cell_composition_unavailable;external_support_unavailable"
                ),
            },
        ]
    )
    write_csv_utf8(summary, EQTM_SUMMARY)

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    figure, axes = plt.subplots(1, 2, figsize=(10, 4))
    axes[0].hist(
        direct_pairs["partial_spearman_rho"],
        bins=80,
        color="#4C78A8",
        alpha=0.9,
    )
    axes[0].axvline(0, color="#555555", linewidth=1)
    axes[0].set_xlabel("Partial Spearman rho")
    axes[0].set_ylabel("Direct cis gene-CpG pairs")
    axes[0].set_title("Methylation-expression association")

    max_scatter_rows = 200000
    if len(direct_pairs) > max_scatter_rows:
        top_rows = min(20000, max_scatter_rows)
        remaining_rows = max_scatter_rows - top_rows
        remaining_indices = np.linspace(
            top_rows,
            len(direct_pairs) - 1,
            remaining_rows,
        ).astype(np.int64)
        scatter_indices = np.unique(
            np.concatenate(
                [np.arange(top_rows, dtype=np.int64), remaining_indices]
            )
        )
        scatter_pairs = direct_pairs.iloc[scatter_indices].copy()
    else:
        scatter_pairs = direct_pairs

    y_values = -np.log10(
        np.clip(scatter_pairs["FDR"].to_numpy(dtype=float), 1e-300, 1.0)
    )
    colors = np.where(
        scatter_pairs["FDR"].to_numpy(dtype=float) < EQTM_FDR,
        "#E45756",
        "#9AA4B2",
    )
    axes[1].scatter(
        scatter_pairs["partial_spearman_rho"],
        y_values,
        c=colors,
        s=5,
        alpha=0.45,
        linewidths=0,
    )
    axes[1].axvline(0, color="#555555", linewidth=1)
    axes[1].set_xlabel("Partial Spearman rho")
    axes[1].set_ylabel("-log10(FDR)")
    axes[1].set_title("Direct cis eQTM screen")
    figure.tight_layout()
    figure.savefig(EQTM_FIGURE, dpi=220)
    plt.close(figure)

    validation_rows = [
        {
            "check": "donors",
            "value": len(donor_ids),
            "expected": 41,
            "status": "pass" if len(donor_ids) == 41 else "fail",
        },
        {
            "check": "control_donors",
            "value": int(np.count_nonzero(groups == "Control")),
            "expected": 20,
            "status": (
                "pass" if np.count_nonzero(groups == "Control") == 20 else "fail"
            ),
        },
        {
            "check": "gdm_donors",
            "value": int(np.count_nonzero(groups == "GDM")),
            "expected": 21,
            "status": "pass" if np.count_nonzero(groups == "GDM") == 21 else "fail",
        },
        {
            "check": "expression_donor_match",
            "value": sum(
                column in expression.columns
                for column in [f"GSE203346:{donor_id}" for donor_id in donor_ids]
            ),
            "expected": 41,
            "status": "pass" if len(expression.columns) == 41 else "fail",
        },
        {
            "check": "direct_cis_pairs",
            "value": int(direct.sum()),
            "expected": ">0",
            "status": "pass" if direct.sum() > 0 else "fail",
        },
        {
            "check": "partial_correlation_df",
            "value": partial_df,
            "expected": 35,
            "status": "pass" if partial_df == 35 else "fail",
        },
        {
            "check": "lodo_candidate_pairs",
            "value": len(candidate_pair_indices),
            "expected": "0_or_more",
            "status": "pass",
        },
        {
            "check": "lodo_fold_count_when_candidates_exist",
            "value": 0 if lodo.empty else int(lodo["lodo_folds"].min()),
            "expected": "0_if_no_candidates_else_41",
            "status": (
                "pass"
                if lodo.empty or int(lodo["lodo_folds"].min()) == 41
                else "fail"
            ),
        },
        {
            "check": "cell_composition_adjustment",
            "value": "unavailable",
            "expected": "unavailable",
            "status": "pass",
        },
        {
            "check": "independent_external_validation",
            "value": 0,
            "expected": 0,
            "status": "pass",
        },
        {
            "check": "cord_blood_used",
            "value": "False",
            "expected": "False",
            "status": "pass",
        },
        {
            "check": "frozen_gdm_candidate_genes",
            "value": len(read_csv_utf8(GDM_CANDIDATES)),
            "expected": 0,
            "status": (
                "pass"
                if len(read_csv_utf8(GDM_CANDIDATES)) == 0
                else "fail"
            ),
        },
        {
            "check": "mediation_or_causal_claim",
            "value": "False",
            "expected": "False",
            "status": "pass",
        },
        {
            "check": "M4_status",
            "value": "not_met",
            "expected": "not_met",
            "status": "pass",
        },
        {
            "check": "sample_map_audit_failures",
            "value": int(np.count_nonzero(sample_map_audit["status"] != "pass")),
            "expected": 0,
            "status": "pass",
        },
    ]
    validation = pd.DataFrame(validation_rows)
    write_csv_utf8(validation, EQTM_VALIDATION)
    if any(validation["status"] != "pass"):
        raise ValueError("Week 16 eQTM validation failed.")

    settings = {
        "expression_filter": {
            "mean_log2_tpm_min": EXPRESSION_MEAN_MIN,
            "sd_min": EXPRESSION_SD_MIN,
            "detected_donors_min": EXPRESSION_DETECTED_MIN,
        },
        "promoter_window_bp": PROMOTER_WINDOW,
        "extension_window_bp": EXTENSION_WINDOW,
        "max_extension_cpgs": MAX_EXTENSION_CPGS,
        "partial_spearman_covariates": [
            "GDM_vs_Control",
            "age",
            "BMI",
            "gestational_week",
        ],
        "eqtm_fdr": EQTM_FDR,
        "lodo_p_max": LODO_P_MAX,
        "same_direction_cpg_min": 2,
        "cell_composition": "unavailable_not_imputed",
        "formal_stable_coupling_defined": False,
        "formal_stability_blockers": [
            "cell_composition_unavailable",
            "external_expression_or_methylation_support_unavailable",
        ],
        "independent_external_validation": False,
        "clinical_group_used_in_eqtm_model": True,
        "mediation_analysis": False,
    }
    EQTM_SETTINGS.write_text(
        json.dumps(settings, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )

    manifest_rows: list[dict[str, object]] = []
    for path, role in (
        (M_VALUE_MATRIX, "processed_mvalue_matrix"),
        (COVERAGE_MATRIX, "processed_coverage_matrix"),
        (CPG_INDEX, "processed_cpg_index"),
        (EXPRESSION_MATRIX, "input_expression_matrix"),
        (ANNOTATION, "input_hg19_annotation"),
        (ANNOTATION_AUDIT, "input_hg19_annotation_audit"),
        (DONOR_MAP, "input_donor_map"),
        (SAMPLE_MAP, "input_sample_map"),
        (SAMPLE_MAP_AUDIT, "input_sample_map_audit"),
        (SAMPLE_MAP_BUILDER, "sample_map_builder_script"),
        (ANNOTATION_BUILDER, "annotation_builder_script"),
        (Path(__file__).resolve(), "builder_script"),
        (DMP_SIGNIFICANT, "input_primary_dmp"),
        (GDM_CANDIDATES, "frozen_gdm_candidates"),
        (GDM_PATHWAYS_LOCK, "frozen_gdm_programs"),
        (GDM_PATHWAYS, "gdm_pathway_results"),
        (EQTM_ALL, "all_eqtm_pairs"),
        (EQTM_NOMINAL, "nominal_eqtm_signals"),
        (EQTM_GENE_SUMMARY, "eqtm_gene_summary"),
        (EQTM_LODO, "lodo_stability"),
        (EQTM_CANDIDATES, "exploratory_eqtm_candidates"),
        (EQTM_PROGRAM_OVERLAP, "program_overlap"),
        (DMP_EQTM_OVERLAP, "dmp_eqtm_overlap"),
        (EQTM_SUMMARY, "eqtm_summary"),
        (EQTM_VALIDATION, "validation"),
        (EQTM_FIGURE, "figure"),
        (EQTM_SETTINGS, "settings"),
    ):
        add_manifest(manifest_rows, path, role)
    manifest = pd.DataFrame(manifest_rows)
    manifest["software_version"] = (
        f"Python {platform.python_version()}; pandas {pd.__version__}; "
        f"numpy {np.__version__}; scipy {scipy.__version__}"
    )
    write_csv_utf8(manifest, EQTM_RUN_MANIFEST)

    print(f"Eligible expressed genes: {len(expression)}")
    print(f"Direct cis pairs: {int(direct.sum())}")
    print(f"Two-CpG same-direction genes: {len(qualified)}")
    print(f"Exploratory LODO-stable candidate genes: {len(candidates)}")
    print("Formal stable coupling genes: 0")


if __name__ == "__main__":
    main()
