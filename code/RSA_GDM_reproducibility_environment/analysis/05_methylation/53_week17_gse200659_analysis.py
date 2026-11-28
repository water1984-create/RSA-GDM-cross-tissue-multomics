#!/usr/bin/env python
"""Analyze independent GSE200659 placental methylation support for GDM."""

from __future__ import annotations

import gzip
import hashlib
import json
import platform
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy
from scipy import stats


PROJECT_ROOT = Path(__file__).resolve().parents[2]
BETA_MATRIX = (
    PROJECT_ROOT / "data/raw/GSE200659/GSE200659_avg_beta.txt.gz"
)
ANNOTATION = (
    PROJECT_ROOT
    / "data/processed/week17/annotation/gse200659_epic_hg19_annotation.tsv.gz"
)
SAMPLE_MAP = PROJECT_ROOT / "data/metadata/gse200659_sample_map.csv"
SAMPLE_MAP_AUDIT = (
    PROJECT_ROOT / "results/tables/week17_gse200659_sample_map_audit.csv"
)
ANNOTATION_AUDIT = (
    PROJECT_ROOT / "results/tables/week17_gse200659_probe_annotation_audit.csv"
)
DOWNLOAD_AUDIT = (
    PROJECT_ROOT / "results/tables/week17_gse200659_download_audit.csv"
)
DOWNLOAD_MANIFEST = (
    PROJECT_ROOT / "results/tables/week17_gse200659_download_manifest.csv"
)

WEEK16_DMP_PRIMARY_ALL = (
    PROJECT_ROOT
    / "data/processed/week16/methylation/week16_gdm_dmp_all.tsv.gz"
)
WEEK16_DMP_COVERAGE5_ALL = (
    PROJECT_ROOT
    / "data/processed/week16/methylation/week16_gdm_dmp_coverage5_all.tsv.gz"
)
WEEK16_DMP_SIGNIFICANT = (
    PROJECT_ROOT / "results/tables/week16_gdm_dmp_significant.csv"
)
WEEK16_EQTM_ALL = PROJECT_ROOT / "results/tables/week16_eqtm_all_pairs.csv"
WEEK16_PROGRAM = (
    PROJECT_ROOT / "results/tables/week16_eqtm_program_overlap.csv"
)
LOCK_GDM_PROGRAMS = (
    PROJECT_ROOT / "results/tables/lock_v1/gdm_candidate_pathways.csv"
)
GDM_PATHWAYS = PROJECT_ROOT / "results/tables/gdm_pathways.csv"

TABLE_DIR = PROJECT_ROOT / "results/tables"
LOG_DIR = PROJECT_ROOT / "results/logs/week17"
FIGURE_DIR = PROJECT_ROOT / "figures"
PROCESSED_DIR = PROJECT_ROOT / "data/processed/week17"

MAIN_FDR = 0.05
MAIN_DELTA_BETA = 0.05
ANALYSIS_BETA_MIN = 0.05
ANALYSIS_BETA_MAX = 0.95
PCA_FEATURE_COUNT = 20_000
PCA_COMPONENTS = 4
DIRECTION_MIN_CPGS = 100


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def read_csv_utf8(path: Path, **kwargs: object) -> pd.DataFrame:
    return pd.read_csv(path, encoding="utf-8-sig", **kwargs)


def write_csv_utf8(frame: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, index=False, encoding="utf-8-sig", lineterminator="\n")


def bh_adjust(pvalues: np.ndarray) -> np.ndarray:
    values = np.asarray(pvalues, dtype=float)
    adjusted = np.ones_like(values, dtype=float)
    finite = np.isfinite(values)
    if not finite.any():
        return adjusted
    finite_values = values[finite]
    order = np.argsort(finite_values, kind="mergesort")
    ranked = finite_values[order]
    count = ranked.size
    ranked_adjusted = ranked * count / np.arange(1, count + 1)
    ranked_adjusted = np.minimum.accumulate(ranked_adjusted[::-1])[::-1]
    ranked_adjusted = np.clip(ranked_adjusted, 0.0, 1.0)
    finite_adjusted = np.empty(count, dtype=float)
    finite_adjusted[order] = ranked_adjusted
    adjusted[finite] = finite_adjusted
    return adjusted


def beta_columns_and_matrix_header(
    matrix_path: Path,
) -> tuple[list[str], list[str]]:
    with gzip.open(matrix_path, "rt", encoding="utf-8") as handle:
        columns = handle.readline().rstrip("\n").split("\t")
    if columns[0] != "ID_REF":
        raise ValueError("GSE200659 beta matrix does not start with ID_REF.")
    detection_columns = [
        column for column in columns if column.endswith("_Detection_Pval")
    ]
    beta_columns = [
        column
        for column in columns
        if column != "ID_REF" and not column.endswith("_Detection_Pval")
    ]
    if len(beta_columns) != 60 or len(detection_columns) != 60:
        raise ValueError(
            "Expected 60 beta and 60 detection columns, found "
            f"{len(beta_columns)} and {len(detection_columns)}."
        )
    return beta_columns, detection_columns


def build_covariates(
    sample_map: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    continuous = sample_map[
        [
            "maternal_age",
            "bmi",
            "gestational_age",
            "group_code",
            "primiparity_code",
            "delivery_code",
            "sex_code",
        ]
    ].copy()
    slide_dummies = pd.get_dummies(
        sample_map["slide"].astype(str),
        prefix="slide",
        drop_first=True,
        dtype=float,
    )
    base_covariates = pd.concat(
        [
            continuous[
                [
                    "maternal_age",
                    "bmi",
                    "gestational_age",
                    "primiparity_code",
                    "delivery_code",
                    "sex_code",
                ]
            ],
            slide_dummies,
        ],
        axis=1,
    )
    return continuous, base_covariates


def pca_latent_components(
    mvalues: np.ndarray,
    base_covariates: np.ndarray,
    sample_ids: list[str],
    groups: list[str],
) -> tuple[np.ndarray, pd.DataFrame, pd.DataFrame, int]:
    feature_variance = np.var(mvalues, axis=1, ddof=1)
    top = np.argsort(-feature_variance, kind="mergesort")[:PCA_FEATURE_COUNT]
    design = np.column_stack(
        [np.ones(base_covariates.shape[0], dtype=float), base_covariates]
    )
    rank = int(np.linalg.matrix_rank(design))
    if rank != design.shape[1]:
        raise ValueError("PCA residualization covariate design is rank deficient.")
    inverse = np.linalg.pinv(design.T @ design)
    residualizer = np.eye(design.shape[0]) - design @ inverse @ design.T
    residual_samples_by_features = (mvalues[top] @ residualizer).T
    u_matrix, singular_values, vt_matrix = np.linalg.svd(
        residual_samples_by_features, full_matrices=False
    )
    scores = u_matrix[:, :PCA_COMPONENTS] * singular_values[:PCA_COMPONENTS]
    for component in range(PCA_COMPONENTS):
        loading = vt_matrix[component]
        anchor = int(np.argmax(np.abs(loading)))
        sign = 1.0 if loading[anchor] >= 0 else -1.0
        scores[:, component] *= sign
    explained = singular_values**2 / np.sum(singular_values**2)
    score_frame = pd.DataFrame(scores, columns=[f"PC{i + 1}" for i in range(4)])
    score_frame.insert(0, "group", groups)
    score_frame.insert(0, "sample_id", sample_ids)
    variance_frame = pd.DataFrame(
        {
            "component": [f"PC{i + 1}" for i in range(PCA_COMPONENTS)],
            "explained_variance_fraction": explained[:PCA_COMPONENTS],
            "latent_component_definition": (
                "latent_components_not_measured_cell_fractions"
            ),
        }
    )
    return scores, score_frame, variance_frame, rank


def fit_ols_group_effect(
    mvalues: np.ndarray,
    group_code: np.ndarray,
    covariates: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, int, int]:
    design = np.column_stack(
        [
            np.ones(group_code.size, dtype=float),
            group_code.astype(float),
            covariates,
        ]
    )
    rank = int(np.linalg.matrix_rank(design))
    if rank != design.shape[1]:
        raise ValueError(
            "Primary model design matrix is rank deficient: "
            f"rank {rank}, columns {design.shape[1]}."
        )
    xtx_inverse = np.linalg.pinv(design.T @ design)
    degrees_freedom = design.shape[0] - rank
    coefficients = np.empty(mvalues.shape[0], dtype=float)
    standard_errors = np.empty(mvalues.shape[0], dtype=float)
    t_values = np.empty(mvalues.shape[0], dtype=float)
    p_values = np.empty(mvalues.shape[0], dtype=float)
    chunk_size = 20_000
    group_variance_scale = float(xtx_inverse[1, 1])
    for start in range(0, mvalues.shape[0], chunk_size):
        end = min(start + chunk_size, mvalues.shape[0])
        chunk = mvalues[start:end]
        chunk_coefficients = chunk @ design @ xtx_inverse.T
        residuals = chunk - chunk_coefficients @ design.T
        residual_sums = np.sum(residuals**2, axis=1)
        sigma_squared = residual_sums / degrees_freedom
        chunk_group = chunk_coefficients[:, 1]
        chunk_se = np.sqrt(sigma_squared * group_variance_scale)
        chunk_t = chunk_group / chunk_se
        coefficients[start:end] = chunk_group
        standard_errors[start:end] = chunk_se
        t_values[start:end] = chunk_t
        p_values[start:end] = 2.0 * stats.t.sf(
            np.abs(chunk_t), degrees_freedom
        )
    return (
        coefficients,
        standard_errors,
        t_values,
        p_values,
        rank,
        degrees_freedom,
    )


def add_model_columns(
    frame: pd.DataFrame,
    prefix: str,
    coefficients: np.ndarray,
    standard_errors: np.ndarray,
    t_values: np.ndarray,
    p_values: np.ndarray,
) -> pd.DataFrame:
    frame[f"{prefix}_group_mvalue"] = coefficients
    frame[f"{prefix}_se"] = standard_errors
    frame[f"{prefix}_t"] = t_values
    frame[f"{prefix}_p"] = p_values
    frame[f"{prefix}_fdr"] = bh_adjust(p_values)
    return frame


def correlation_values(x: np.ndarray, y: np.ndarray) -> dict[str, float]:
    if x.size < 3 or np.unique(x).size < 2 or np.unique(y).size < 2:
        return {
            "spearman_rho": np.nan,
            "spearman_p": np.nan,
            "pearson_r": np.nan,
            "pearson_p": np.nan,
        }
    spearman = stats.spearmanr(x, y)
    pearson = stats.pearsonr(x, y)
    return {
        "spearman_rho": float(spearman.statistic),
        "spearman_p": float(spearman.pvalue),
        "pearson_r": float(pearson.statistic),
        "pearson_p": float(pearson.pvalue),
    }


def direction_summary_for_set(
    set_name: str,
    week16_frame: pd.DataFrame,
    external_frame: pd.DataFrame,
    week16_dmp_count: int,
) -> tuple[pd.DataFrame, dict[str, object]]:
    merged = week16_frame.merge(
        external_frame[
            [
                "chr",
                "pos",
                "cpg_id",
                "main_group_mvalue",
                "main_p",
                "main_fdr",
                "delta_beta",
                "main_dmp",
            ]
        ],
        on=["chr", "pos"],
        how="inner",
        suffixes=("_week16", "_external"),
        validate="many_to_one",
    )
    merged = merged.rename(
        columns={
            "cpg_id_week16": "week16_cpg_id",
            "cpg_id_external": "external_cpg_id",
            "main_group_mvalue": "external_group_mvalue",
            "main_p": "external_p",
            "main_fdr": "external_fdr",
            "delta_beta": "external_delta_beta",
            "main_dmp": "external_main_dmp",
        }
    )
    valid = merged[
        np.isfinite(merged["week16_group_mvalue"])
        & np.isfinite(merged["external_group_mvalue"])
    ].copy()
    valid["direction_concordant"] = (
        np.sign(valid["week16_group_mvalue"])
        == np.sign(valid["external_group_mvalue"])
    )
    concordant = int(valid["direction_concordant"].sum())
    discordant = int(valid.shape[0] - concordant)
    if valid.shape[0] > 0:
        binomial = stats.binomtest(concordant, valid.shape[0], 0.5, "two-sided")
        binomial_p = float(binomial.pvalue)
        concordance_fraction = concordant / valid.shape[0]
    else:
        binomial_p = np.nan
        concordance_fraction = np.nan
    correlations = correlation_values(
        valid["week16_group_mvalue"].to_numpy(dtype=float),
        valid["external_group_mvalue"].to_numpy(dtype=float),
    )
    support_met = (
        valid.shape[0] >= DIRECTION_MIN_CPGS
        and np.isfinite(concordance_fraction)
        and concordance_fraction > 0.5
        and np.isfinite(binomial_p)
        and binomial_p < 0.05
    )
    external_dmp_count = int(valid["external_main_dmp"].sum())
    overlap_formal_dmp = int(
        (
            valid["external_main_dmp"].astype(bool)
            & valid["week16_formal_dmp"].astype(bool)
        ).sum()
    )
    summary = {
        "cpg_set": set_name,
        "week16_cpgs": int(week16_frame.shape[0]),
        "external_annotation_matched": int(merged.shape[0]),
        "external_analysis_matched": int(valid.shape[0]),
        "direction_concordant": concordant,
        "direction_discordant": discordant,
        "concordance_fraction": concordance_fraction,
        "binomial_p_two_sided": binomial_p,
        "spearman_rho": correlations["spearman_rho"],
        "spearman_p": correlations["spearman_p"],
        "pearson_r": correlations["pearson_r"],
        "pearson_p": correlations["pearson_p"],
        "external_main_dmp_count": external_dmp_count,
        "week16_formal_dmp_count": week16_dmp_count,
        "overlap_formal_dmp": overlap_formal_dmp,
        "support_rule_min_matched_cpgs": DIRECTION_MIN_CPGS,
        "support_rule_concordance_gt": 0.50,
        "support_rule_binomial_p_lt": 0.05,
        "external_methylation_direction_support": (
            "met" if support_met else "not_met"
        ),
    }
    return valid, summary


def split_gene_field(values: pd.Series) -> set[str]:
    genes: set[str] = set()
    for value in values.dropna().astype(str):
        for gene in value.replace(",", ";").split(";"):
            normalized = gene.strip().upper()
            if normalized and normalized not in {"NA", "NAN", "."}:
                genes.add(normalized)
    return genes


def build_program_overlap(
    analyzed_annotation: pd.DataFrame,
    dmp_frame: pd.DataFrame,
) -> pd.DataFrame:
    locked_programs = read_csv_utf8(LOCK_GDM_PROGRAMS)
    pathway_lookup = read_csv_utf8(GDM_PATHWAYS)
    if locked_programs.shape[0] != 38:
        raise ValueError(
            f"Expected 38 frozen GDM programs, found {locked_programs.shape[0]}."
        )
    if not locked_programs["pathway"].is_unique:
        raise ValueError("Frozen GDM program identifiers are not unique.")
    programs = locked_programs.merge(
        pathway_lookup[["pathway", "leading_edge_genes"]],
        on="pathway",
        how="left",
        validate="one_to_one",
    )
    if programs["leading_edge_genes"].isna().any():
        raise ValueError("At least one frozen program lacks leading-edge genes.")

    background_genes = split_gene_field(
        analyzed_annotation["ucsc_refgene_name"]
    )
    external_gene_set = split_gene_field(
        dmp_frame.loc[dmp_frame["main_dmp"], "ucsc_refgene_name"]
    )
    background_gene_count = len(background_genes)
    external_dmp_gene_count = len(external_gene_set & background_genes)
    rows: list[dict[str, object]] = []
    for program in programs.itertuples(index=False):
        program_genes = split_gene_field(pd.Series([program.leading_edge_genes]))
        universe_genes = program_genes & background_genes
        overlap_genes = universe_genes & external_gene_set
        a = len(overlap_genes)
        b = len(universe_genes - external_gene_set)
        c = len(external_gene_set - universe_genes)
        d = background_gene_count - a - b - c
        if min(a, b, c, d) < 0:
            raise ValueError("Invalid Fisher exact contingency table.")
        if a + b == 0 or c + d == 0:
            odds_ratio = np.nan
            fisher_p = 1.0
        else:
            odds_ratio, fisher_p = stats.fisher_exact(
                [[a, b], [c, d]], alternative="greater"
            )
        rows.append(
            {
                "pathway": program.pathway,
                "collection": program.collection,
                "frozen_direction": program.direction,
                "program_leading_edge_genes": len(program_genes),
                "program_genes_in_epic_background": len(universe_genes),
                "background_genes": background_gene_count,
                "external_dmp_genes_in_background": external_dmp_gene_count,
                "external_dmp_overlap_genes": a,
                "overlap_gene_symbols": ";".join(sorted(overlap_genes)),
                "odds_ratio": odds_ratio,
                "fisher_p_one_sided": float(fisher_p),
                "label": "external_dmp_descriptive_overlap",
            }
        )
    result = pd.DataFrame(rows)
    result["fisher_fdr_38_programs"] = bh_adjust(
        result["fisher_p_one_sided"].to_numpy(dtype=float)
    )
    result["descriptive_overlap_fdr_lt_0_05"] = (
        result["fisher_fdr_38_programs"] < 0.05
    )
    return result.sort_values(
        ["fisher_p_one_sided", "pathway"],
        ascending=[True, True],
        kind="mergesort",
    ).reset_index(drop=True)


def make_figure(
    sample_metrics: pd.DataFrame,
    pca_scores: pd.DataFrame,
    dmp_frame: pd.DataFrame,
    coverage5_concordance: pd.DataFrame,
    program_overlap: pd.DataFrame,
    output_path: Path,
) -> None:
    figure, axes = plt.subplots(2, 2, figsize=(13, 10))

    axes[0, 0].hist(
        [
            sample_metrics.loc[
                sample_metrics["group"] == "Control", "beta_mean"
            ],
            sample_metrics.loc[
                sample_metrics["group"] == "GDM", "beta_mean"
            ],
        ],
        bins=12,
        label=["Control", "GDM"],
        color=["#5B7DB1", "#D17A45"],
    )
    axes[0, 0].set_title("Sample beta distributions")
    axes[0, 0].set_xlabel("Mean beta")
    axes[0, 0].set_ylabel("Samples")
    axes[0, 0].legend(frameon=False)

    for group, color in [("Control", "#5B7DB1"), ("GDM", "#D17A45")]:
        subset = pca_scores.loc[pca_scores["group"] == group]
        axes[0, 1].scatter(
            subset["PC1"],
            subset["PC2"],
            s=32,
            alpha=0.8,
            label=group,
            color=color,
        )
    axes[0, 1].set_title("Latent components after covariate residualization")
    axes[0, 1].set_xlabel("PC1")
    axes[0, 1].set_ylabel("PC2")
    axes[0, 1].legend(frameon=False)

    rng = np.random.default_rng(20261120)
    sample_size = min(80_000, dmp_frame.shape[0])
    positions = np.sort(
        rng.choice(dmp_frame.shape[0], size=sample_size, replace=False)
    )
    volcano = dmp_frame.iloc[positions]
    axes[1, 0].scatter(
        volcano["main_group_mvalue"],
        -np.log10(np.clip(volcano["main_p"], 1e-300, 1.0)),
        s=3,
        alpha=0.25,
        color="#667085",
        rasterized=True,
    )
    significant = dmp_frame.loc[dmp_frame["main_dmp"]]
    if not significant.empty:
        axes[1, 0].scatter(
            significant["main_group_mvalue"],
            -np.log10(np.clip(significant["main_p"], 1e-300, 1.0)),
            s=8,
            alpha=0.8,
            color="#C2513F",
        )
    axes[1, 0].axvline(0, color="#333333", linewidth=0.7)
    axes[1, 0].set_title("GSE200659 external DMP model")
    axes[1, 0].set_xlabel("GDM M-value coefficient")
    axes[1, 0].set_ylabel("-log10(P)")

    if not coverage5_concordance.empty:
        axes[1, 1].scatter(
            coverage5_concordance["week16_group_mvalue"],
            coverage5_concordance["external_group_mvalue"],
            s=7,
            alpha=0.35,
            color="#4F7C72",
            rasterized=True,
        )
    axes[1, 1].axhline(0, color="#333333", linewidth=0.7)
    axes[1, 1].axvline(0, color="#333333", linewidth=0.7)
    axes[1, 1].set_title("Coverage>=5 CpG direction concordance")
    axes[1, 1].set_xlabel("Week 16 GDM coefficient")
    axes[1, 1].set_ylabel("GSE200659 GDM coefficient")

    figure.suptitle("GSE200659 independent placental methylation audit")
    figure.tight_layout(rect=[0, 0, 1, 0.98])
    output_path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(output_path, dpi=180)
    plt.close(figure)

    second, second_axes = plt.subplots(1, 2, figsize=(13, 5))
    second_axes[0].hist(
        -np.log10(np.clip(program_overlap["fisher_p_one_sided"], 1e-300, 1.0)),
        bins=15,
        color="#6B7A5E",
    )
    second_axes[0].set_title("Frozen program descriptive overlap")
    second_axes[0].set_xlabel("-log10(one-sided Fisher P)")
    second_axes[0].set_ylabel("Programs")

    top = program_overlap.head(12).iloc[::-1]
    second_axes[1].barh(
        top["pathway"],
        -np.log10(np.clip(top["fisher_p_one_sided"], 1e-300, 1.0)),
        color="#8A6E52",
    )
    second_axes[1].set_title("Top descriptive overlaps")
    second_axes[1].set_xlabel("-log10(P)")
    second.tight_layout()
    second_path = output_path.with_name(
        "week17_gse200659_program_overlap.png"
    )
    second.savefig(second_path, dpi=180)
    plt.close(second)


def main() -> None:
    TABLE_DIR.mkdir(parents=True, exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    PROCESSED_DIR.mkdir(parents=True, exist_ok=True)

    sample_map = read_csv_utf8(SAMPLE_MAP)
    beta_columns, detection_columns = beta_columns_and_matrix_header(
        BETA_MATRIX
    )
    if set(sample_map["matrix_column"]) != set(beta_columns):
        missing_from_metadata = sorted(set(beta_columns) - set(sample_map["matrix_column"]))
        missing_from_matrix = sorted(set(sample_map["matrix_column"]) - set(beta_columns))
        raise ValueError(
            "GSE200659 matrix/sample metadata mismatch: "
            f"metadata missing={missing_from_metadata}, matrix missing={missing_from_matrix}"
        )
    sample_map = (
        sample_map.set_index("matrix_column")
        .loc[beta_columns]
        .rename_axis("sample_id")
        .reset_index()
    )

    beta = pd.read_csv(
        BETA_MATRIX,
        sep="\t",
        usecols=["ID_REF", *beta_columns],
        dtype={column: np.float32 for column in beta_columns},
    )
    beta = beta.rename(columns={"ID_REF": "cpg_id"})
    if beta["cpg_id"].duplicated().any():
        raise ValueError("Duplicate CpG identifiers in GSE200659 beta matrix.")
    beta_values = beta[beta_columns].to_numpy(dtype=np.float32)
    beta_mean = np.nanmean(beta_values, axis=1)
    beta_variance = np.nanvar(beta_values, axis=1, ddof=1)
    beta_missing = np.isnan(beta_values).sum(axis=1)

    annotation = pd.read_csv(ANNOTATION, sep="\t")
    if annotation["cpg_id"].duplicated().any():
        raise ValueError("Duplicate CpG identifiers in EPIC annotation.")
    analysis_frame = beta[["cpg_id"]].merge(
        annotation, on="cpg_id", how="left", validate="one_to_one"
    )
    analysis_frame["mean_beta"] = beta_mean
    analysis_frame["beta_variance"] = beta_variance
    autosomal = analysis_frame["chr"].astype(str).str.match(
        r"^chr([1-9]|1[0-9]|2[0-2])$"
    )
    analyzable = (
        autosomal
        & analysis_frame["pos"].notna()
        & pd.Series(beta_missing, index=analysis_frame.index).eq(0)
        & np.isfinite(analysis_frame["mean_beta"])
        & analysis_frame["mean_beta"].ge(ANALYSIS_BETA_MIN)
        & analysis_frame["mean_beta"].le(ANALYSIS_BETA_MAX)
        & np.isfinite(analysis_frame["beta_variance"])
        & analysis_frame["beta_variance"].gt(0)
    )
    analyzed_annotation = analysis_frame.loc[analyzable].copy().reset_index(
        drop=True
    )
    analyzed_beta = beta_values[analyzable.to_numpy()]
    if analyzed_annotation.shape[0] < 100_000:
        raise ValueError(
            f"Too few analyzable probes: {analyzed_annotation.shape[0]}"
        )
    mvalues = np.log2(
        (analyzed_beta.astype(np.float64) + 1e-6)
        / (1.0 - analyzed_beta.astype(np.float64) + 1e-6)
    )

    continuous, base_covariates_frame = build_covariates(sample_map)
    base_covariates = base_covariates_frame.to_numpy(dtype=float)
    group_code = continuous["group_code"].to_numpy(dtype=float)
    pcs, pca_scores, pca_variance, pca_design_rank = pca_latent_components(
        mvalues,
        base_covariates,
        sample_map["sample_id"].tolist(),
        sample_map["group"].tolist(),
    )
    main_covariates = np.column_stack([base_covariates, pcs])
    (
        main_coefficient,
        main_se,
        main_t,
        main_p,
        main_rank,
        main_df,
    ) = fit_ols_group_effect(mvalues, group_code, main_covariates)
    (
        sensitivity_coefficient,
        sensitivity_se,
        sensitivity_t,
        sensitivity_p,
        sensitivity_rank,
        sensitivity_df,
    ) = fit_ols_group_effect(mvalues, group_code, base_covariates)

    beta_numeric = analyzed_beta.astype(np.float64)
    gdm_mask = sample_map["group"].eq("GDM").to_numpy()
    control_mask = sample_map["group"].eq("Control").to_numpy()
    dmp = analyzed_annotation[
        [
            "cpg_id",
            "chr",
            "pos",
            "strand",
            "ucsc_refgene_name",
            "ucsc_refgene_group",
            "mean_beta",
        ]
    ].copy()
    dmp["mean_beta_gdm"] = beta_numeric[:, gdm_mask].mean(axis=1)
    dmp["mean_beta_control"] = beta_numeric[:, control_mask].mean(axis=1)
    dmp["delta_beta"] = dmp["mean_beta_gdm"] - dmp["mean_beta_control"]
    dmp = add_model_columns(
        dmp, "main", main_coefficient, main_se, main_t, main_p
    )
    dmp = add_model_columns(
        dmp,
        "sensitivity",
        sensitivity_coefficient,
        sensitivity_se,
        sensitivity_t,
        sensitivity_p,
    )
    dmp["main_dmp"] = (
        dmp["main_fdr"].lt(MAIN_FDR)
        & dmp["delta_beta"].abs().gt(MAIN_DELTA_BETA)
    )
    dmp["sensitivity_dmp_fdr_only"] = dmp["sensitivity_fdr"].lt(MAIN_FDR)
    dmp["chr_number"] = (
        dmp["chr"].astype(str).str.replace("chr", "", regex=False).astype(int)
    )
    dmp = dmp.sort_values(
        ["chr_number", "pos"], kind="mergesort"
    ).drop(columns="chr_number").reset_index(drop=True)
    dmp_all_path = TABLE_DIR / "week17_gse200659_dmp_all.csv"
    dmp_significant_path = TABLE_DIR / "week17_gse200659_dmp_significant.csv"
    dmp_sensitivity_path = (
        TABLE_DIR / "week17_gse200659_dmp_sensitivity_significant.csv"
    )
    write_csv_utf8(dmp, dmp_all_path)
    write_csv_utf8(dmp.loc[dmp["main_dmp"]], dmp_significant_path)
    write_csv_utf8(
        dmp.loc[dmp["sensitivity_dmp_fdr_only"]],
        dmp_sensitivity_path,
    )

    sample_metrics = sample_map[
        ["sample_id", "group", "slide", "fetal_sex", "maternal_age", "bmi"]
    ].copy()
    sample_metrics["beta_missing_count"] = np.isnan(analyzed_beta).sum(axis=0)
    sample_metrics["beta_mean"] = np.nanmean(analyzed_beta, axis=0)
    sample_metrics["beta_sd"] = np.nanstd(analyzed_beta, axis=0, ddof=1)
    sample_metrics["beta_min"] = np.nanmin(analyzed_beta, axis=0)
    sample_metrics["beta_max"] = np.nanmax(analyzed_beta, axis=0)
    sample_metrics["qc_status"] = np.where(
        (sample_metrics["beta_missing_count"] == 0)
        & sample_metrics["beta_min"].ge(0)
        & sample_metrics["beta_max"].le(1),
        "pass",
        "fail",
    )
    sample_qc_path = TABLE_DIR / "week17_gse200659_sample_qc.csv"
    write_csv_utf8(sample_metrics, sample_qc_path)
    write_csv_utf8(
        pca_scores,
        PROCESSED_DIR / "gse200659_latent_component_scores.csv",
    )
    write_csv_utf8(
        pca_variance,
        TABLE_DIR / "week17_gse200659_pca_variance.csv",
    )

    week16_primary_all = pd.read_csv(WEEK16_DMP_PRIMARY_ALL, sep="\t")
    week16_coverage5_all = pd.read_csv(WEEK16_DMP_COVERAGE5_ALL, sep="\t")
    week16_primary_all["week16_formal_dmp"] = False
    week16_coverage5_all["week16_formal_dmp"] = False
    week16_dmp = read_csv_utf8(WEEK16_DMP_SIGNIFICANT)
    week16_formal_dmp_count = int(week16_dmp.shape[0])
    if week16_formal_dmp_count > 0:
        formal_ids = set(week16_dmp["cpg_id"].astype(str))
        week16_primary_all["week16_formal_dmp"] = week16_primary_all[
            "cpg_id"
        ].astype(str).isin(formal_ids)
        week16_coverage5_all["week16_formal_dmp"] = week16_coverage5_all[
            "cpg_id"
        ].astype(str).isin(formal_ids)

    external_columns = [
        "chr",
        "pos",
        "cpg_id",
        "main_group_mvalue",
        "main_p",
        "main_fdr",
        "delta_beta",
        "main_dmp",
    ]
    external_core = dmp[external_columns].copy()

    coverage10_frame = week16_primary_all[
        [
            "cpg_id",
            "chr",
            "pos",
            "group_beta_mvalue",
            "p_value",
            "FDR",
            "week16_formal_dmp",
        ]
    ].rename(
        columns={
            "group_beta_mvalue": "week16_group_mvalue",
            "p_value": "week16_p",
            "FDR": "week16_fdr",
        }
    )
    coverage5_frame = week16_coverage5_all[
        [
            "cpg_id",
            "chr",
            "pos",
            "group_beta_mvalue",
            "p_value",
            "FDR",
            "week16_formal_dmp",
        ]
    ].rename(
        columns={
            "group_beta_mvalue": "week16_group_mvalue",
            "p_value": "week16_p",
            "FDR": "week16_fdr",
        }
    )

    direct_eqtm = read_csv_utf8(WEEK16_EQTM_ALL)
    direct_eqtm = direct_eqtm.loc[
        direct_eqtm["cis_region"].eq("direct_tss2kb_or_gene_body")
    ].copy()
    eqtm_cpg_frame = direct_eqtm[["cpg_id"]].drop_duplicates().merge(
        week16_coverage5_all[
            [
                "cpg_id",
                "chr",
                "pos",
                "group_beta_mvalue",
                "p_value",
                "FDR",
                "week16_formal_dmp",
            ]
        ],
        on="cpg_id",
        how="left",
        validate="one_to_one",
    ).rename(
        columns={
            "group_beta_mvalue": "week16_group_mvalue",
            "p_value": "week16_p",
            "FDR": "week16_fdr",
        }
    )

    coverage10_concordance, coverage10_summary = direction_summary_for_set(
        "coverage10_main",
        coverage10_frame,
        external_core,
        week16_formal_dmp_count,
    )
    coverage5_concordance, coverage5_summary = direction_summary_for_set(
        "coverage5_sensitivity",
        coverage5_frame,
        external_core,
        week16_formal_dmp_count,
    )
    eqtm_concordance, eqtm_summary = direction_summary_for_set(
        "direct_cis_eqtm_unique_cpg",
        eqtm_cpg_frame,
        external_core,
        week16_formal_dmp_count,
    )
    direction_tables = []
    for set_name, frame in [
        ("coverage10_main", coverage10_concordance),
        ("coverage5_sensitivity", coverage5_concordance),
        ("direct_cis_eqtm_unique_cpg", eqtm_concordance),
    ]:
        table = frame.copy()
        table.insert(0, "cpg_set", set_name)
        direction_tables.append(table)
    direction_concordance = pd.concat(
        direction_tables, ignore_index=True, sort=False
    )
    direction_summary = pd.DataFrame(
        [coverage10_summary, coverage5_summary, eqtm_summary]
    )
    write_csv_utf8(
        direction_concordance,
        TABLE_DIR / "week17_cpg_direction_concordance.csv",
    )
    write_csv_utf8(
        direction_summary,
        TABLE_DIR / "week17_cpg_replication_summary.csv",
    )

    direct_eqtm_external = direct_eqtm.merge(
        week16_coverage5_all[["cpg_id", "pos"]],
        on="cpg_id",
        how="left",
        validate="many_to_one",
    ).merge(
        external_core,
        on=["chr", "pos"],
        how="left",
        suffixes=("_week16", "_external"),
        validate="many_to_one",
    )
    direct_eqtm_external = direct_eqtm_external.rename(
        columns={
            "cpg_id_week16": "cpg_id",
            "cpg_id_external": "external_cpg_id",
            "main_group_mvalue": "external_group_mvalue",
            "main_p": "external_p",
            "main_fdr": "external_fdr",
            "delta_beta": "external_delta_beta",
            "main_dmp": "external_main_dmp",
        }
    )
    direct_eqtm_external["external_methylation_mapped"] = direct_eqtm_external[
        "external_group_mvalue"
    ].notna()
    direct_eqtm_external["week16_coupling_fdr_lt_0_10"] = direct_eqtm_external[
        "FDR"
    ].lt(0.10)
    write_csv_utf8(
        direct_eqtm_external,
        TABLE_DIR / "week17_eqtm_external_evidence.csv",
    )
    eqtm_gene_summary = (
        direct_eqtm_external.groupby("gene_symbol", dropna=False)
        .agg(
            direct_cpg_pairs=("cpg_id", "size"),
            unique_cpgs=("cpg_id", "nunique"),
            externally_mapped_cpgs=("external_methylation_mapped", "sum"),
            external_main_dmps=("external_main_dmp", "sum"),
            minimum_external_p=("external_p", "min"),
            minimum_external_fdr=("external_fdr", "min"),
            minimum_week16_coupling_fdr=("FDR", "min"),
        )
        .reset_index()
        .sort_values(
            ["external_main_dmps", "minimum_external_fdr", "gene_symbol"],
            ascending=[False, True, True],
            kind="mergesort",
        )
    )
    write_csv_utf8(
        eqtm_gene_summary,
        TABLE_DIR / "week17_eqtm_external_gene_summary.csv",
    )

    program_overlap = build_program_overlap(analyzed_annotation, dmp)
    write_csv_utf8(
        program_overlap,
        TABLE_DIR / "week17_program_external_overlap.csv",
    )

    main_dmp_count = int(dmp["main_dmp"].sum())
    main_hyper = int(
        (dmp["main_dmp"] & dmp["main_group_mvalue"].gt(0)).sum()
    )
    main_hypo = int(
        (dmp["main_dmp"] & dmp["main_group_mvalue"].lt(0)).sum()
    )
    sensitivity_dmp_count = int(dmp["sensitivity_dmp_fdr_only"].sum())
    stable_external_dmp_count = int(
        (dmp["main_dmp"] & dmp["sensitivity_dmp_fdr_only"]).sum()
    )
    direction_labels = direction_summary.loc[
        direction_summary["external_methylation_direction_support"].eq("met"),
        "cpg_set",
    ].tolist()
    program_fdr_count = int(program_overlap["descriptive_overlap_fdr_lt_0_05"].sum())
    evidence_rows = [
        ("external_dataset", "GSE200659"),
        ("external_samples", 60),
        ("external_gdm_samples", 30),
        ("external_control_samples", 30),
        ("beta_matrix_probes", beta.shape[0]),
        ("epic_annotation_probes", annotation.shape[0]),
        ("analysis_probes", dmp.shape[0]),
        ("main_model_rank", main_rank),
        ("main_model_columns", main_rank),
        ("main_model_degrees_freedom", main_df),
        ("sensitivity_model_rank", sensitivity_rank),
        ("sensitivity_model_columns", sensitivity_rank),
        ("sensitivity_model_degrees_freedom", sensitivity_df),
        (
            "latent_component_definition",
            "latent_components_not_measured_cell_fractions",
        ),
        ("latent_components", PCA_COMPONENTS),
        ("pca_residualization_design_rank", pca_design_rank),
        ("main_dmps", main_dmp_count),
        ("main_hyper_gdm_dmps", main_hyper),
        ("main_hypo_gdm_dmps", main_hypo),
        ("sensitivity_dmps_fdr_only", sensitivity_dmp_count),
        ("stable_external_dmps_both_models", stable_external_dmp_count),
        (
            "external_dmp_model_stability",
            "no_overlap" if stable_external_dmp_count == 0 else "overlap_present",
        ),
        ("minimum_main_fdr", float(dmp["main_fdr"].min())),
        ("minimum_sensitivity_fdr", float(dmp["sensitivity_fdr"].min())),
        ("week16_formal_dmps", week16_formal_dmp_count),
        (
            "coverage10_direction_support",
            coverage10_summary["external_methylation_direction_support"],
        ),
        (
            "coverage5_direction_support",
            coverage5_summary["external_methylation_direction_support"],
        ),
        (
            "direct_cis_eqtm_direction_support",
            eqtm_summary["external_methylation_direction_support"],
        ),
        ("direction_support_sets_met", ";".join(direction_labels) or "none"),
        ("direct_cis_eqtm_pairs", direct_eqtm_external.shape[0]),
        ("direct_cis_eqtm_unique_cpgs", direct_eqtm_external["cpg_id"].nunique()),
        (
            "direct_cis_eqtm_pairs_external_mapped",
            int(direct_eqtm_external["external_methylation_mapped"].sum()),
        ),
        (
            "direct_cis_eqtm_pairs_external_main_dmp",
            int(
                direct_eqtm_external["external_main_dmp"]
                .eq(True)
                .sum()
            ),
        ),
        ("frozen_gdm_programs", program_overlap.shape[0]),
        (
            "programs_with_any_external_dmp_overlap",
            int(program_overlap["external_dmp_overlap_genes"].gt(0).sum()),
        ),
        (
            "programs_descriptive_overlap_fdr_lt_0_05",
            program_fdr_count,
        ),
        (
            "minimum_program_overlap_fdr",
            float(program_overlap["fisher_fdr_38_programs"].min()),
        ),
        ("formal_stable_coupling_genes", 0),
        ("M2", "not_evaluated_week17"),
        ("M3", "not_met"),
        ("M4", "not_met"),
        ("technical_status", "completed_pending_human_review"),
    ]
    evidence_summary = pd.DataFrame(evidence_rows, columns=["metric", "value"])
    write_csv_utf8(
        evidence_summary,
        TABLE_DIR / "week17_epigenetic_evidence_summary.csv",
    )

    figure_path = FIGURE_DIR / "week17_gse200659_external_evidence.png"
    make_figure(
        sample_metrics,
        pca_scores,
        dmp,
        coverage5_concordance,
        program_overlap,
        figure_path,
    )

    download_audit = read_csv_utf8(DOWNLOAD_AUDIT)
    sample_map_audit = read_csv_utf8(SAMPLE_MAP_AUDIT)
    annotation_audit = read_csv_utf8(ANNOTATION_AUDIT)
    validation_checks = [
        (
            "download_audit",
            int(download_audit.loc[download_audit["status"].eq("pass")].shape[0]),
            download_audit.shape[0],
            bool(download_audit["status"].eq("pass").all()),
            "all GEO and annotation downloads passed length audit",
        ),
        (
            "sample_map_audit",
            int(sample_map_audit.loc[sample_map_audit["status"].eq("pass")].shape[0]),
            sample_map_audit.shape[0],
            bool(sample_map_audit["status"].eq("pass").all()),
            "metadata sample checks",
        ),
        (
            "annotation_audit",
            int(annotation_audit.loc[annotation_audit["status"].eq("pass")].shape[0]),
            annotation_audit.shape[0],
            bool(annotation_audit["status"].eq("pass").all()),
            "EPIC hg19 annotation checks",
        ),
        (
            "matrix_beta_columns",
            len(beta_columns),
            60,
            len(beta_columns) == 60,
            "one processed average-beta column per participant",
        ),
        (
            "matrix_detection_columns_ignored",
            len(detection_columns),
            60,
            len(detection_columns) == 60,
            "detection-P columns are not treated as samples",
        ),
        (
            "matrix_sample_set_matches_metadata",
            len(set(beta_columns) & set(sample_map["sample_id"])),
            60,
            set(beta_columns) == set(sample_map["sample_id"]),
            "exact matrix-column and GSM-title mapping",
        ),
        (
            "analysis_probes",
            dmp.shape[0],
            100_000,
            dmp.shape[0] >= 100_000,
            "chr1-chr22, mean-beta and variance filters applied",
        ),
        (
            "main_model_estimable",
            main_rank,
            main_rank,
            main_df > 0,
            "design rank equals columns and residual df is positive",
        ),
        (
            "sensitivity_model_estimable",
            sensitivity_rank,
            sensitivity_rank,
            sensitivity_df > 0,
            "sensitivity design rank equals columns",
        ),
        (
            "sample_qc",
            int(sample_metrics["qc_status"].eq("pass").sum()),
            60,
            sample_metrics["qc_status"].eq("pass").all(),
            "no beta missingness or out-of-range values",
        ),
        (
            "formal_stable_coupling_genes",
            0,
            0,
            True,
            "no formal internal eQTM candidate from Week 16",
        ),
        (
            "M4_status",
            "not_met",
            "not_met",
            True,
            "M4 is adjudicated at Week 19",
        ),
    ]
    validation = pd.DataFrame(
        [
            {
                "check": check,
                "value": value,
                "expected": expected,
                "status": "pass" if passed else "fail",
                "detail": detail,
            }
            for check, value, expected, passed, detail in validation_checks
        ]
    )
    write_csv_utf8(
        validation,
        TABLE_DIR / "week17_gse200659_validation.csv",
    )

    settings = {
        "analysis": "week17_gse200659_external_placental_methylation",
        "accession": "GSE200659",
        "platform": "GPL23976",
        "main_model": (
            "M ~ GDM + maternal_age + BMI + parity + delivery_mode + "
            "gestational_age + fetal_sex + slide + PC1..PC4"
        ),
        "sensitivity_model": (
            "M ~ GDM + maternal_age + BMI + parity + delivery_mode + "
            "gestational_age + fetal_sex + slide"
        ),
        "cell_heterogeneity": "latent_components_not_measured_cell_fractions",
        "main_fdr": MAIN_FDR,
        "main_delta_beta": MAIN_DELTA_BETA,
        "direction_rule": {
            "minimum_matched_cpgs": DIRECTION_MIN_CPGS,
            "concordance_gt": 0.50,
            "binomial_p_lt": 0.05,
        },
        "versions": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "pandas": pd.__version__,
            "scipy": scipy.__version__,
            "matplotlib": matplotlib.__version__,
        },
    }
    settings_path = LOG_DIR / "week17_analysis_settings.json"
    settings_path.write_text(
        json.dumps(settings, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )

    input_paths = [
        BETA_MATRIX,
        ANNOTATION,
        SAMPLE_MAP,
        SAMPLE_MAP_AUDIT,
        ANNOTATION_AUDIT,
        DOWNLOAD_AUDIT,
        DOWNLOAD_MANIFEST,
        WEEK16_DMP_PRIMARY_ALL,
        WEEK16_DMP_COVERAGE5_ALL,
        WEEK16_DMP_SIGNIFICANT,
        WEEK16_EQTM_ALL,
        WEEK16_PROGRAM,
        LOCK_GDM_PROGRAMS,
        GDM_PATHWAYS,
    ]
    output_paths = [
        dmp_all_path,
        dmp_significant_path,
        dmp_sensitivity_path,
        sample_qc_path,
        PROCESSED_DIR / "gse200659_latent_component_scores.csv",
        TABLE_DIR / "week17_gse200659_pca_variance.csv",
        TABLE_DIR / "week17_cpg_direction_concordance.csv",
        TABLE_DIR / "week17_cpg_replication_summary.csv",
        TABLE_DIR / "week17_eqtm_external_evidence.csv",
        TABLE_DIR / "week17_eqtm_external_gene_summary.csv",
        TABLE_DIR / "week17_program_external_overlap.csv",
        TABLE_DIR / "week17_epigenetic_evidence_summary.csv",
        TABLE_DIR / "week17_gse200659_validation.csv",
        figure_path,
        figure_path.with_name("week17_gse200659_program_overlap.png"),
        settings_path,
    ]
    manifest_rows = []
    for role, paths in [("input", input_paths), ("output", output_paths)]:
        for path in paths:
            manifest_rows.append(
                {
                    "role": role,
                    "path": str(path.relative_to(PROJECT_ROOT)).replace("\\", "/"),
                    "bytes": path.stat().st_size,
                    "sha256": sha256_file(path),
                }
            )
    manifest_rows.append(
        {
            "role": "script",
            "path": str(Path(__file__).relative_to(PROJECT_ROOT)).replace("\\", "/"),
            "bytes": Path(__file__).stat().st_size,
            "sha256": sha256_file(Path(__file__)),
        }
    )
    write_csv_utf8(
        pd.DataFrame(manifest_rows),
        TABLE_DIR / "week17_gse200659_run_manifest.csv",
    )

    failures = validation.loc[validation["status"] != "pass"]
    if not failures.empty:
        raise RuntimeError(
            "Week 17 technical validation failed:\n"
            + failures.to_string(index=False)
        )
    print(
        "Week 17 complete: "
        f"{dmp.shape[0]} probes, {main_dmp_count} external main DMPs, "
        f"{sensitivity_dmp_count} sensitivity DMPs."
    )
    print(direction_summary.to_string(index=False))
    print(
        f"Program overlaps with any external DMP: "
        f"{int(program_overlap['external_dmp_overlap_genes'].gt(0).sum())}; "
        f"FDR<0.05 descriptive programs: {program_fdr_count}"
    )


if __name__ == "__main__":
    main()
