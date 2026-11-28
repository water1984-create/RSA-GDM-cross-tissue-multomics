#!/usr/bin/env python
"""Week 13 single-cell QC and initial annotation.

The script deliberately keeps RPL decidua, RPL villi and GDM placenta as
separate strata. It performs QC, clustering and broad marker-based annotation
only. No pseudobulk, cell-composition test or cross-disease integration is
performed in this task package.
"""

from __future__ import annotations

import gc
import hashlib
import importlib.metadata
import json
import os
import platform
import random
import sys
import time
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")
os.environ.setdefault("PYTHONHASHSEED", "20261117")

import anndata as ad
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
from scipy import io, sparse


PROJECT_ROOT = Path(__file__).resolve().parents[2]
SAMPLE_MAP_PATH = PROJECT_ROOT / "data" / "metadata" / "week13_singlecell_sample_map.csv"
DOWNLOAD_PENDING_PATH = (
    PROJECT_ROOT / "results" / "tables" / "week13_singlecell_download_pending.csv"
)
DOWNLOAD_MANIFEST_PATH = (
    PROJECT_ROOT / "results" / "tables" / "week13_singlecell_download_manifest.csv"
)
DOWNLOAD_AUDIT_PATH = (
    PROJECT_ROOT / "results" / "tables" / "week13_singlecell_download_audit.csv"
)
TABLE_ROOT = PROJECT_ROOT / "results" / "tables"
FIGURE_ROOT = PROJECT_ROOT / "figures"
LOG_ROOT = PROJECT_ROOT / "results" / "logs" / "week13"
SEED = 20261117

MIN_GENES = 200
MIN_COUNTS = 500
MAX_MT_PCT = 20.0
DOUBLET_QUANTILE = 0.995
DOUBLET_PROXY_LABEL = "high_umi_and_gene_quantile_proxy"
PRIMARY_RESOLUTION = 0.6
RESOLUTIONS = (0.4, 0.6, 0.8, 1.0)

RPL_DONORS = {
    "NC6": "Control",
    "NC7": "Control",
    "NC8": "Control",
    "RM6": "RPL",
    "RM7": "RPL",
    "RM8": "RPL",
}
GDM_GSMS = {"GSM5261695", "GSM5261696", "GSM5261697", "GSM5261698"}
GDM_GROUPS = {
    "GSM5261695": "Control",
    "GSM5261696": "Control",
    "GSM5261697": "GDM",
    "GSM5261698": "GDM",
}


@dataclass(frozen=True)
class Stratum:
    stratum_id: str
    stratum_label: str
    accession: str
    tissue: str
    context: str


STRATA = (
    Stratum(
        "rpl_decidua",
        "RPL decidua",
        "GSE214607",
        "decidua",
        "maternal_decidua",
    ),
    Stratum(
        "rpl_villi",
        "RPL villi",
        "GSE214607",
        "villi",
        "placental_villi",
    ),
    Stratum(
        "gdm_placenta",
        "GDM placenta",
        "GSE173193",
        "placenta",
        "exploratory_2v2_placenta",
    ),
)


MARKER_PANELS = {
    "maternal_decidua": {
        "Decidual_stromal": [
            "DCN",
            "LUM",
            "COL1A1",
            "COL1A2",
            "PDGFRA",
        ],
        "Endothelial": ["PECAM1", "VWF", "EMCN", "KDR", "ESAM"],
        "T_cell": ["CD3D", "CD3E", "CD2", "TRAC", "IL7R"],
        "NK_cell": ["NKG7", "GNLY", "KLRD1", "NCAM1", "PRF1"],
        "Myeloid": ["CD68", "CD14", "C1QA", "LYZ", "AIF1", "FCGR3A"],
        "B_or_plasma": ["CD79A", "MS4A1", "MZB1", "JCHAIN", "DERL3"],
        "Epithelial_or_glandular": [
            "EPCAM",
            "KRT7",
            "KRT8",
            "KRT18",
            "KRT19",
        ],
        "Perivascular_or_mural": ["ACTA2", "RGS5", "NOTCH3", "MCAM", "MYH11"],
        "Mast_cell": ["TPSAB1", "TPSB2", "CPA3", "MS4A2", "KIT"],
    },
    "placental_villi": {
        "Villous_cytotrophoblast": ["KRT7", "TP63", "EPCAM", "KRT8", "KRT18"],
        "Syncytiotrophoblast": ["CGB", "CGB3", "CGB5", "CSH1", "PSG4", "GCM1"],
        "Extravillous_trophoblast": ["HLA-G", "MMP2", "ITGA1", "ITGA5", "FN1"],
        "Villous_stromal": ["DCN", "COL1A1", "COL1A2", "LUM", "PDGFRA"],
        "Endothelial": ["PECAM1", "VWF", "EMCN", "KDR", "ESAM"],
        "Hofbauer_or_myeloid": [
            "CD68",
            "CD14",
            "C1QA",
            "LYVE1",
            "AIF1",
            "FCGR3A",
        ],
        "T_cell": ["CD3D", "CD3E", "CD2", "TRAC", "IL7R"],
        "NK_cell": ["NKG7", "GNLY", "KLRD1", "NCAM1", "PRF1"],
        "B_or_plasma": ["CD79A", "MS4A1", "MZB1", "JCHAIN", "DERL3"],
        "Perivascular_or_mural": ["ACTA2", "RGS5", "NOTCH3", "MCAM", "MYH11"],
    },
    "exploratory_2v2_placenta": {
        "Villous_cytotrophoblast": ["KRT7", "TP63", "EPCAM", "KRT8", "KRT18"],
        "Syncytiotrophoblast": ["CGB", "CGB3", "CGB5", "CSH1", "PSG4", "GCM1"],
        "Extravillous_trophoblast": ["HLA-G", "MMP2", "ITGA1", "ITGA5", "FN1"],
        "Villous_stromal": ["DCN", "COL1A1", "COL1A2", "LUM", "PDGFRA"],
        "Endothelial": ["PECAM1", "VWF", "EMCN", "KDR", "ESAM"],
        "Hofbauer_or_myeloid": [
            "CD68",
            "CD14",
            "C1QA",
            "LYVE1",
            "AIF1",
            "FCGR3A",
        ],
        "T_cell": ["CD3D", "CD3E", "CD2", "TRAC", "IL7R"],
        "NK_cell": ["NKG7", "GNLY", "KLRD1", "NCAM1", "PRF1"],
        "B_or_plasma": ["CD79A", "MS4A1", "MZB1", "JCHAIN", "DERL3"],
        "Perivascular_or_mural": ["ACTA2", "RGS5", "NOTCH3", "MCAM", "MYH11"],
    },
}


def ensure_directories() -> None:
    for path in (TABLE_ROOT, FIGURE_ROOT, LOG_ROOT):
        path.mkdir(parents=True, exist_ok=True)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest().upper()


def write_csv(path: Path, frame: pd.DataFrame) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, index=False, encoding="utf-8", lineterminator="\n")


def read_csv(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, dtype=str, keep_default_na=False)


def package_version(package: str) -> str:
    try:
        return importlib.metadata.version(package)
    except importlib.metadata.PackageNotFoundError:
        return "not_installed"


def unique_feature_names(values: Iterable[object]) -> list[str]:
    counts: Counter[str] = Counter()
    names: list[str] = []
    for value in values:
        name = str(value).strip()
        if not name or name.lower() == "nan":
            name = "unnamed_feature"
        counts[name] += 1
        names.append(name if counts[name] == 1 else f"{name}-{counts[name]}")
    return names


def read_features(path: Path) -> tuple[pd.DataFrame, np.ndarray, int]:
    features = pd.read_csv(path, sep="\t", header=None, dtype=str)
    if features.shape[1] < 2:
        raise ValueError(f"{path}: expected at least two feature columns")

    feature_ids = features.iloc[:, 0].fillna("").astype(str).str.strip()
    symbols = features.iloc[:, 1].fillna("").astype(str).str.strip()
    symbols = symbols.where(symbols.ne("") & symbols.ne("nan"), feature_ids)

    if features.shape[1] >= 3:
        feature_types = features.iloc[:, 2].fillna("").astype(str).str.strip()
        expression_mask = feature_types.str.lower().isin(
            {"gene expression", "geneexpression", "gene"}
        )
        if expression_mask.sum() == 0:
            expression_mask = pd.Series(True, index=features.index)
    else:
        feature_types = pd.Series("Gene Expression", index=features.index)
        expression_mask = pd.Series(True, index=features.index)

    selected = features.loc[expression_mask].reset_index(drop=True)
    selected_ids = feature_ids.loc[expression_mask].reset_index(drop=True)
    selected_symbols = symbols.loc[expression_mask].reset_index(drop=True)
    selected_types = feature_types.loc[expression_mask].reset_index(drop=True)
    names = unique_feature_names(selected_symbols)

    var = pd.DataFrame(
        {
            "gene_id": selected_ids.astype(str).to_numpy(),
            "symbol": selected_symbols.astype(str).to_numpy(),
            "feature_type": selected_types.astype(str).to_numpy(),
        },
        index=pd.Index(names, name=None),
    )
    return var, expression_mask.to_numpy(dtype=bool), int(features.shape[0])


def read_barcodes(path: Path) -> list[str]:
    frame = pd.read_csv(path, sep="\t", header=None, dtype=str)
    if frame.empty:
        raise ValueError(f"{path}: no barcodes")
    barcodes = frame.iloc[:, 0].fillna("").astype(str).str.strip().tolist()
    if any(not value for value in barcodes):
        raise ValueError(f"{path}: empty barcode")
    return barcodes


def load_library(
    sample: pd.Series,
    downloads: pd.DataFrame,
    stratum: Stratum,
) -> tuple[ad.AnnData, dict[str, object]]:
    gsm = str(sample["gsm"])
    sample_files = downloads.loc[downloads["gsm"].eq(gsm)]
    roles = sample_files.set_index("file_role")["relative_path"].to_dict()
    if set(roles) != {"barcodes", "features", "matrix"}:
        raise ValueError(f"{gsm}: expected barcodes/features/matrix, found {sorted(roles)}")

    barcode_path = PROJECT_ROOT / roles["barcodes"]
    feature_path = PROJECT_ROOT / roles["features"]
    matrix_path = PROJECT_ROOT / roles["matrix"]
    for path in (barcode_path, feature_path, matrix_path):
        if not path.exists() or path.stat().st_size == 0:
            raise FileNotFoundError(f"Missing or empty input: {path}")

    barcodes = read_barcodes(barcode_path)
    var, expression_mask, full_feature_count = read_features(feature_path)
    matrix = io.mmread(matrix_path)
    if not sparse.issparse(matrix):
        matrix = sparse.coo_matrix(matrix)
    matrix = matrix.tocsr()
    if matrix.shape[0] != full_feature_count:
        raise ValueError(
            f"{gsm}: matrix has {matrix.shape[0]} rows but features file has "
            f"{full_feature_count}"
        )
    if matrix.shape[1] != len(barcodes):
        raise ValueError(
            f"{gsm}: matrix has {matrix.shape[1]} columns but barcodes file has "
            f"{len(barcodes)}"
        )
    matrix = matrix[expression_mask, :].T.tocsr()
    if matrix.shape != (len(barcodes), len(var)):
        raise ValueError(f"{gsm}: unexpected expression matrix shape {matrix.shape}")

    obs_names = [f"{sample['library_id']}|{barcode}" for barcode in barcodes]
    obs = pd.DataFrame(
        {
            "raw_barcode": barcodes,
            "accession": str(sample["accession"]),
            "gsm": gsm,
            "library_id": str(sample["library_id"]),
            "donor_id": str(sample["donor_id"]),
            "tissue": str(sample["tissue"]),
            "condition_raw": str(sample["condition_raw"]),
            "group": str(sample["group"]),
            "analysis_role": str(sample["analysis_role"]),
            "dataset_stratum": stratum.stratum_id,
        },
        index=pd.Index(obs_names, name=None),
    )
    adata = ad.AnnData(X=matrix, obs=obs, var=var)
    adata.uns["input_audit"] = {
        "full_feature_count": full_feature_count,
        "expression_feature_count": int(expression_mask.sum()),
        "matrix_nonzero_values": int(matrix.nnz),
    }
    audit = {
        "stratum_id": stratum.stratum_id,
        "accession": str(sample["accession"]),
        "gsm": gsm,
        "library_id": str(sample["library_id"]),
        "donor_id": str(sample["donor_id"]),
        "group": str(sample["group"]),
        "tissue": str(sample["tissue"]),
        "full_feature_count": full_feature_count,
        "expression_feature_count": int(expression_mask.sum()),
        "cell_count": int(adata.n_obs),
        "nonzero_values": int(matrix.nnz),
        "matrix_bytes": matrix_path.stat().st_size,
        "matrix_sha256": sha256_file(matrix_path),
    }
    return adata, audit


def add_qc_metrics(adata: ad.AnnData) -> None:
    upper = adata.var_names.astype(str).str.upper()
    adata.var["mt"] = upper.str.startswith("MT-")
    adata.var["ribo"] = upper.str.startswith(("RPS", "RPL"))
    adata.var["hb"] = upper.str.match(r"^HB[ABDEGQMZ]\d*$")
    sc.pp.calculate_qc_metrics(
        adata,
        qc_vars=["mt", "ribo", "hb"],
        percent_top=None,
        log1p=False,
        inplace=True,
    )


def flag_library_qc(adata: ad.AnnData) -> None:
    counts_threshold = float(adata.obs["total_counts"].quantile(DOUBLET_QUANTILE))
    genes_threshold = float(
        adata.obs["n_genes_by_counts"].quantile(DOUBLET_QUANTILE)
    )
    high_counts = adata.obs["total_counts"].gt(counts_threshold)
    high_genes = adata.obs["n_genes_by_counts"].gt(genes_threshold)
    adata.obs["doublet_proxy"] = high_counts & high_genes
    adata.obs["doublet_proxy_rule"] = DOUBLET_PROXY_LABEL
    adata.obs["doublet_proxy_count_threshold"] = counts_threshold
    adata.obs["doublet_proxy_gene_threshold"] = genes_threshold

    low_genes = adata.obs["n_genes_by_counts"].lt(MIN_GENES)
    low_counts = adata.obs["total_counts"].lt(MIN_COUNTS)
    high_mt = adata.obs["pct_counts_mt"].ge(MAX_MT_PCT)
    reasons: list[str] = []
    for lgene, lcount, lmt, ldoublet in zip(
        low_genes,
        low_counts,
        high_mt,
        adata.obs["doublet_proxy"],
        strict=True,
    ):
        current: list[str] = []
        if bool(lgene):
            current.append("low_genes")
        if bool(lcount):
            current.append("low_counts")
        if bool(lmt):
            current.append("high_mitochondrial")
        if bool(ldoublet):
            current.append("doublet_proxy")
        reasons.append(";".join(current))
    adata.obs["qc_filter_reason"] = reasons
    adata.obs["qc_pass"] = adata.obs["qc_filter_reason"].eq("")


def library_qc_summary(
    adata: ad.AnnData,
    audit: dict[str, object],
) -> dict[str, object]:
    pass_mask = adata.obs["qc_pass"]
    retention = float(pass_mask.mean())
    status = "pass"
    if int(pass_mask.sum()) < 100 or retention < 0.40:
        status = "fail"
    elif retention < 0.70 or float(adata.obs["pct_counts_mt"].median()) >= MAX_MT_PCT:
        status = "review"
    return {
        **audit,
        "raw_cells": int(adata.n_obs),
        "median_counts_raw": round(float(adata.obs["total_counts"].median()), 6),
        "median_genes_raw": round(float(adata.obs["n_genes_by_counts"].median()), 6),
        "median_pct_mt_raw": round(float(adata.obs["pct_counts_mt"].median()), 6),
        "pct_mt_p95": round(float(adata.obs["pct_counts_mt"].quantile(0.95)), 6),
        "low_gene_cells": int(adata.obs["n_genes_by_counts"].lt(MIN_GENES).sum()),
        "low_count_cells": int(adata.obs["total_counts"].lt(MIN_COUNTS).sum()),
        "high_mitochondrial_cells": int(
            adata.obs["pct_counts_mt"].ge(MAX_MT_PCT).sum()
        ),
        "doublet_proxy_cells": int(adata.obs["doublet_proxy"].sum()),
        "doublet_proxy_fraction": round(
            float(adata.obs["doublet_proxy"].mean()), 8
        ),
        "qc_pass_cells": int(pass_mask.sum()),
        "retention_fraction": round(retention, 8),
        "doublet_rule": DOUBLET_PROXY_LABEL,
        "scrublet_executed": False,
        "qc_status": status,
    }


def qc_distribution(adata: ad.AnnData) -> pd.DataFrame:
    return pd.DataFrame(
        {
            "stratum_id": adata.obs["dataset_stratum"].astype(str),
            "accession": adata.obs["accession"].astype(str),
            "library_id": adata.obs["library_id"].astype(str),
            "gsm": adata.obs["gsm"].astype(str),
            "donor_id": adata.obs["donor_id"].astype(str),
            "tissue": adata.obs["tissue"].astype(str),
            "group": adata.obs["group"].astype(str),
            "total_counts": adata.obs["total_counts"].astype(float),
            "n_genes_by_counts": adata.obs["n_genes_by_counts"].astype(float),
            "pct_counts_mt": adata.obs["pct_counts_mt"].astype(float),
            "qc_pass": adata.obs["qc_pass"].astype(bool),
            "doublet_proxy": adata.obs["doublet_proxy"].astype(bool),
        }
    )


def annotation_scores(
    adata: ad.AnnData,
    panels: dict[str, list[str]],
    cluster_key: str,
) -> pd.DataFrame:
    clusters = list(adata.obs[cluster_key].cat.categories)
    rows: list[dict[str, object]] = []
    for cluster in clusters:
        mask = adata.obs[cluster_key].eq(cluster).to_numpy()
        row: dict[str, object] = {"cluster": str(cluster)}
        for label, markers in panels.items():
            present = [gene for gene in markers if gene in adata.var_names]
            row[f"available_{label}"] = len(present)
            if present:
                values = adata[mask, present].X.mean(axis=0)
                if sparse.issparse(values):
                    values = values.A1
                row[f"score_{label}"] = float(np.asarray(values).ravel().mean())
            else:
                row[f"score_{label}"] = np.nan
        rows.append(row)
    result = pd.DataFrame(rows)
    score_columns = [column for column in result if column.startswith("score_")]
    for column in score_columns:
        values = result[column].astype(float)
        mean = float(values.mean())
        std = float(values.std(ddof=0))
        result[f"z_{column.removeprefix('score_')}"] = (
            (values - mean) / std if std > 0 else 0.0
        )
    return result


def collect_cluster_markers(
    adata: ad.AnnData,
    cluster_key: str,
    top_n: int = 100,
) -> pd.DataFrame:
    clusters = list(adata.obs[cluster_key].cat.categories)
    frames: list[pd.DataFrame] = []
    for cluster in clusters:
        frame = sc.get.rank_genes_groups_df(adata, group=cluster)
        frame = frame.rename(
            columns={
                "group": "cluster",
                "names": "gene",
                "logfoldchanges": "log2fc",
                "pvals_adj": "fdr",
            }
        )
        if "cluster" in frame.columns:
            frame["cluster"] = str(cluster)
        else:
            frame.insert(0, "cluster", str(cluster))
        frame["rank"] = np.arange(1, len(frame) + 1)
        frame["significant"] = (
            frame["fdr"].lt(0.05) & frame["log2fc"].gt(0.25)
        )
        frames.append(frame.head(top_n))
    output = pd.concat(frames, ignore_index=True)
    keep = [
        "cluster",
        "rank",
        "gene",
        "log2fc",
        "pvals",
        "fdr",
        "pct_nz_group",
        "pct_nz_reference",
        "significant",
    ]
    keep = [column for column in keep if column in output.columns]
    return output.loc[:, keep]


def annotate_clusters(
    marker_table: pd.DataFrame,
    score_table: pd.DataFrame,
    panels: dict[str, list[str]],
) -> pd.DataFrame:
    score_columns = [column for column in score_table if column.startswith("score_")]
    labels = [column.removeprefix("score_") for column in score_columns]
    rows: list[dict[str, object]] = []
    for _, score_row in score_table.iterrows():
        cluster = str(score_row["cluster"])
        ranked = sorted(
            (
                (label, float(score_row[f"score_{label}"]))
                for label in labels
                if np.isfinite(float(score_row[f"score_{label}"]))
            ),
            key=lambda item: item[1],
            reverse=True,
        )
        if not ranked:
            top_label, top_score = "Unassigned", np.nan
            second_label, second_score = "", np.nan
        else:
            top_label, top_score = ranked[0]
            second_label, second_score = ranked[1] if len(ranked) > 1 else ("", np.nan)

        top_z = (
            float(score_row[f"z_{top_label}"])
            if top_label and f"z_{top_label}" in score_row
            else np.nan
        )
        top_markers = set(panels.get(top_label, []))
        cluster_markers = marker_table.loc[marker_table["cluster"].eq(cluster)].head(50)
        marker_overlap = int(
            cluster_markers["gene"].astype(str).isin(top_markers).sum()
        )
        score_margin = (
            float(top_score - second_score)
            if np.isfinite(top_score) and np.isfinite(second_score)
            else np.nan
        )

        if not np.isfinite(top_z) or top_z < 0.05:
            status = "ambiguous"
        elif marker_overlap >= 2:
            status = "marker_supported"
        elif score_margin >= 0.10:
            status = "provisional_score"
        else:
            status = "ambiguous"

        assigned = top_label if status != "ambiguous" else "Unassigned"
        row: dict[str, object] = {
            "cluster": cluster,
            "assigned_cell_type": assigned,
            "top_scoring_panel": top_label,
            "top_panel_score": top_score,
            "second_panel": second_label,
            "second_panel_score": second_score,
            "top_panel_z": top_z,
            "score_margin": score_margin,
            "top_panel_markers_in_cluster_top50": marker_overlap,
            "annotation_confidence": status,
        }
        for column in score_table.columns:
            if column.startswith(("score_", "z_", "available_")):
                row[column] = score_row[column]
        rows.append(row)
    return pd.DataFrame(rows)


def plot_qc(distributions: pd.DataFrame, path: Path) -> None:
    frame = distributions.copy()
    frame["qc_label"] = (
        frame["gsm"].str.removeprefix("GSM")
        + " "
        + frame["donor_id"]
        + " "
        + frame["tissue"].str[:3]
    )
    frame["stratum_group"] = frame["stratum_id"] + " | " + frame["group"]
    order = (
        frame.groupby("qc_label", observed=True)["stratum_id"]
        .first()
        .sort_values()
        .index.tolist()
    )
    palette = {
        "Control": "#3B6FB6",
        "RPL": "#C44E52",
        "GDM": "#C44E52",
    }
    figure, axes = plt.subplots(1, 3, figsize=(18, 7.2), constrained_layout=True)
    metrics = (
        ("total_counts", "Total counts", True),
        ("n_genes_by_counts", "Detected genes", True),
        ("pct_counts_mt", "Mitochondrial counts (%)", False),
    )
    for axis, (metric, title, log_scale) in zip(axes, metrics, strict=True):
        sns.boxplot(
            data=frame,
            x="qc_label",
            y=metric,
            hue="group",
            order=order,
            hue_order=["Control", "RPL", "GDM"],
            palette=palette,
            showfliers=False,
            linewidth=0.7,
            ax=axis,
        )
        if log_scale:
            axis.set_yscale("log")
        axis.axhline(
            MIN_GENES if metric == "n_genes_by_counts" else MIN_COUNTS if metric == "total_counts" else MAX_MT_PCT,
            color="#333333",
            linestyle="--",
            linewidth=1,
        )
        axis.set_title(title, fontsize=12, fontweight="bold")
        axis.set_xlabel("")
        axis.tick_params(axis="x", rotation=75, labelsize=8)
        axis.grid(axis="y", alpha=0.2)
        axis.legend_.remove() if axis.legend_ is not None else None
    handles, labels = axes[0].get_legend_handles_labels()
    figure.legend(
        handles,
        labels,
        title="Group",
        loc="upper center",
        ncol=3,
        frameon=False,
        bbox_to_anchor=(0.5, 1.14),
    )
    figure.suptitle(
        "Week 13 single-cell pre-QC distributions by library",
        fontsize=15,
        fontweight="bold",
        y=1.22,
    )
    figure.savefig(path, dpi=250, bbox_inches="tight", metadata={"Software": None})
    plt.close(figure)


def plot_umap(
    adata: ad.AnnData,
    stratum: Stratum,
    path: Path,
) -> None:
    figure, axes = plt.subplots(2, 2, figsize=(16, 13), constrained_layout=True)
    panels = (
        (f"leiden_{PRIMARY_RESOLUTION}", "Leiden 0.6", "on data"),
        ("cell_type_initial", "Initial broad annotation", "on data"),
        ("group", "Condition", "upper right"),
        ("library_id", "Library", None),
    )
    for axis, (key, title, legend_loc) in zip(axes.ravel(), panels, strict=True):
        sc.pl.umap(
            adata,
            color=key,
            ax=axis,
            show=False,
            frameon=False,
            size=4,
            alpha=0.75,
            legend_loc=legend_loc,
            title=title,
            palette=None,
        )
        axis.set_title(title, fontsize=12, fontweight="bold")
    figure.suptitle(
        f"{stratum.stratum_label}: QC-passed cells",
        fontsize=15,
        fontweight="bold",
    )
    figure.savefig(path, dpi=250, bbox_inches="tight", metadata={"Software": None})
    plt.close(figure)


def plot_marker_heatmap(
    adata: ad.AnnData,
    panels: dict[str, list[str]],
    stratum: Stratum,
    path: Path,
) -> None:
    labels = list(adata.obs["cell_type_initial"].cat.categories)
    marker_order: list[str] = []
    for label in labels:
        if label == "Unassigned":
            continue
        for gene in panels.get(label, [])[:4]:
            if gene in adata.var_names and gene not in marker_order:
                marker_order.append(gene)
    if not marker_order:
        raise RuntimeError(f"{stratum.stratum_id}: no available canonical markers")

    group_values: list[np.ndarray] = []
    for label in labels:
        mask = adata.obs["cell_type_initial"].eq(label).to_numpy()
        values = adata[mask, marker_order].X.mean(axis=0)
        if sparse.issparse(values):
            values = values.A1
        group_values.append(np.asarray(values).ravel())
    matrix = np.vstack(group_values)
    means = matrix.mean(axis=0, keepdims=True)
    standard_deviations = matrix.std(axis=0, keepdims=True)
    standard_deviations[standard_deviations == 0] = 1.0
    matrix = (matrix - means) / standard_deviations

    width = max(12, len(marker_order) * 0.36)
    height = max(5.5, len(labels) * 0.38)
    figure, axis = plt.subplots(figsize=(width, height), constrained_layout=True)
    sns.heatmap(
        matrix,
        cmap="RdBu_r",
        center=0,
        vmin=-2,
        vmax=2,
        xticklabels=marker_order,
        yticklabels=labels,
        linewidths=0.2,
        linecolor="white",
        cbar_kws={"label": "Cluster-mean z-score"},
        ax=axis,
    )
    axis.set_xlabel("Canonical markers")
    axis.set_ylabel("Initial broad annotation")
    axis.set_title(
        f"{stratum.stratum_label}: canonical marker cross-check",
        fontsize=13,
        fontweight="bold",
    )
    axis.tick_params(axis="x", rotation=90, labelsize=8)
    axis.tick_params(axis="y", labelsize=8)
    figure.savefig(path, dpi=250, bbox_inches="tight", metadata={"Software": None})
    plt.close(figure)


def analyze_stratum(
    stratum: Stratum,
    samples: pd.DataFrame,
    downloads: pd.DataFrame,
) -> tuple[
    ad.AnnData,
    pd.DataFrame,
    pd.DataFrame,
    pd.DataFrame,
    pd.DataFrame,
    pd.DataFrame,
    pd.DataFrame,
]:
    selected_samples = samples.loc[
        samples["accession"].eq(stratum.accession)
        & samples["tissue"].eq(stratum.tissue)
    ].copy()
    if selected_samples.empty:
        raise RuntimeError(f"{stratum.stratum_id}: no samples selected")

    library_metrics: list[dict[str, object]] = []
    input_audits: list[dict[str, object]] = []
    distributions: list[pd.DataFrame] = []
    passing: list[ad.AnnData] = []
    for sample_tuple in selected_samples.itertuples(index=False):
        sample = pd.Series(sample_tuple._asdict())
        adata, input_audit = load_library(sample, downloads, stratum)
        add_qc_metrics(adata)
        flag_library_qc(adata)
        library_metrics.append(library_qc_summary(adata, input_audit))
        input_audits.append(input_audit)
        distributions.append(qc_distribution(adata))
        passing.append(adata[adata.obs["qc_pass"].to_numpy()].copy())
        del adata
        gc.collect()

    library_qc = pd.DataFrame(library_metrics)
    if library_qc["qc_status"].eq("fail").any():
        failed = library_qc.loc[
            library_qc["qc_status"].eq("fail"), "library_id"
        ].tolist()
        raise RuntimeError(f"{stratum.stratum_id}: failed library QC: {failed}")
    print(
        f"[{stratum.stratum_id}] libraries={len(library_qc)} "
        f"raw_cells={int(library_qc['raw_cells'].sum())} "
        f"qc_pass_cells={int(library_qc['qc_pass_cells'].sum())}"
    )

    combined = ad.concat(
        passing,
        axis=0,
        join="outer",
        merge="same",
        index_unique=None,
        fill_value=0,
    )
    del passing
    gc.collect()
    if combined.n_obs < 500:
        raise RuntimeError(
            f"{stratum.stratum_id}: only {combined.n_obs} QC-passed cells"
        )
    combined.X = combined.X.tocsr()
    combined.var_names_make_unique()
    raw_genes = int(combined.n_vars)
    sc.pp.filter_genes(combined, min_cells=3)
    retained_genes = int(combined.n_vars)
    if retained_genes < 200:
        raise RuntimeError(f"{stratum.stratum_id}: only {retained_genes} retained genes")

    print(
        f"[{stratum.stratum_id}] retained genes={retained_genes}; "
        "normalizing and selecting HVGs"
    )
    sc.pp.normalize_total(combined, target_sum=10_000)
    sc.pp.log1p(combined)
    n_hvg = min(2_000, max(200, combined.n_vars // 4))
    sc.pp.highly_variable_genes(
        combined,
        n_top_genes=n_hvg,
        flavor="seurat",
        batch_key="library_id",
    )
    highly_variable_count = int(combined.var["highly_variable"].sum())
    if highly_variable_count < 200:
        raise RuntimeError(
            f"{stratum.stratum_id}: only {highly_variable_count} highly variable genes"
        )
    panels = MARKER_PANELS[stratum.context]
    canonical_genes = {
        gene for panel_markers in panels.values() for gene in panel_markers
    }
    combined.var["marker_ranking"] = (
        combined.var["highly_variable"].to_numpy()
        | combined.var_names.isin(canonical_genes)
    )

    pca_input = combined[:, combined.var["highly_variable"]].copy()
    sc.pp.scale(pca_input, max_value=10)
    n_comps = min(50, pca_input.n_obs - 1, pca_input.n_vars - 1)
    if n_comps < 15:
        raise RuntimeError(f"{stratum.stratum_id}: too few PCs ({n_comps})")
    sc.pp.pca(
        pca_input,
        n_comps=n_comps,
        svd_solver="arpack",
        random_state=SEED,
    )
    combined.obsm["X_pca"] = pca_input.obsm["X_pca"].copy()
    combined.uns["pca"] = dict(pca_input.uns["pca"])
    del pca_input
    gc.collect()

    print(f"[{stratum.stratum_id}] PCA complete with {n_comps} components")
    n_pcs = min(30, n_comps)
    sc.pp.neighbors(
        combined,
        n_neighbors=15,
        n_pcs=n_pcs,
        use_rep="X_pca",
        random_state=SEED,
    )
    for resolution in RESOLUTIONS:
        key = f"leiden_{resolution:.1f}"
        sc.tl.leiden(
            combined,
            resolution=resolution,
            key_added=key,
            random_state=SEED,
            flavor="igraph",
            n_iterations=2,
            directed=False,
        )
    print(f"[{stratum.stratum_id}] Leiden complete")
    sc.tl.umap(combined, min_dist=0.3, random_state=SEED)
    print(f"[{stratum.stratum_id}] UMAP complete; ranking cluster markers")

    primary_key = f"leiden_{PRIMARY_RESOLUTION:.1f}"
    sc.tl.rank_genes_groups(
        combined,
        groupby=primary_key,
        method="wilcoxon",
        mask_var="marker_ranking",
        use_raw=False,
        pts=True,
    )
    markers = collect_cluster_markers(combined, primary_key, top_n=100)
    scores = annotation_scores(combined, panels, primary_key)
    annotations = annotate_clusters(markers, scores, panels)
    print(f"[{stratum.stratum_id}] initial annotation complete")
    annotations.insert(0, "stratum_id", stratum.stratum_id)
    annotations.insert(1, "accession", stratum.accession)
    annotations.insert(2, "tissue", stratum.tissue)
    annotation_map = annotations.set_index("cluster")["assigned_cell_type"].to_dict()
    combined.obs["cell_type_initial"] = (
        combined.obs[primary_key].astype(str).map(annotation_map).astype(str)
    )
    combined.obs["cell_type_initial"] = pd.Categorical(
        combined.obs["cell_type_initial"],
        categories=sorted(combined.obs["cell_type_initial"].unique()),
    )
    status_map = annotations.set_index("cluster")["annotation_confidence"].to_dict()
    combined.obs["annotation_confidence"] = (
        combined.obs[primary_key].astype(str).map(status_map).astype(str)
    )
    markers.insert(0, "stratum_id", stratum.stratum_id)
    markers.insert(1, "accession", stratum.accession)
    markers.insert(2, "tissue", stratum.tissue)
    markers["assigned_cell_type"] = markers["cluster"].astype(str).map(annotation_map)

    summary = {
        "stratum_id": stratum.stratum_id,
        "stratum_label": stratum.stratum_label,
        "accession": stratum.accession,
        "tissue": stratum.tissue,
        "libraries": int(len(library_qc)),
        "donors": int(combined.obs["donor_id"].nunique()),
        "groups": ";".join(sorted(combined.obs["group"].astype(str).unique())),
        "raw_cells": int(library_qc["raw_cells"].sum()),
        "qc_pass_cells": int(combined.n_obs),
        "retention_fraction": round(
            float(combined.n_obs / library_qc["raw_cells"].sum()), 8
        ),
        "doublet_proxy_cells": int(library_qc["doublet_proxy_cells"].sum()),
        "genes_before_min_cell_filter": raw_genes,
        "genes_after_min_cell_filter": retained_genes,
        "highly_variable_genes": highly_variable_count,
        "pca_components": n_comps,
        "neighbors": 15,
        "neighbor_pcs": n_pcs,
        "primary_resolution": PRIMARY_RESOLUTION,
        "primary_clusters": int(combined.obs[primary_key].nunique()),
        "initial_cell_types": int(combined.obs["cell_type_initial"].nunique()),
        "ambiguous_clusters": int(
            annotations["annotation_confidence"].eq("ambiguous").sum()
        ),
        "doublet_method": "conservative high-UMI/high-gene quantile proxy",
        "pseudobulk_executed": False,
        "composition_inference_executed": False,
    }

    celltype_counts = (
        combined.obs.groupby(
            [
                "accession",
                "library_id",
                "donor_id",
                "group",
                "tissue",
                "cell_type_initial",
            ],
            observed=True,
        )
        .size()
        .rename("cell_count")
        .reset_index()
    )
    all_library_celltypes = pd.MultiIndex.from_product(
        [
            selected_samples["accession"].astype(str).unique(),
            selected_samples["library_id"].astype(str),
            sorted(combined.obs["cell_type_initial"].astype(str).unique()),
        ],
        names=["accession", "library_id", "cell_type_initial"],
    ).to_frame(index=False)
    library_lookup = selected_samples.set_index("library_id")[
        ["donor_id", "group", "tissue"]
    ]
    all_library_celltypes = all_library_celltypes.join(
        library_lookup, on="library_id", how="left"
    )
    all_library_celltypes = all_library_celltypes.merge(
        celltype_counts,
        on=[
            "accession",
            "library_id",
            "donor_id",
            "group",
            "tissue",
            "cell_type_initial",
        ],
        how="left",
    )
    all_library_celltypes["cell_count"] = (
        all_library_celltypes["cell_count"].fillna(0).astype(int)
    )
    all_library_celltypes.insert(0, "stratum_id", stratum.stratum_id)

    umap_path = FIGURE_ROOT / f"week13_singlecell_{stratum.stratum_id}_umap.png"
    heatmap_path = (
        FIGURE_ROOT / f"week13_singlecell_{stratum.stratum_id}_marker_heatmap.png"
    )
    plot_umap(combined, stratum, umap_path)
    plot_marker_heatmap(combined, panels, stratum, heatmap_path)

    return (
        combined,
        pd.DataFrame([summary]),
        library_qc,
        pd.DataFrame(input_audits),
        markers,
        annotations,
        all_library_celltypes,
        pd.concat(distributions, ignore_index=True),
    )


def donor_summary(library_qc: pd.DataFrame) -> pd.DataFrame:
    grouped = (
        library_qc.groupby(
            ["stratum_id", "accession", "donor_id", "tissue", "group"],
            observed=True,
        )
        .agg(
            libraries=("library_id", "nunique"),
            raw_cells=("raw_cells", "sum"),
            qc_pass_cells=("qc_pass_cells", "sum"),
            doublet_proxy_cells=("doublet_proxy_cells", "sum"),
            median_counts_raw=("median_counts_raw", "median"),
            median_genes_raw=("median_genes_raw", "median"),
            median_pct_mt_raw=("median_pct_mt_raw", "median"),
        )
        .reset_index()
    )
    grouped["retention_fraction"] = (
        grouped["qc_pass_cells"] / grouped["raw_cells"]
    ).round(8)
    return grouped


def input_validation_rows(
    samples: pd.DataFrame,
    downloads: pd.DataFrame,
    download_manifest: pd.DataFrame,
    download_audit: pd.DataFrame,
    input_audits: pd.DataFrame,
) -> list[dict[str, object]]:
    rpl = samples.loc[samples["accession"].eq("GSE214607")]
    gdm = samples.loc[samples["accession"].eq("GSE173193")]
    checks = [
        (
            "sample_map_libraries",
            len(samples),
            20,
        ),
        (
            "download_rows",
            len(downloads),
            60,
        ),
        (
            "download_manifest_rows",
            len(download_manifest),
            60,
        ),
        (
            "download_manifest_paths_match_pending",
            int(
                set(download_manifest["relative_path"].astype(str))
                == set(downloads["relative_path"].astype(str))
            ),
            1,
        ),
        (
            "download_audit_rows",
            len(download_audit),
            60,
        ),
        (
            "download_failures",
            int(download_audit["download_status"].astype(str).str.startswith("failed:").sum()),
            0,
        ),
        (
            "rpl_libraries",
            len(rpl),
            16,
        ),
        (
            "rpl_decidua_libraries",
            int(rpl["tissue"].eq("decidua").sum()),
            8,
        ),
        (
            "rpl_villi_libraries",
            int(rpl["tissue"].eq("villi").sum()),
            8,
        ),
        (
            "rpl_control_donors",
            rpl.loc[rpl["group"].eq("Control"), "donor_id"].nunique(),
            3,
        ),
        (
            "rpl_case_donors",
            rpl.loc[rpl["group"].eq("RPL"), "donor_id"].nunique(),
            3,
        ),
        (
            "gdm_libraries",
            len(gdm),
            4,
        ),
        (
            "gdm_gsm_selection_matches_sap",
            int(set(gdm["gsm"].astype(str)) == GDM_GSMS),
            1,
        ),
        (
            "gdm_control_donors",
            gdm.loc[gdm["group"].eq("Control"), "donor_id"].nunique(),
            2,
        ),
        (
            "gdm_case_donors",
            gdm.loc[gdm["group"].eq("GDM"), "donor_id"].nunique(),
            2,
        ),
        (
            "gdm_non_sap_gsm_rows",
            int((~gdm["gsm"].astype(str).isin(GDM_GSMS)).sum()),
            0,
        ),
        (
            "matrix_inputs_validated",
            int(input_audits["gsm"].nunique()),
            20,
        ),
        (
            "matrix_nonzero_values_min",
            int(input_audits["nonzero_values"].min() > 0),
            1,
        ),
    ]
    rows = [
        {
            "check": name,
            "observed": observed,
            "expected": expected,
            "status": "pass" if observed == expected else "fail",
        }
        for name, observed, expected in checks
    ]
    for gsm, expected_group in GDM_GROUPS.items():
        rows.append(
            {
                "check": f"gdm_group_{gsm}",
                "observed": str(gdm.loc[gdm["gsm"].eq(gsm), "group"].iloc[0]),
                "expected": expected_group,
                "status": (
                    "pass"
                    if gdm.loc[gdm["gsm"].eq(gsm), "group"].iloc[0] == expected_group
                    else "fail"
                ),
            }
        )
    return rows


def output_validation_rows(
    strata: pd.DataFrame,
    library_qc: pd.DataFrame,
    annotations: pd.DataFrame,
    markers: pd.DataFrame,
    figure_paths: list[Path],
) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    rows.append(
        {
            "check": "strata_completed",
            "observed": len(strata),
            "expected": 3,
            "status": "pass" if len(strata) == 3 else "fail",
        }
    )
    rows.append(
        {
            "check": "library_qc_failures",
            "observed": int(library_qc["qc_status"].eq("fail").sum()),
            "expected": 0,
            "status": (
                "pass" if int(library_qc["qc_status"].eq("fail").sum()) == 0 else "fail"
            ),
        }
    )
    rows.append(
        {
            "check": "annotation_clusters",
            "observed": len(annotations),
            "expected": int(annotations.groupby("stratum_id").size().sum()),
            "status": "pass" if len(annotations) > 0 else "fail",
        }
    )
    rows.append(
        {
            "check": "cluster_marker_rows",
            "observed": len(markers),
            "expected": int(strata["primary_clusters"].sum()) * 100,
            "status": (
                "pass"
                if len(markers) == int(strata["primary_clusters"].sum()) * 100
                else "fail"
            ),
        }
    )
    for stratum_row in strata.itertuples(index=False):
        rows.append(
            {
                "check": f"{stratum_row.stratum_id}_primary_clusters_min",
                "observed": int(stratum_row.primary_clusters),
                "expected": ">=2",
                "status": "pass" if int(stratum_row.primary_clusters) >= 2 else "fail",
            }
        )
        rows.append(
            {
                "check": f"{stratum_row.stratum_id}_ambiguous_clusters",
                "observed": int(stratum_row.ambiguous_clusters),
                "expected": "reported",
                "status": "pass",
            }
        )
    for figure_path in figure_paths:
        rows.append(
            {
                "check": f"figure_nonzero_{figure_path.name}",
                "observed": figure_path.stat().st_size if figure_path.exists() else 0,
                "expected": ">0",
                "status": (
                    "pass"
                    if figure_path.exists() and figure_path.stat().st_size > 0
                    else "fail"
                ),
            }
        )
    rows.extend(
        [
            {
                "check": "pseudobulk_executed",
                "observed": False,
                "expected": False,
                "status": "pass",
            },
            {
                "check": "composition_inference_executed",
                "observed": False,
                "expected": False,
                "status": "pass",
            },
            {
                "check": "cross_disease_integration_executed",
                "observed": False,
                "expected": False,
                "status": "pass",
            },
            {
                "check": "candidate_guided_cell_filtering",
                "observed": False,
                "expected": False,
                "status": "pass",
            },
            {
                "check": "scrublet_executed",
                "observed": False,
                "expected": False,
                "status": "pass",
            },
            {
                "check": "M3_status",
                "observed": "not_met",
                "expected": "not_met",
                "status": "pass",
            },
        ]
    )
    return rows


def write_run_manifest(
    paths: list[tuple[Path, str]],
    settings: dict[str, object],
) -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    for path, role in paths:
        if not path.exists():
            raise FileNotFoundError(f"Cannot manifest missing output: {path}")
        rows.append(
            {
                "path": path.relative_to(PROJECT_ROOT).as_posix(),
                "artifact_role": role,
                "bytes": path.stat().st_size,
                "sha256": sha256_file(path),
            }
        )
    manifest = pd.DataFrame(rows).sort_values("path")
    settings_path = LOG_ROOT / "week13_analysis_settings.json"
    settings_path.write_text(
        json.dumps(settings, ensure_ascii=False, indent=2, default=str),
        encoding="utf-8",
    )
    return manifest


def main() -> int:
    start = time.time()
    ensure_directories()
    sc.settings.verbosity = 1
    sc.settings.n_jobs = 1
    np.random.seed(SEED)
    random.seed(SEED)
    sns.set_theme(style="whitegrid", context="paper")

    if not SAMPLE_MAP_PATH.exists():
        raise FileNotFoundError(SAMPLE_MAP_PATH)
    if not DOWNLOAD_PENDING_PATH.exists():
        raise FileNotFoundError(DOWNLOAD_PENDING_PATH)
    if not DOWNLOAD_MANIFEST_PATH.exists():
        raise FileNotFoundError(
            f"{DOWNLOAD_MANIFEST_PATH} is missing; complete the Week 13 download first"
        )
    if not DOWNLOAD_AUDIT_PATH.exists():
        raise FileNotFoundError(
            f"{DOWNLOAD_AUDIT_PATH} is missing; complete the Week 13 download first"
        )

    samples = read_csv(SAMPLE_MAP_PATH)
    downloads = read_csv(DOWNLOAD_PENDING_PATH)
    download_manifest = read_csv(DOWNLOAD_MANIFEST_PATH)
    download_audit = read_csv(DOWNLOAD_AUDIT_PATH)
    if samples["gsm"].duplicated().any():
        raise ValueError("Sample map contains duplicate GSMs")
    if len(samples) != 20:
        raise ValueError(f"Expected 20 selected libraries, found {len(samples)}")

    rpl_samples = samples.loc[samples["accession"].eq("GSE214607")]
    observed_rpl = set(zip(rpl_samples["donor_id"], rpl_samples["group"], strict=True))
    expected_rpl = set(RPL_DONORS.items())
    if observed_rpl != expected_rpl:
        raise ValueError(
            f"GSE214607 donor/group map differs from SAP: {sorted(observed_rpl)}"
        )
    gdm_selected = set(samples.loc[samples["accession"].eq("GSE173193"), "gsm"])
    if gdm_selected != GDM_GSMS:
        raise ValueError(f"Unexpected GSE173193 selection: {sorted(gdm_selected)}")
    if set(downloads.loc[downloads["accession"].eq("GSE173193"), "gsm"]) != GDM_GSMS:
        raise ValueError("GSE173193 downloads include a non-SAP GSM")

    strata_tables: list[pd.DataFrame] = []
    library_frames: list[pd.DataFrame] = []
    input_audit_frames: list[pd.DataFrame] = []
    marker_frames: list[pd.DataFrame] = []
    annotation_frames: list[pd.DataFrame] = []
    celltype_count_frames: list[pd.DataFrame] = []
    distribution_frames: list[pd.DataFrame] = []

    for stratum in STRATA:
        print(f"[{stratum.stratum_id}] loading and QC")
        (
            adata,
            stratum_table,
            library_qc,
            input_audits,
            markers,
            annotations,
            celltype_counts,
            distributions,
        ) = analyze_stratum(stratum, samples, downloads)
        strata_tables.append(stratum_table)
        library_frames.append(library_qc)
        input_audit_frames.append(input_audits)
        marker_frames.append(markers)
        annotation_frames.append(annotations)
        celltype_count_frames.append(celltype_counts)
        distribution_frames.append(distributions)
        print(
            f"[{stratum.stratum_id}] {adata.n_obs} cells, "
            f"{stratum_table.iloc[0]['primary_clusters']} clusters, "
            f"{stratum_table.iloc[0]['initial_cell_types']} initial cell types"
        )
        del adata
        gc.collect()

    strata = pd.concat(strata_tables, ignore_index=True)
    library_qc = pd.concat(library_frames, ignore_index=True).sort_values(
        ["stratum_id", "library_id"]
    )
    input_audits = pd.concat(input_audit_frames, ignore_index=True).sort_values(
        ["stratum_id", "library_id"]
    )
    markers = pd.concat(marker_frames, ignore_index=True).sort_values(
        ["stratum_id", "cluster", "rank"]
    )
    annotations = pd.concat(annotation_frames, ignore_index=True).sort_values(
        ["stratum_id", "cluster"]
    )
    celltype_counts = pd.concat(celltype_count_frames, ignore_index=True).sort_values(
        ["stratum_id", "library_id", "cell_type_initial"]
    )
    distributions = pd.concat(distribution_frames, ignore_index=True)
    donors = donor_summary(library_qc).sort_values(
        ["stratum_id", "group", "donor_id"]
    )

    table_paths = {
        "stratum": TABLE_ROOT / "week13_singlecell_stratum_summary.csv",
        "library": TABLE_ROOT / "week13_singlecell_library_qc.csv",
        "donor": TABLE_ROOT / "week13_singlecell_donor_qc.csv",
        "input_audit": TABLE_ROOT / "week13_singlecell_input_audit.csv",
        "markers": TABLE_ROOT / "week13_singlecell_cluster_markers.csv",
        "annotations": TABLE_ROOT / "week13_singlecell_cluster_annotation.csv",
        "counts": TABLE_ROOT / "week13_singlecell_celltype_counts_by_library.csv",
        "validation": TABLE_ROOT / "week13_singlecell_validation.csv",
        "run_manifest": TABLE_ROOT / "week13_singlecell_run_manifest.csv",
    }
    write_csv(table_paths["stratum"], strata)
    write_csv(table_paths["library"], library_qc)
    write_csv(table_paths["donor"], donors)
    write_csv(table_paths["input_audit"], input_audits)
    write_csv(table_paths["markers"], markers)
    write_csv(table_paths["annotations"], annotations)
    write_csv(table_paths["counts"], celltype_counts)

    qc_figure = FIGURE_ROOT / "week13_singlecell_qc_by_library.png"
    plot_qc(distributions, qc_figure)
    figure_paths = [qc_figure]
    for stratum in STRATA:
        figure_paths.extend(
            [
                FIGURE_ROOT / f"week13_singlecell_{stratum.stratum_id}_umap.png",
                FIGURE_ROOT
                / f"week13_singlecell_{stratum.stratum_id}_marker_heatmap.png",
            ]
        )

    validation_rows = input_validation_rows(
        samples,
        downloads,
        download_manifest,
        download_audit,
        input_audits,
    )
    validation_rows.extend(
        output_validation_rows(
            strata,
            library_qc,
            annotations,
            markers,
            figure_paths,
        )
    )
    validation = pd.DataFrame(validation_rows)
    write_csv(table_paths["validation"], validation)

    failure_count = int(validation["status"].eq("fail").sum())
    if failure_count:
        failed = validation.loc[validation["status"].eq("fail"), "check"].tolist()
        raise RuntimeError(f"Week 13 validation failed: {failed}")

    settings = {
        "task": "Week 13 single-cell QC and initial annotation",
        "analysis_scope": "QC and broad annotation only",
        "seed": SEED,
        "minimum_genes": MIN_GENES,
        "minimum_counts": MIN_COUNTS,
        "maximum_mitochondrial_pct": MAX_MT_PCT,
        "doublet_proxy_rule": DOUBLET_PROXY_LABEL,
        "doublet_proxy_quantile": DOUBLET_QUANTILE,
        "scrublet_executed": False,
        "normalization_target_sum": 10_000,
        "hvg_flavor": "seurat_batch_aware",
        "hvg_target": 2_000,
        "pca_components_max": 50,
        "neighbors": 15,
        "neighbor_pcs": 30,
        "resolutions": list(RESOLUTIONS),
        "primary_resolution": PRIMARY_RESOLUTION,
        "marker_method": "Wilcoxon rank-sum",
        "marker_ranking_scope": "highly variable genes plus curated canonical markers",
        "marker_top_n_per_cluster": 100,
        "annotation_method": "canonical marker panel score plus cluster-marker cross-check",
        "annotation_panels": MARKER_PANELS,
        "pseudobulk_executed": False,
        "composition_inference_executed": False,
        "cross_disease_integration_executed": False,
        "GDM_design": "2 Control + 2 GDM donor; exploratory only",
        "GDM_gsms": sorted(GDM_GSMS),
        "M3_status": "not_met",
        "software_versions": {
            "python": platform.python_version(),
            "scanpy": package_version("scanpy"),
            "anndata": package_version("anndata"),
            "numpy": package_version("numpy"),
            "pandas": package_version("pandas"),
            "scipy": package_version("scipy"),
            "matplotlib": package_version("matplotlib"),
            "seaborn": package_version("seaborn"),
            "scikit-learn": package_version("scikit-learn"),
            "umap-learn": package_version("umap-learn"),
            "pynndescent": package_version("pynndescent"),
            "igraph": package_version("igraph"),
            "leidenalg": package_version("leidenalg"),
            "scrublet": package_version("scrublet"),
            "harmonypy": package_version("harmonypy"),
        },
        "platform": platform.platform(),
    }
    manifest_inputs = [
        (table_paths["stratum"], "stratum_summary"),
        (table_paths["library"], "library_qc"),
        (table_paths["donor"], "donor_qc"),
        (table_paths["input_audit"], "input_audit"),
        (table_paths["markers"], "cluster_markers"),
        (table_paths["annotations"], "cluster_annotation"),
        (table_paths["counts"], "celltype_counts_not_composition_test"),
        (table_paths["validation"], "technical_validation"),
    ]
    manifest_inputs.extend((path, "figure") for path in figure_paths)
    manifest_inputs.extend(
        [
            (SAMPLE_MAP_PATH, "sample_map"),
            (DOWNLOAD_PENDING_PATH, "download_manifest"),
            (DOWNLOAD_MANIFEST_PATH, "download_manifest_final"),
            (DOWNLOAD_AUDIT_PATH, "download_audit"),
            (Path(__file__).resolve(), "analysis_script"),
        ]
    )
    manifest = write_run_manifest(manifest_inputs, settings)
    write_csv(table_paths["run_manifest"], manifest)

    elapsed = time.time() - start
    print(f"Week 13 complete: {len(strata)} strata, {len(library_qc)} libraries")
    print(f"QC-passed cells: {int(strata['qc_pass_cells'].sum())}")
    print(f"Validation failures: 0")
    print(f"Elapsed seconds: {elapsed:.1f}")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as error:
        print(f"ERROR: {error}", file=sys.stderr)
        raise
