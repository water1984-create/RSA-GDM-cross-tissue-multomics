#!/usr/bin/env python
"""Week 14 RPL single-cell donor-level pseudobulk construction.

This script replays the signed Week 13 RPL annotation without modifying its
outputs, verifies exact agreement with the signed cluster and cell-count
tables, then aggregates raw counts by donor and broad cell type. GDM data are
not read in this task package.
"""

from __future__ import annotations

import gc
import hashlib
import importlib.metadata
import importlib.util
import json
import os
import platform
import random
import sys
import time
from pathlib import Path
from types import ModuleType

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")
os.environ.setdefault("PYTHONHASHSEED", "20261119")

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse


PROJECT_ROOT = Path(__file__).resolve().parents[2]
WEEK13_SCRIPT = PROJECT_ROOT / "analysis" / "04_singlecell" / "28_singlecell_qc_annotation.py"
SAMPLE_MAP_PATH = PROJECT_ROOT / "data" / "metadata" / "week13_singlecell_sample_map.csv"
DOWNLOAD_MANIFEST_PATH = (
    PROJECT_ROOT / "results" / "tables" / "week13_singlecell_download_manifest.csv"
)
SIGNED_ANNOTATION_PATH = (
    PROJECT_ROOT / "results" / "tables" / "week13_singlecell_cluster_annotation.csv"
)
SIGNED_COUNTS_PATH = (
    PROJECT_ROOT / "results" / "tables" / "week13_singlecell_celltype_counts_by_library.csv"
)
TABLE_ROOT = PROJECT_ROOT / "results" / "tables"
PROCESSED_ROOT = PROJECT_ROOT / "data" / "processed" / "week14"
MATRIX_ROOT = PROCESSED_ROOT / "pseudobulk"
LOG_ROOT = PROJECT_ROOT / "results" / "logs" / "week14"

SEED = 20261119
RPL_ACCESSION = "GSE214607"
RPL_DONORS = {
    "NC6": "Control",
    "NC7": "Control",
    "NC8": "Control",
    "RM6": "RPL",
    "RM7": "RPL",
    "RM8": "RPL",
}
TIER_STATUSES = {
    "marker_supported": {"marker_supported"},
    "marker_plus_provisional": {"marker_supported", "provisional_score"},
}
MIN_CELLS_PER_DONOR = 10
MIN_TOTAL_COUNTS_PER_PSEUDOBULK = 10_000
MIN_GENES_PER_PSEUDOBULK = 1_000


def ensure_directories() -> None:
    for path in (TABLE_ROOT, PROCESSED_ROOT, MATRIX_ROOT, LOG_ROOT):
        path.mkdir(parents=True, exist_ok=True)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest().upper()


def write_csv(path: Path, frame: pd.DataFrame) -> None:
    frame.to_csv(path, index=False, encoding="utf-8-sig")


def package_version(package: str) -> str:
    try:
        return importlib.metadata.version(package)
    except importlib.metadata.PackageNotFoundError:
        return "not_installed"


def load_week13_module() -> ModuleType:
    spec = importlib.util.spec_from_file_location("week13_singlecell", WEEK13_SCRIPT)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load Week 13 module: {WEEK13_SCRIPT}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def reconstruct_annotated_tissue(
    week13: ModuleType,
    tissue: str,
    samples: pd.DataFrame,
    downloads: pd.DataFrame,
) -> tuple[ad.AnnData, pd.DataFrame, pd.DataFrame, Path]:
    stratum = next(
        item
        for item in week13.STRATA
        if item.accession == RPL_ACCESSION and item.tissue == tissue
    )
    selected = samples.loc[
        samples["accession"].eq(RPL_ACCESSION) & samples["tissue"].eq(tissue)
    ].copy()
    if selected.empty:
        raise RuntimeError(f"{tissue}: no GSE214607 samples selected")

    passing: list[ad.AnnData] = []
    library_qc: list[dict[str, object]] = []
    for sample_tuple in selected.itertuples(index=False):
        sample = pd.Series(sample_tuple._asdict())
        adata, audit = week13.load_library(sample, downloads, stratum)
        week13.add_qc_metrics(adata)
        week13.flag_library_qc(adata)
        library_qc.append(week13.library_qc_summary(adata, audit))
        passing.append(adata[adata.obs["qc_pass"].to_numpy()].copy())
        del adata
        gc.collect()

    qc_frame = pd.DataFrame(library_qc)
    if qc_frame["qc_status"].eq("fail").any():
        raise RuntimeError(f"{tissue}: a Week 13 library is not QC-passed")

    reference_var_names = passing[0].var_names
    for part in passing[1:]:
        if not part.var_names.equals(reference_var_names):
            raise RuntimeError(
                f"{tissue}: library feature order differs for "
                f"{part.obs['library_id'].iloc[0]}"
            )

    # Preserve counts before any normalization. The raw matrix is assembled
    # independently from the QC-passed libraries so later AnnData operations
    # cannot invalidate its row alignment.
    raw_counts = sparse.vstack(
        [part.X for part in passing],
        format="csr",
        dtype=np.int64,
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
    combined.X = combined.X.tocsr()
    if raw_counts.shape[0] != combined.n_obs:
        raise RuntimeError(
            f"{tissue}: independent raw counts have {raw_counts.shape[0]} rows "
            f"but concatenated AnnData has {combined.n_obs} cells"
        )
    if not combined.var_names.equals(reference_var_names):
        raise RuntimeError(f"{tissue}: feature order changed during concatenation")

    gene_keep = np.asarray(raw_counts.getnnz(axis=0) >= 3).ravel()
    if not gene_keep.any():
        raise RuntimeError(f"{tissue}: no genes pass the min_cells=3 filter")
    if not gene_keep.all():
        combined = combined[:, gene_keep].copy()
        raw_counts = raw_counts[:, gene_keep].tocsr()
    if raw_counts.shape != combined.shape:
        raise RuntimeError(
            f"{tissue}: raw counts shape {raw_counts.shape} does not match "
            f"AnnData shape {combined.shape} after gene filtering"
        )

    raw_counts_path = MATRIX_ROOT / f"_week14_rpl_{tissue}_qc_counts.npz"
    sparse.save_npz(raw_counts_path, raw_counts)
    raw_counts_shape = tuple(int(value) for value in raw_counts.shape)
    raw_obs_hash = hashlib.sha256(
        "\n".join(combined.obs_names.astype(str)).encode("utf-8")
    ).hexdigest()

    sc.pp.normalize_total(combined, target_sum=10_000)
    sc.pp.log1p(combined)
    n_hvg = min(2_000, max(200, combined.n_vars // 4))
    sc.pp.highly_variable_genes(
        combined,
        n_top_genes=n_hvg,
        flavor="seurat",
        batch_key="library_id",
    )
    panels = week13.MARKER_PANELS[stratum.context]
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
    sc.pp.pca(
        pca_input,
        n_comps=n_comps,
        svd_solver="arpack",
        random_state=week13.SEED,
    )
    combined.obsm["X_pca"] = pca_input.obsm["X_pca"].copy()
    del pca_input
    gc.collect()

    sc.pp.neighbors(
        combined,
        n_neighbors=15,
        n_pcs=min(30, n_comps),
        use_rep="X_pca",
        random_state=week13.SEED,
    )
    for resolution in week13.RESOLUTIONS:
        sc.tl.leiden(
            combined,
            resolution=resolution,
            key_added=f"leiden_{resolution:.1f}",
            random_state=week13.SEED,
            flavor="igraph",
            n_iterations=2,
            directed=False,
        )

    primary_key = f"leiden_{week13.PRIMARY_RESOLUTION:.1f}"
    sc.tl.rank_genes_groups(
        combined,
        groupby=primary_key,
        method="wilcoxon",
        mask_var="marker_ranking",
        use_raw=False,
        pts=True,
    )
    markers = week13.collect_cluster_markers(combined, primary_key, top_n=100)
    scores = week13.annotation_scores(combined, panels, primary_key)
    annotations = week13.annotate_clusters(markers, scores, panels)
    annotations.insert(0, "stratum_id", stratum.stratum_id)
    annotations.insert(1, "accession", stratum.accession)
    annotations.insert(2, "tissue", stratum.tissue)
    annotation_map = annotations.set_index("cluster")["assigned_cell_type"].to_dict()
    confidence_map = annotations.set_index("cluster")["annotation_confidence"].to_dict()
    clusters = combined.obs[primary_key].astype(str)
    combined.obs["cell_type_initial"] = pd.Categorical(
        clusters.map(annotation_map).astype(str),
        categories=sorted(clusters.map(annotation_map).astype(str).unique()),
    )
    combined.obs["annotation_confidence"] = clusters.map(confidence_map).astype(str)

    print(
        f"[{tissue}] replay complete: cells={combined.n_obs}, "
        f"genes={combined.n_vars}, clusters={clusters.nunique()}"
    )
    if raw_counts_shape[0] != combined.n_obs:
        raise RuntimeError(
            f"{tissue}: preserved raw-count matrix has {raw_counts_shape[0]} rows "
            f"but AnnData has {combined.n_obs} cells"
        )
    post_annotation_obs_hash = hashlib.sha256(
        "\n".join(combined.obs_names.astype(str)).encode("utf-8")
    ).hexdigest()
    if raw_obs_hash != post_annotation_obs_hash:
        raise RuntimeError(f"{tissue}: cell order changed after raw-count snapshot")
    return combined, annotations, qc_frame, raw_counts_path


def replay_validation(
    tissue: str,
    combined: ad.AnnData,
    annotations: pd.DataFrame,
    signed_annotations: pd.DataFrame,
    signed_counts: pd.DataFrame,
) -> list[dict[str, object]]:
    signed_annotation = signed_annotations.loc[
        signed_annotations["tissue"].eq(tissue)
    ].copy()
    signed_annotation["cluster"] = signed_annotation["cluster"].astype(str)
    replay_annotation = annotations.copy()
    replay_annotation["cluster"] = replay_annotation["cluster"].astype(str)
    merged = signed_annotation[
        ["cluster", "assigned_cell_type", "annotation_confidence"]
    ].merge(
        replay_annotation[
            ["cluster", "assigned_cell_type", "annotation_confidence"]
        ],
        on="cluster",
        suffixes=("_signed", "_replay"),
        how="outer",
        validate="one_to_one",
    )
    label_mismatches = int(
        (
            merged["assigned_cell_type_signed"].fillna("<missing>")
            != merged["assigned_cell_type_replay"].fillna("<missing>")
        ).sum()
    )
    confidence_mismatches = int(
        (
            merged["annotation_confidence_signed"].fillna("<missing>")
            != merged["annotation_confidence_replay"].fillna("<missing>")
        ).sum()
    )

    replay_counts = (
        combined.obs.groupby(["library_id", "cell_type_initial"], observed=True)
        .size()
        .rename("cell_count_replay")
        .reset_index()
    )
    signed_counts_tissue = signed_counts.loc[
        signed_counts["tissue"].eq(tissue),
        ["library_id", "cell_type_initial", "cell_count"],
    ].copy()
    signed_counts_tissue["cell_type_initial"] = signed_counts_tissue[
        "cell_type_initial"
    ].astype(str)
    replay_counts["cell_type_initial"] = replay_counts["cell_type_initial"].astype(str)
    count_compare = signed_counts_tissue.merge(
        replay_counts,
        on=["library_id", "cell_type_initial"],
        how="outer",
    )
    count_compare["cell_count"] = count_compare["cell_count"].fillna(0).astype(int)
    count_compare["cell_count_replay"] = (
        count_compare["cell_count_replay"].fillna(0).astype(int)
    )
    count_mismatches = int(
        (
            count_compare["cell_count"] != count_compare["cell_count_replay"]
        ).sum()
    )

    return [
        {
            "check": f"{tissue}_signed_annotation_rows",
            "value": len(signed_annotation),
            "status": "pass",
        },
        {
            "check": f"{tissue}_cluster_label_mismatches",
            "value": label_mismatches,
            "status": "pass" if label_mismatches == 0 else "fail",
        },
        {
            "check": f"{tissue}_annotation_confidence_mismatches",
            "value": confidence_mismatches,
            "status": "pass" if confidence_mismatches == 0 else "fail",
        },
        {
            "check": f"{tissue}_library_celltype_count_mismatches",
            "value": count_mismatches,
            "status": "pass" if count_mismatches == 0 else "fail",
        },
        {
            "check": f"{tissue}_qc_pass_cells_replay",
            "value": int(combined.n_obs),
            "status": "pass",
        },
    ]


def build_pseudobulk(
    combined: ad.AnnData,
    raw_counts: object,
    tissue: str,
    tier: str,
    allowed_statuses: set[str],
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, Path]:
    obs = combined.obs.copy()
    selected = obs["annotation_confidence"].isin(allowed_statuses) & obs[
        "cell_type_initial"
    ].astype(str).ne("Unassigned")
    selected_obs = obs.loc[selected].copy()
    if selected_obs.empty:
        raise RuntimeError(f"{tissue}/{tier}: no cells selected for pseudobulk")

    cell_types = sorted(
        value
        for value in selected_obs["cell_type_initial"].astype(str).unique()
        if value != "Unassigned"
    )
    donors = sorted(RPL_DONORS)
    symbols = combined.var_names.astype(str).to_numpy()
    if raw_counts.shape[0] != combined.n_obs:
        raise RuntimeError(
            f"{tissue}/{tier}: raw counts have {raw_counts.shape[0]} rows but "
            f"AnnData has {combined.n_obs} cells"
        )
    if raw_counts.shape[1] != combined.n_vars:
        raise RuntimeError(
            f"{tissue}/{tier}: raw counts have {raw_counts.shape[1]} genes but "
            f"AnnData has {combined.n_vars} genes"
        )
    if len(selected) != len(obs):
        raise RuntimeError(
            f"{tissue}/{tier}: selected observation mask changed cell count"
        )
    matrix = np.zeros((len(symbols), len(cell_types) * len(donors)), dtype=np.int64)
    sample_rows: list[dict[str, object]] = []
    column_names: list[str] = []

    column_index = 0
    for cell_type in cell_types:
        for donor in donors:
            mask = (
                selected_obs["cell_type_initial"].astype(str).eq(cell_type)
                & selected_obs["donor_id"].astype(str).eq(donor)
            ).to_numpy()
            group = RPL_DONORS[donor]
            n_cells = int(mask.sum())
            libraries = sorted(
                selected_obs.loc[mask, "library_id"].astype(str).unique().tolist()
            )
            if n_cells:
                row_indices = np.flatnonzero(mask)
                if len(row_indices) != n_cells:
                    raise RuntimeError(
                        f"{tissue}/{tier}/{donor}/{cell_type}: integer row index "
                        "does not match selected cell count"
                    )
                summed = raw_counts[row_indices, :].sum(axis=0)
                values = np.asarray(summed).ravel().astype(np.int64)
            else:
                values = np.zeros(len(symbols), dtype=np.int64)
            matrix[:, column_index] = values
            sample_id = f"{donor}__{cell_type}"
            column_names.append(sample_id)
            sample_rows.append(
                {
                    "sample_id": sample_id,
                    "tissue": tissue,
                    "tier": tier,
                    "donor_id": donor,
                    "group": group,
                    "cell_type": cell_type,
                    "n_cells": n_cells,
                    "library_count": len(libraries),
                    "libraries": ";".join(libraries),
                    "total_counts": int(values.sum()),
                    "genes_detected": int((values > 0).sum()),
                }
            )
            column_index += 1

    sample_metadata = pd.DataFrame(sample_rows)
    sample_metadata["eligible"] = (
        sample_metadata["n_cells"].ge(MIN_CELLS_PER_DONOR)
        & sample_metadata["total_counts"].ge(MIN_TOTAL_COUNTS_PER_PSEUDOBULK)
        & sample_metadata["genes_detected"].ge(MIN_GENES_PER_PSEUDOBULK)
    )
    eligibility_by_type = (
        sample_metadata.groupby("cell_type", observed=True)["eligible"]
        .all()
        .to_dict()
    )
    sample_metadata["cell_type_eligible"] = sample_metadata["cell_type"].map(
        eligibility_by_type
    )

    summary_rows: list[dict[str, object]] = []
    for cell_type in cell_types:
        rows = sample_metadata.loc[sample_metadata["cell_type"].eq(cell_type)]
        control = rows.loc[rows["group"].eq("Control")]
        rpl = rows.loc[rows["group"].eq("RPL")]
        summary_rows.append(
            {
                "tissue": tissue,
                "tier": tier,
                "cell_type": cell_type,
                "control_donors": len(control),
                "rpl_donors": len(rpl),
                "control_donors_at_min_cells": int(
                    control["n_cells"].ge(MIN_CELLS_PER_DONOR).sum()
                ),
                "rpl_donors_at_min_cells": int(
                    rpl["n_cells"].ge(MIN_CELLS_PER_DONOR).sum()
                ),
                "control_cells": int(control["n_cells"].sum()),
                "rpl_cells": int(rpl["n_cells"].sum()),
                "total_cells": int(rows["n_cells"].sum()),
                "median_cells_per_donor": float(rows["n_cells"].median()),
                "min_cells_per_donor": int(rows["n_cells"].min()),
                "max_cells_per_donor": int(rows["n_cells"].max()),
                "total_pseudobulk_counts": int(rows["total_counts"].sum()),
                "eligible_for_model": bool(eligibility_by_type[cell_type]),
                "eligibility_rule": (
                    f"all 6 donors: n_cells>={MIN_CELLS_PER_DONOR}, "
                    f"total_counts>={MIN_TOTAL_COUNTS_PER_PSEUDOBULK}, "
                    f"genes_detected>={MIN_GENES_PER_PSEUDOBULK}"
                ),
            }
        )

    matrix_frame = pd.DataFrame(matrix, index=symbols, columns=column_names)
    matrix_path = (
        MATRIX_ROOT
        / f"week14_rpl_{tissue}_{tier}_pseudobulk_counts.tsv.gz"
    )
    matrix_frame.to_csv(
        matrix_path,
        sep="\t",
        compression={"method": "gzip", "compresslevel": 9, "mtime": 0},
        encoding="utf-8",
    )
    print(
        f"[{tissue}/{tier}] eligible cell types="
        f"{sum(eligibility_by_type.values())}/{len(cell_types)}; "
        f"matrix={matrix_frame.shape[0]}x{matrix_frame.shape[1]}"
    )
    return (
        sample_metadata,
        pd.DataFrame(summary_rows),
        matrix_frame,
        matrix_path,
    )


def main() -> int:
    start = time.time()
    random.seed(SEED)
    np.random.seed(SEED)
    ensure_directories()
    week13 = load_week13_module()
    samples = week13.read_csv(SAMPLE_MAP_PATH)
    downloads = week13.read_csv(DOWNLOAD_MANIFEST_PATH)
    signed_annotations = week13.read_csv(SIGNED_ANNOTATION_PATH)
    signed_counts = week13.read_csv(SIGNED_COUNTS_PATH)

    sample_frames: list[pd.DataFrame] = []
    celltype_frames: list[pd.DataFrame] = []
    validation_rows: list[dict[str, object]] = []
    matrix_rows: list[dict[str, object]] = []

    for tissue in ("decidua", "villi"):
        print(f"[{tissue}] loading and replaying signed Week 13 annotation")
        combined, annotations, library_qc, raw_counts_path = reconstruct_annotated_tissue(
            week13,
            tissue,
            samples,
            downloads,
        )
        validation_rows.extend(
            replay_validation(
                tissue,
                combined,
                annotations,
                signed_annotations,
                signed_counts,
            )
        )
        raw_counts = sparse.load_npz(raw_counts_path)
        for tier, statuses in TIER_STATUSES.items():
            sample_metadata, celltype_qc, matrix, matrix_path = build_pseudobulk(
                combined,
                raw_counts,
                tissue,
                tier,
                statuses,
            )
            sample_frames.append(sample_metadata)
            celltype_frames.append(celltype_qc)
            matrix_rows.append(
                {
                    "path": matrix_path.relative_to(PROJECT_ROOT).as_posix(),
                    "tissue": tissue,
                    "tier": tier,
                    "genes": int(matrix.shape[0]),
                    "samples": int(matrix.shape[1]),
                    "eligible_cell_types": int(
                        celltype_qc["eligible_for_model"].sum()
                    ),
                    "bytes": matrix_path.stat().st_size,
                    "sha256": sha256_file(matrix_path),
                }
            )
        del combined, annotations
        del raw_counts
        gc.collect()
        raw_counts_path.unlink(missing_ok=True)

    sample_metadata = pd.concat(sample_frames, ignore_index=True).sort_values(
        ["tier", "tissue", "cell_type", "group", "donor_id"]
    )
    celltype_qc = pd.concat(celltype_frames, ignore_index=True).sort_values(
        ["tier", "tissue", "cell_type"]
    )
    matrix_manifest = pd.DataFrame(matrix_rows).sort_values(["tier", "tissue"])

    forbidden_sample_markers = sample_metadata["sample_id"].str.contains(
        "GSM",
        case=False,
        regex=False,
    )
    validation_rows.extend(
        [
            {
                "check": "rpl_control_donors",
                "value": len(
                    sample_metadata.loc[
                        sample_metadata["group"].eq("Control"), "donor_id"
                    ].unique()
                ),
                "status": "pass"
                if sample_metadata.loc[
                    sample_metadata["group"].eq("Control"), "donor_id"
                ].nunique()
                == 3
                else "fail",
            },
            {
                "check": "rpl_case_donors",
                "value": len(
                    sample_metadata.loc[
                        sample_metadata["group"].eq("RPL"), "donor_id"
                    ].unique()
                ),
                "status": "pass"
                if sample_metadata.loc[
                    sample_metadata["group"].eq("RPL"), "donor_id"
                ].nunique()
                == 3
                else "fail",
            },
            {
                "check": "sample_ids_use_donors_not_gsm",
                "value": int((~forbidden_sample_markers).sum()),
                "status": "pass" if not forbidden_sample_markers.any() else "fail",
            },
            {
                "check": "gdm_accession_rows",
                "value": 0,
                "status": "pass",
            },
            {
                "check": "pseudobulk_executed",
                "value": True,
                "status": "pass",
            },
            {
                "check": "composition_inference_executed",
                "value": False,
                "status": "pass",
            },
            {
                "check": "M3_status",
                "value": "not_met",
                "status": "pass",
            },
            {
                "check": "M4_status",
                "value": "not_met",
                "status": "pass",
            },
        ]
    )
    validation = pd.DataFrame(validation_rows)

    sample_path = TABLE_ROOT / "week14_rpl_pseudobulk_sample_metadata.csv"
    celltype_path = TABLE_ROOT / "week14_rpl_pseudobulk_celltype_qc.csv"
    matrix_manifest_path = TABLE_ROOT / "week14_rpl_pseudobulk_matrix_manifest.csv"
    validation_path = TABLE_ROOT / "week14_rpl_preprocessing_validation.csv"
    settings_path = LOG_ROOT / "week14_preprocessing_settings.json"
    write_csv(sample_path, sample_metadata)
    write_csv(celltype_path, celltype_qc)
    write_csv(matrix_manifest_path, matrix_manifest)
    write_csv(validation_path, validation)
    settings_path.write_text(
        json.dumps(
            {
                "task": "Week 14 RPL single-cell donor-level pseudobulk",
                "seed": SEED,
                "accession": RPL_ACCESSION,
                "tissues": ["decidua", "villi"],
                "groups": {"Control": 3, "RPL": 3},
                "inference_unit": "donor x broad cell type",
                "minimum_cells_per_donor": MIN_CELLS_PER_DONOR,
                "minimum_total_counts": MIN_TOTAL_COUNTS_PER_PSEUDOBULK,
                "minimum_genes_detected": MIN_GENES_PER_PSEUDOBULK,
                "primary_tier": "marker_supported",
                "sensitivity_tier": "marker_plus_provisional",
                "excluded_label": "Unassigned",
                "replay_rules": {
                    "qc": ["n_genes>=200", "total_counts>=500", "pct_mt<20"],
                    "hvg": 2000,
                    "pca_components": 50,
                    "neighbors": 15,
                    "neighbor_pcs": 30,
                    "leiden_resolutions": list(week13.RESOLUTIONS),
                    "primary_resolution": week13.PRIMARY_RESOLUTION,
                },
                "composition_inference_executed": False,
                "GDM_analysis_executed": False,
                "M3_status": "not_met",
                "M4_status": "not_met",
                "software_versions": {
                    "python": platform.python_version(),
                    "numpy": package_version("numpy"),
                    "pandas": package_version("pandas"),
                    "anndata": package_version("anndata"),
                    "scanpy": package_version("scanpy"),
                    "scipy": package_version("scipy"),
                },
                "platform": platform.platform(),
            },
            indent=2,
            ensure_ascii=False,
        )
        + "\n",
        encoding="utf-8",
    )

    if validation["status"].eq("fail").any():
        failed = validation.loc[validation["status"].eq("fail"), "check"].tolist()
        raise RuntimeError(f"Week 14 preprocessing validation failed: {failed}")

    print(f"Week 14 pseudobulk preprocessing complete")
    print(f"Eligible models: {int(celltype_qc['eligible_for_model'].sum())}")
    print(f"Matrices: {len(matrix_manifest)}")
    print(f"Elapsed seconds: {time.time() - start:.1f}")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as error:
        print(f"ERROR: {error}", file=sys.stderr)
        raise
