#!/usr/bin/env python
"""Week 15 GDM placenta donor-level pseudobulk construction.

The script replays the signed Week 13 GSE173193 annotation through the signed
Week 14 replay implementation, verifies exact cluster and cell-count agreement,
and aggregates raw counts by donor and broad cell type. Only the GSE173193
2/2 placenta discovery design is read. GSE212309 is not used as a substitute
validation cohort.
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

import numpy as np
import pandas as pd
from scipy import sparse


PROJECT_ROOT = Path(__file__).resolve().parents[2]
WEEK13_SCRIPT = PROJECT_ROOT / "analysis" / "04_singlecell" / "28_singlecell_qc_annotation.py"
WEEK14_SCRIPT = (
    PROJECT_ROOT / "analysis" / "04_singlecell" / "32_rpl_singlecell_pseudobulk.py"
)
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
WEEK14_SIGNATURE_MANIFEST_PATH = (
    PROJECT_ROOT / "results" / "tables" / "week14_signature_manifest.csv"
)
GDM_CANDIDATE_PATH = (
    PROJECT_ROOT / "results" / "tables" / "lock_v1" / "gdm_candidate_genes.csv"
)
GDM_PATHWAY_PATH = (
    PROJECT_ROOT / "results" / "tables" / "lock_v1" / "gdm_candidate_pathways.csv"
)
TABLE_ROOT = PROJECT_ROOT / "results" / "tables"
PROCESSED_ROOT = PROJECT_ROOT / "data" / "processed" / "week15"
MATRIX_ROOT = PROCESSED_ROOT / "pseudobulk"
LOG_ROOT = PROJECT_ROOT / "results" / "logs" / "week15"

SEED = 20261119
GDM_ACCESSION = "GSE173193"
GDM_DONORS = {
    "C1": "Control",
    "C2": "Control",
    "G1": "GDM",
    "G2": "GDM",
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
    frame.to_csv(path, index=False, encoding="utf-8-sig", lineterminator="\n")


def package_version(package: str) -> str:
    try:
        return importlib.metadata.version(package)
    except importlib.metadata.PackageNotFoundError:
        return "not_installed"


def load_module(name: str, path: Path) -> ModuleType:
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load module: {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def read_week14_signature_manifest() -> pd.DataFrame:
    if not WEEK14_SIGNATURE_MANIFEST_PATH.exists():
        raise RuntimeError(
            "The signed Week 14 signature manifest is missing; Week 15 cannot "
            "verify its replay dependency."
        )
    return pd.read_csv(WEEK14_SIGNATURE_MANIFEST_PATH, encoding="utf-8-sig")


def verify_signed_dependency(
    manifest: pd.DataFrame,
    relative_path: str,
) -> dict[str, object]:
    rows = manifest.loc[manifest["path"].eq(relative_path)]
    if len(rows) != 1:
        raise RuntimeError(
            f"Week 14 signature manifest has no unique row for {relative_path}"
        )
    current_hash = sha256_file(PROJECT_ROOT / relative_path)
    expected_hash = str(rows.iloc[0]["sha256"]).upper()
    if current_hash != expected_hash:
        raise RuntimeError(f"Signed Week 14 dependency changed: {relative_path}")
    return {
        "check": f"signed_dependency_{Path(relative_path).stem}",
        "value": current_hash,
        "status": "pass",
    }


def build_pseudobulk(
    combined: object,
    raw_counts: object,
    tier: str,
    allowed_statuses: set[str],
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, Path]:
    obs = combined.obs.copy()
    selected = obs["annotation_confidence"].isin(allowed_statuses) & obs[
        "cell_type_initial"
    ].astype(str).ne("Unassigned")
    selected_obs = obs.loc[selected].copy()
    if selected_obs.empty:
        raise RuntimeError(f"placenta/{tier}: no cells selected for pseudobulk")

    cell_types = sorted(
        value
        for value in selected_obs["cell_type_initial"].astype(str).unique()
        if value != "Unassigned"
    )
    donors = sorted(GDM_DONORS)
    symbols = combined.var_names.astype(str).to_numpy()
    if raw_counts.shape[0] != combined.n_obs:
        raise RuntimeError(
            f"placenta/{tier}: raw counts have {raw_counts.shape[0]} rows but "
            f"AnnData has {combined.n_obs} cells"
        )
    if raw_counts.shape[1] != combined.n_vars:
        raise RuntimeError(
            f"placenta/{tier}: raw counts have {raw_counts.shape[1]} genes but "
            f"AnnData has {combined.n_vars} genes"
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
            group = GDM_DONORS[donor]
            n_cells = int(mask.sum())
            libraries = sorted(
                selected_obs.loc[mask, "library_id"].astype(str).unique().tolist()
            )
            if n_cells:
                row_indices = np.flatnonzero(mask)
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
                    "tissue": "placenta",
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
        gdm = rows.loc[rows["group"].eq("GDM")]
        summary_rows.append(
            {
                "tissue": "placenta",
                "tier": tier,
                "cell_type": cell_type,
                "control_donors": len(control),
                "gdm_donors": len(gdm),
                "control_donors_at_min_cells": int(
                    control["n_cells"].ge(MIN_CELLS_PER_DONOR).sum()
                ),
                "gdm_donors_at_min_cells": int(
                    gdm["n_cells"].ge(MIN_CELLS_PER_DONOR).sum()
                ),
                "control_cells": int(control["n_cells"].sum()),
                "gdm_cells": int(gdm["n_cells"].sum()),
                "total_cells": int(rows["n_cells"].sum()),
                "median_cells_per_donor": float(rows["n_cells"].median()),
                "min_cells_per_donor": int(rows["n_cells"].min()),
                "max_cells_per_donor": int(rows["n_cells"].max()),
                "total_pseudobulk_counts": int(rows["total_counts"].sum()),
                "eligible_for_model": bool(eligibility_by_type[cell_type]),
                "eligibility_rule": (
                    f"all 4 donors: n_cells>={MIN_CELLS_PER_DONOR}, "
                    f"total_counts>={MIN_TOTAL_COUNTS_PER_PSEUDOBULK}, "
                    f"genes_detected>={MIN_GENES_PER_PSEUDOBULK}"
                ),
            }
        )

    matrix_frame = pd.DataFrame(matrix, index=symbols, columns=column_names)
    matrix_path = (
        MATRIX_ROOT / f"week15_gdm_placenta_{tier}_pseudobulk_counts.tsv.gz"
    )
    matrix_frame.to_csv(
        matrix_path,
        sep="\t",
        compression={"method": "gzip", "compresslevel": 9, "mtime": 0},
        encoding="utf-8",
    )
    print(
        f"[placenta/{tier}] eligible cell types="
        f"{sum(eligibility_by_type.values())}/{len(cell_types)}; "
        f"matrix={matrix_frame.shape[0]}x{matrix_frame.shape[1]}"
    )
    return sample_metadata, pd.DataFrame(summary_rows), matrix_frame, matrix_path


def main() -> int:
    start = time.time()
    random.seed(SEED)
    np.random.seed(SEED)
    ensure_directories()

    week13 = load_module("week13_singlecell", WEEK13_SCRIPT)
    week14 = load_module("week14_rpl_singlecell", WEEK14_SCRIPT)
    signature_manifest = read_week14_signature_manifest()
    validation_rows = [
        verify_signed_dependency(
            signature_manifest,
            "analysis/04_singlecell/32_rpl_singlecell_pseudobulk.py",
        ),
        verify_signed_dependency(
            signature_manifest,
            "analysis/04_singlecell/33_rpl_singlecell_localization.R",
        ),
    ]

    # Reuse the signed Week 14 replay implementation while replacing only the
    # accession and scratch-matrix destination for the GDM stratum.
    week14.RPL_ACCESSION = GDM_ACCESSION
    week14.MATRIX_ROOT = MATRIX_ROOT

    samples = week13.read_csv(SAMPLE_MAP_PATH)
    downloads = week13.read_csv(DOWNLOAD_MANIFEST_PATH)
    signed_annotations = week13.read_csv(SIGNED_ANNOTATION_PATH)
    signed_counts = week13.read_csv(SIGNED_COUNTS_PATH)
    candidates = week13.read_csv(GDM_CANDIDATE_PATH)
    pathways = week13.read_csv(GDM_PATHWAY_PATH)

    print("[placenta] loading and replaying signed Week 13 GDM annotation")
    combined, annotations, library_qc, raw_counts_path = (
        week14.reconstruct_annotated_tissue(
            week13,
            "placenta",
            samples,
            downloads,
        )
    )
    validation_rows.extend(
        week14.replay_validation(
            "placenta",
            combined,
            annotations,
            signed_annotations,
            signed_counts,
        )
    )
    raw_counts = sparse.load_npz(raw_counts_path)

    sample_frames: list[pd.DataFrame] = []
    celltype_frames: list[pd.DataFrame] = []
    matrix_rows: list[dict[str, object]] = []
    for tier, statuses in TIER_STATUSES.items():
        sample_metadata, celltype_qc, matrix, matrix_path = build_pseudobulk(
            combined,
            raw_counts,
            tier,
            statuses,
        )
        sample_frames.append(sample_metadata)
        celltype_frames.append(celltype_qc)
        matrix_rows.append(
            {
                "path": matrix_path.relative_to(PROJECT_ROOT).as_posix(),
                "tissue": "placenta",
                "tier": tier,
                "genes": int(matrix.shape[0]),
                "samples": int(matrix.shape[1]),
                "eligible_cell_types": int(celltype_qc["eligible_for_model"].sum()),
                "bytes": matrix_path.stat().st_size,
                "sha256": sha256_file(matrix_path),
            }
        )

    del combined, annotations, raw_counts
    gc.collect()
    raw_counts_path.unlink(missing_ok=True)

    sample_metadata = pd.concat(sample_frames, ignore_index=True).sort_values(
        ["tier", "cell_type", "group", "donor_id"]
    )
    celltype_qc = pd.concat(celltype_frames, ignore_index=True).sort_values(
        ["tier", "cell_type"]
    )
    matrix_manifest = pd.DataFrame(matrix_rows).sort_values(["tier"])

    forbidden_sample_markers = sample_metadata["sample_id"].str.contains(
        "GSM",
        case=False,
        regex=False,
    )
    control_donors = sample_metadata.loc[
        sample_metadata["group"].eq("Control"), "donor_id"
    ].nunique()
    gdm_donors = sample_metadata.loc[
        sample_metadata["group"].eq("GDM"), "donor_id"
    ].nunique()
    validation_rows.extend(
        [
            {
                "check": "gdm_control_donors",
                "value": control_donors,
                "status": "pass" if control_donors == 2 else "fail",
            },
            {
                "check": "gdm_case_donors",
                "value": gdm_donors,
                "status": "pass" if gdm_donors == 2 else "fail",
            },
            {
                "check": "sample_ids_use_donors_not_gsm",
                "value": int((~forbidden_sample_markers).sum()),
                "status": "pass" if not forbidden_sample_markers.any() else "fail",
            },
            {
                "check": "gdm_candidate_genes",
                "value": len(candidates),
                "status": "pass" if len(candidates) == 0 else "fail",
            },
            {
                "check": "gdm_frozen_pathways",
                "value": len(pathways),
                "status": "pass" if len(pathways) == 38 else "fail",
            },
            {
                "check": "gse212309_analysis_executed",
                "value": False,
                "status": "pass",
            },
            {
                "check": "composition_inference_executed",
                "value": False,
                "status": "pass",
            },
            {
                "check": "cross_disease_integration_executed",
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

    sample_path = TABLE_ROOT / "week15_gdm_pseudobulk_sample_metadata.csv"
    celltype_path = TABLE_ROOT / "week15_gdm_pseudobulk_celltype_qc.csv"
    matrix_manifest_path = TABLE_ROOT / "week15_gdm_pseudobulk_matrix_manifest.csv"
    validation_path = TABLE_ROOT / "week15_gdm_preprocessing_validation.csv"
    settings_path = LOG_ROOT / "week15_preprocessing_settings.json"
    write_csv(sample_path, sample_metadata)
    write_csv(celltype_path, celltype_qc)
    write_csv(matrix_manifest_path, matrix_manifest)
    write_csv(validation_path, validation)

    settings_path.write_text(
        json.dumps(
            {
                "task": "Week 15 GDM placenta donor-level pseudobulk",
                "seed": SEED,
                "accession": GDM_ACCESSION,
                "tissue": "placenta",
                "groups": {"Control": 2, "GDM": 2},
                "inference_unit": "donor x broad cell type",
                "design_limit": "2v2 exploratory; six possible group assignments",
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
                "gdm_candidate_genes": len(candidates),
                "gdm_frozen_pathways": len(pathways),
                "gse212309_analysis_executed": False,
                "composition_inference_executed": False,
                "cross_disease_integration_executed": False,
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
        raise RuntimeError(f"Week 15 preprocessing validation failed: {failed}")

    print("Week 15 GDM pseudobulk preprocessing complete")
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
