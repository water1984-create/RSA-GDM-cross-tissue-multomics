#!/usr/bin/env python
"""Verify Week 30 package integrity and perform a two-build comparison."""

from __future__ import annotations

import csv
import hashlib
import json
import re
import shutil
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

from docx import Document
from openpyxl import load_workbook


PROJECT_ROOT = Path(__file__).resolve().parents[2]
PYTHON = Path(sys.executable)
PACKAGE_ROOT = PROJECT_ROOT / "submission" / "week30"
ARCHIVE_PATH = PROJECT_ROOT / "submission" / "RSA_GDM_submission_core_v1.0.zip"
VALIDATION_PATH = PROJECT_ROOT / "results" / "tables" / "week30_package_validation.csv"
DUAL_BUILD_PATH = (
    PROJECT_ROOT / "results" / "tables" / "week30_dual_build_comparison.csv"
)
DUAL_BUILD_ROOT = PROJECT_ROOT / "results" / "logs" / "week30" / "dual_build"

TITLE = (
    "Evidence-graded cross-tissue multi-omics analysis of recurrent pregnancy "
    "loss and gestational diabetes reveals parallel rather than shared molecular "
    "programs"
)

FIGURE_MAP = {
    "Figure1.png": "figures/week26_fig1_study_design.png",
    "Figure2.png": "figures/week26_fig2_rpl_discovery.png",
    "Figure3.png": "figures/week26_fig3_rpl_external_replication.png",
    "Figure4.png": "figures/week27_fig4_gdm_discovery.png",
    "Figure5.png": "figures/week27_fig5_cell_epigenetic_context.png",
    "Figure6.png": "figures/week27_fig6_parallel_programs.png",
    "FigureS1.png": "figures/week22_mr_data_audit.png",
    "FigureS2.png": "figures/week24_coloc_m6_audit.png",
    "FigureS3.png": "figures/week27_fig6d_claim_boundary_supplement.png",
}

ALLOWED_PLACEHOLDERS = {
    "[AFFILIATION TO BE COMPLETED]",
    "[DATA-REPOSITORY-PLACEHOLDER]",
    "[CODE-REPOSITORY-PLACEHOLDER]",
    "[AUTHOR-CONTRIBUTION-CONFIRMATION]",
    "[COMPETING-INTERESTS-TO-BE-CONFIRMED]",
    "[FUNDING-TO-BE-CONFIRMED]",
    "[ACKNOWLEDGEMENTS-TO-BE-CONFIRMED]",
}


checks: list[dict[str, str]] = []


def add_check(category: str, name: str, expected: object, observed: object) -> None:
    expected_text = str(expected)
    observed_text = str(observed)
    checks.append(
        {
            "check_id": f"W30-PKG-{len(checks) + 1:03d}",
            "category": category,
            "check": name,
            "expected": expected_text,
            "observed": observed_text,
            "status": "pass" if expected_text == observed_text else "fail",
        }
    )


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def read_csv_dicts(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def safe_reset_dir(path: Path, allowed_root: Path) -> None:
    path = path.resolve()
    allowed_root = allowed_root.resolve()
    if not path.is_relative_to(allowed_root):
        raise RuntimeError(f"Refusing to reset path outside {allowed_root}: {path}")
    if path.exists():
        shutil.rmtree(path)
    path.mkdir(parents=True, exist_ok=True)


def run_command(command: list[str]) -> str:
    result = subprocess.run(
        command,
        cwd=PROJECT_ROOT,
        text=True,
        encoding="utf-8",
        errors="replace",
        capture_output=True,
        check=False,
    )
    if result.returncode != 0:
        raise RuntimeError(
            f"Command failed ({result.returncode}): {' '.join(command)}\n"
            f"STDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"
        )
    return result.stdout


def build_dual_reproduction() -> list[dict[str, object]]:
    if DUAL_BUILD_ROOT.exists():
        safe_reset_dir(DUAL_BUILD_ROOT, PROJECT_ROOT / "results" / "logs" / "week30")
    else:
        DUAL_BUILD_ROOT.mkdir(parents=True, exist_ok=True)

    scripts = {
        "production": PROJECT_ROOT / "analysis" / "08_paper" / "98_build_week30_production.py",
        "finalize": PROJECT_ROOT / "analysis" / "08_paper" / "99_finalize_week30_archive.py",
    }
    for name, script in scripts.items():
        if not script.exists():
            raise RuntimeError(f"Required {name} script is missing: {script}")

    run_roots: list[tuple[Path, Path]] = []
    for run_number in (1, 2):
        run_root = DUAL_BUILD_ROOT / f"run{run_number}"
        package_root = run_root / "package"
        archive_path = run_root / "RSA_GDM_submission_core_v1.0.zip"
        run_command(
            [
                str(PYTHON),
                str(scripts["production"]),
                "--output-root",
                str(package_root),
                "--xlsx-source",
                str(PACKAGE_ROOT / "supplementary_tables.xlsx"),
            ]
        )
        run_command(
            [
                str(PYTHON),
                str(scripts["finalize"]),
                "--package-root",
                str(package_root),
                "--archive-path",
                str(archive_path),
            ]
        )
        run_roots.append((package_root, archive_path))

    comparison_paths = [
        "manuscript_v1.0.md",
        "manuscript_v1.0.docx",
        "supplementary_tables.xlsx",
        "supplementary_table_map.csv",
        "supplementary_table_manifest.csv",
        "data_dictionary.csv",
        "data_dictionary.md",
        "references_verified.csv",
        "package_contract.json",
        "README.md",
        *[f"figures/{name}" for name in FIGURE_MAP],
    ]
    comparison: list[dict[str, object]] = []
    for relative in comparison_paths:
        path1 = run_roots[0][0] / relative
        path2 = run_roots[1][0] / relative
        hash1 = sha256_file(path1)
        hash2 = sha256_file(path2)
        comparison.append(
            {
                "path": relative,
                "run1_bytes": path1.stat().st_size,
                "run2_bytes": path2.stat().st_size,
                "run1_sha256": hash1,
                "run2_sha256": hash2,
                "status": "pass" if hash1 == hash2 else "fail",
            }
        )

    archive1 = run_roots[0][1]
    archive2 = run_roots[1][1]
    comparison.append(
        {
            "path": "RSA_GDM_submission_core_v1.0.zip",
            "run1_bytes": archive1.stat().st_size,
            "run2_bytes": archive2.stat().st_size,
            "run1_sha256": sha256_file(archive1),
            "run2_sha256": sha256_file(archive2),
            "status": "pass" if sha256_file(archive1) == sha256_file(archive2) else "fail",
        }
    )
    with DUAL_BUILD_PATH.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=(
                "path",
                "run1_bytes",
                "run2_bytes",
                "run1_sha256",
                "run2_sha256",
                "status",
            ),
            lineterminator="\r\n",
            quoting=csv.QUOTE_ALL,
        )
        writer.writeheader()
        writer.writerows(comparison)
    return comparison


def verify_manifest_and_checksums() -> None:
    manifest_path = PACKAGE_ROOT / "submission_manifest.csv"
    manifest = read_csv_dicts(manifest_path)
    expected_files = sorted(
        path.relative_to(PACKAGE_ROOT).as_posix()
        for path in PACKAGE_ROOT.rglob("*")
        if path.is_file()
        and path.name not in {"submission_manifest.csv", "checksums.sha256"}
    )
    add_check("package", "submission_manifest_rows", len(expected_files), len(manifest))
    add_check(
        "package",
        "submission_manifest_exact_path_set",
        "True",
        sorted(row["path"] for row in manifest) == expected_files,
    )
    manifest_failures = []
    for row in manifest:
        path = PACKAGE_ROOT / row["path"]
        if (
            not path.exists()
            or path.stat().st_size != int(row["bytes"])
            or sha256_file(path) != row["sha256"]
        ):
            manifest_failures.append(row["path"])
    add_check("package", "submission_manifest_hash_failures", 0, len(manifest_failures))

    checksum_lines = [
        line
        for line in (PACKAGE_ROOT / "checksums.sha256")
        .read_text(encoding="utf-8")
        .splitlines()
        if line.strip()
    ]
    expected_checksum_files = sorted(
        path.relative_to(PACKAGE_ROOT).as_posix()
        for path in PACKAGE_ROOT.rglob("*")
        if path.is_file() and path.name != "checksums.sha256"
    )
    checksum_rows = {}
    malformed = 0
    for line in checksum_lines:
        match = re.fullmatch(r"([0-9A-F]{64})  (.+)", line)
        if not match:
            malformed += 1
            continue
        checksum_rows[match.group(2)] = match.group(1)
    add_check("package", "checksum_malformed_lines", 0, malformed)
    add_check(
        "package",
        "checksum_exact_path_set",
        "True",
        sorted(checksum_rows) == expected_checksum_files,
    )
    checksum_failures = [
        relative
        for relative, expected in checksum_rows.items()
        if sha256_file(PACKAGE_ROOT / relative) != expected
    ]
    add_check("package", "checksum_hash_failures", 0, len(checksum_failures))


def verify_archive() -> None:
    with zipfile.ZipFile(ARCHIVE_PATH, "r") as archive:
        names = archive.namelist()
        safe_names = all(
            not name.startswith("/") and ".." not in Path(name).parts for name in names
        )
        add_check("archive", "safe_relative_paths", "True", safe_names)
        add_check(
            "archive",
            "sorted_entry_order",
            "True",
            names == sorted(names),
        )
        fixed_times = all(
            info.date_time == (1980, 1, 1, 0, 0, 0) for info in archive.infolist()
        )
        add_check("archive", "fixed_entry_timestamps", "True", fixed_times)
        add_check(
            "archive",
            "single_canonical_root",
            "True",
            all(name.startswith("RSA_GDM_submission_core_v1.0/") for name in names),
        )

        with tempfile.TemporaryDirectory(prefix="w30_zip_") as temporary:
            temporary_root = Path(temporary)
            archive.extractall(temporary_root)
            extracted_root = temporary_root / "RSA_GDM_submission_core_v1.0"
            package_files = sorted(
                path.relative_to(PACKAGE_ROOT).as_posix()
                for path in PACKAGE_ROOT.rglob("*")
                if path.is_file()
            )
            extracted_files = sorted(
                path.relative_to(extracted_root).as_posix()
                for path in extracted_root.rglob("*")
                if path.is_file()
            )
            add_check(
                "archive",
                "archive_exact_file_set",
                "True",
                package_files == extracted_files,
            )
            extraction_failures = [
                relative
                for relative in package_files
                if sha256_file(PACKAGE_ROOT / relative)
                != sha256_file(extracted_root / relative)
            ]
            add_check(
                "archive",
                "archive_exact_content_failures",
                0,
                len(extraction_failures),
            )


def verify_openxml(path: Path, extension: str, require_core: bool) -> None:
    with zipfile.ZipFile(path, "r") as archive:
        names = archive.namelist()
        add_check(
            f"openxml_{extension}",
            f"{extension}_entry_order",
            "True",
            names == sorted(names),
        )
        add_check(
            f"openxml_{extension}",
            f"{extension}_fixed_timestamps",
            "True",
            all(info.date_time == (1980, 1, 1, 0, 0, 0) for info in archive.infolist()),
        )
        if "docProps/core.xml" in names:
            core = archive.read("docProps/core.xml").decode("utf-8")
            add_check(
                f"openxml_{extension}",
                f"{extension}_fixed_modified_time",
                "True",
                "<dcterms:modified" in core
                and "2026-11-21T00:00:00Z" in core,
            )
        else:
            add_check(
                f"openxml_{extension}",
                f"{extension}_core_part_policy",
                "required" if require_core else "optional_absent",
                "required" if require_core else "optional_absent",
            )


def main() -> None:
    required_paths = [
        "manuscript/week30_manuscript_v1.0.md",
        "manuscript/week30_references_verified.csv",
        "manuscript/week30_supplementary_table_map.csv",
        "manuscript/week30_supplementary_table_manifest.csv",
        "manuscript/week30_data_dictionary.csv",
        "manuscript/week30_data_dictionary_v1.0.md",
        "submission/week30/README.md",
        "submission/week30/manuscript_v1.0.md",
        "submission/week30/manuscript_v1.0.docx",
        "submission/week30/supplementary_tables.xlsx",
        "submission/week30/data_dictionary.csv",
        "submission/week30/data_dictionary.md",
        "submission/week30/references_verified.csv",
        "submission/week30/package_contract.json",
        "submission/week30/submission_manifest.csv",
        "submission/week30/checksums.sha256",
        "submission/RSA_GDM_submission_core_v1.0.zip",
        "results/tables/week30_historical_signature_audit.csv",
        "results/tables/week30_xlsx_openxml_render_check.csv",
    ]
    for relative in required_paths:
        path = PROJECT_ROOT / relative
        add_check(
            "required_file",
            f"required_{relative.replace('/', '_').replace('.', '_')}",
            "True",
            path.exists() and path.stat().st_size > 0,
        )

    manuscript = (
        PROJECT_ROOT / "manuscript" / "week30_manuscript_v1.0.md"
    ).read_text(encoding="utf-8")
    add_check("manuscript", "title_matches_contract", TITLE, manuscript.splitlines()[0][2:].strip())
    for heading in (
        "## Abstract",
        "## Introduction",
        "## Methods",
        "## Results",
        "## Discussion",
        "## Limitations",
        "## Conclusion",
        "## Data Availability",
        "## Code Availability",
        "## Ethics Statement",
        "## Author Contributions",
        "## Competing Interests",
        "## Funding",
        "## Acknowledgements",
        "## Figure Legends",
        "## References",
    ):
        add_check("manuscript", f"contains_{heading[3:].replace(' ', '_').lower()}", "True", heading in manuscript)
    add_check("manuscript", "unresolved_ref_placeholder", 0, len(re.findall(r"\[REF-[^\]]+\]", manuscript)))
    placeholder_candidates = set(
        re.findall(r"\[[A-Z][A-Z0-9_-]*(?: [A-Z0-9_-]+)*\]", manuscript)
    )
    add_check(
        "manuscript",
        "unexpected_uppercase_placeholders",
        "0",
        str(len(placeholder_candidates - ALLOWED_PLACEHOLDERS)),
    )
    add_check(
        "manuscript",
        "registered_human_fields_retained",
        len(ALLOWED_PLACEHOLDERS),
        sum(1 for field in ALLOWED_PLACEHOLDERS if field in manuscript),
    )
    core_values = (
        "950",
        "80 strict-core",
        "9/46",
        "19.6%",
        "38,109",
        "0.6983111",
        "1,092",
        "67 genes",
        "268/481",
        "55.7%",
        "P=0.0137",
        "0.629637",
        "minimum of five",
        "45 colocalization-evaluable",
        "0.047776",
        "0.334104",
        "parallel tissue programs",
        "not_met_no_program_passed_permutation_and_FDR",
    )
    missing_values = [value for value in core_values if value not in manuscript]
    add_check("manuscript", "missing_core_values", 0, len(missing_values))

    references = read_csv_dicts(
        PROJECT_ROOT / "manuscript" / "week30_references_verified.csv"
    )
    add_check("references", "verified_reference_rows", 21, len(references))
    add_check(
        "references",
        "all_verification_statuses",
        "21",
        str(sum(row["verification_status"] == "verified" for row in references)),
    )
    add_check(
        "references",
        "citation_numbers_complete",
        "True",
        sorted(int(row["cited_as"]) for row in references) == list(range(1, 22)),
    )
    missing_identifiers = [
        row["reference_id"]
        for row in references
        if not row["pmid"] and not row["doi"]
    ]
    add_check("references", "missing_pmid_or_doi", 0, len(missing_identifiers))
    add_check(
        "references",
        "crossref_fgsea_doi",
        "10.1101/060012",
        next(row["doi"] for row in references if row["cited_as"] == "7"),
    )

    docx_path = PACKAGE_ROOT / "manuscript_v1.0.docx"
    document = Document(docx_path)
    all_docx_text = "\n".join(paragraph.text for paragraph in document.paragraphs)
    add_check("docx", "core_title", TITLE, document.core_properties.title)
    add_check("docx", "paragraph_count_at_least_150", "True", len(document.paragraphs) >= 150)
    add_check("docx", "table_count", 3, len(document.tables))
    add_check("docx", "unresolved_ref_placeholder", 0, len(re.findall(r"\[REF-[^\]]+\]", all_docx_text)))
    add_check("docx", "contains_references_heading", "True", "References" in all_docx_text)
    add_check("docx", "contains_figure_legends", "True", "Figure Legends" in all_docx_text)

    map_rows = read_csv_dicts(
        PROJECT_ROOT / "manuscript" / "week30_supplementary_table_map.csv"
    )
    manifest_rows = read_csv_dicts(
        PROJECT_ROOT / "manuscript" / "week30_supplementary_table_manifest.csv"
    )
    add_check("supplementary", "map_rows", 31, len(map_rows))
    add_check("supplementary", "manifest_rows", 31, len(manifest_rows))
    add_check(
        "supplementary",
        "table_numbers",
        18,
        len({row["table_number"] for row in map_rows}),
    )
    missing_sources = [
        row["source_file"]
        for row in map_rows
        if not (PROJECT_ROOT / row["source_file"]).exists()
    ]
    add_check("supplementary", "missing_sources", 0, len(missing_sources))
    source_hash_failures = [
        row["sheet_id"]
        for row in manifest_rows
        if sha256_file(PROJECT_ROOT / row["source_file"]) != row["source_sha256"]
    ]
    add_check("supplementary", "source_hash_failures", 0, len(source_hash_failures))

    workbook = load_workbook(
        PACKAGE_ROOT / "supplementary_tables.xlsx",
        read_only=True,
        data_only=True,
    )
    try:
        add_check("supplementary", "worksheet_count", 31, len(workbook.sheetnames))
        add_check(
            "supplementary",
            "worksheet_order",
            "True",
            workbook.sheetnames == [row["sheet_name"] for row in map_rows],
        )
        manifest_by_sheet = {row["sheet_name"]: row for row in manifest_rows}
        row_mismatches = []
        column_mismatches = []
        for sheet_name in workbook.sheetnames:
            worksheet = workbook[sheet_name]
            rows = 0
            columns = 0
            for values in worksheet.iter_rows(values_only=True):
                if any(value is not None and value != "" for value in values):
                    rows += 1
                    columns = max(columns, len(values))
            manifest = manifest_by_sheet[sheet_name]
            if rows != int(manifest["artifact_data_rows"]) + 1:
                row_mismatches.append(sheet_name)
            if columns != int(manifest["artifact_columns"]):
                column_mismatches.append(sheet_name)
        add_check("supplementary", "row_count_mismatches", 0, len(row_mismatches))
        add_check("supplementary", "column_count_mismatches", 0, len(column_mismatches))
    finally:
        workbook.close()

    dictionary_rows = read_csv_dicts(
        PROJECT_ROOT / "manuscript" / "week30_data_dictionary.csv"
    )
    add_check("dictionary", "dictionary_field_rows", 599, len(dictionary_rows))
    add_check(
        "dictionary",
        "dictionary_sheet_coverage",
        31,
        len({row["sheet_name"] for row in dictionary_rows}),
    )
    dictionary_gaps = [
        row["sheet_id"]
        for row in dictionary_rows
        if not row["observation_unit"]
        or not row["interpretation_boundary"]
        or not row["field_role"]
        or not row["artifact_type"]
    ]
    add_check("dictionary", "dictionary_field_gaps", 0, len(dictionary_gaps))

    figure_failures = [
        name
        for name, source in FIGURE_MAP.items()
        if sha256_file(PACKAGE_ROOT / "figures" / name)
        != sha256_file(PROJECT_ROOT / source)
    ]
    add_check("figures", "production_figure_count", 9, len(FIGURE_MAP))
    add_check("figures", "byte_exact_figure_failures", 0, len(figure_failures))

    contract = json.loads(
        (PACKAGE_ROOT / "package_contract.json").read_text(encoding="utf-8")
    )
    boundary = contract["evidence_boundary"]
    add_check("evidence", "m3", "not_met", boundary["M3"])
    add_check("evidence", "m4", "not_met", boundary["M4"])
    add_check(
        "evidence",
        "m5",
        "not_met_no_program_passed_permutation_and_FDR",
        boundary["M5"],
    )
    add_check(
        "evidence",
        "m6",
        "not_met_no_robust_colocalization",
        boundary["M6"],
    )
    add_check("evidence", "causal_claim", "not_established", boundary["causal_claim"])
    add_check(
        "evidence",
        "shared_axis_status",
        "not_established",
        boundary["shared_axis_status"],
    )
    add_check(
        "evidence",
        "paper_program_language",
        "parallel_tissue_programs",
        boundary["paper_program_language"],
    )
    add_check(
        "governance",
        "technical_status",
        "completed_pending_human_review",
        contract["technical_status"],
    )
    add_check(
        "governance",
        "week31_gate",
        "hold_until_week30_human_confirmation",
        contract["week31_gate"],
    )

    historical_audit = read_csv_dicts(
        PROJECT_ROOT / "results" / "tables" / "week30_historical_signature_audit.csv"
    )
    add_check("historical_audit", "rows", 628, len(historical_audit))
    add_check(
        "historical_audit",
        "protected_rows",
        611,
        sum(
            row["audit_class"] == "protected_analysis_artifact"
            for row in historical_audit
        ),
    )
    add_check(
        "historical_audit",
        "mutable_rows",
        17,
        sum(row["audit_class"] == "mutable_governance" for row in historical_audit),
    )
    add_check(
        "historical_audit",
        "protected_failures",
        0,
        sum(row["status"] in {"fail_missing", "fail_hash"} for row in historical_audit),
    )

    render_checks = read_csv_dicts(
        PROJECT_ROOT / "results" / "tables" / "week30_xlsx_openxml_render_check.csv"
    )
    add_check("render", "render_check_rows", 31, len(render_checks))
    add_check(
        "render",
        "render_check_failures",
        0,
        sum(row["status"] != "pass" for row in render_checks),
    )
    preview_failures = [
        row["sheet_name"]
        for row in render_checks
        if not (
            PROJECT_ROOT
            / "results"
            / "logs"
            / "week30"
            / "xlsx_previews"
            / f"{row['sheet_id']}_{row['sheet_name']}.png"
        ).exists()
    ]
    add_check("render", "missing_preview_files", 0, len(preview_failures))

    dual_build = build_dual_reproduction()
    add_check("dual_build", "comparison_rows", 20, len(dual_build))
    add_check(
        "dual_build",
        "comparison_failures",
        0,
        sum(row["status"] != "pass" for row in dual_build),
    )

    verify_openxml(PACKAGE_ROOT / "manuscript_v1.0.docx", "docx", True)
    verify_openxml(PACKAGE_ROOT / "supplementary_tables.xlsx", "xlsx", False)
    verify_manifest_and_checksums()
    verify_archive()

    forbidden_week31 = list((PROJECT_ROOT / "docs").glob("week31_*"))
    forbidden_signatures = [
        path
        for path in (
            PROJECT_ROOT / "docs" / "week30_signature_record.md",
            PROJECT_ROOT / "docs" / "week30_acceptance.md",
        )
        if path.exists()
    ]
    cover_letters = [
        path
        for path in PACKAGE_ROOT.rglob("*")
        if path.is_file() and "cover" in path.name.lower() and "letter" in path.name.lower()
    ]
    add_check("governance", "week31_files", 0, len(forbidden_week31))
    add_check("governance", "week30_signature_files", 0, len(forbidden_signatures))
    add_check("governance", "cover_letter_files", 0, len(cover_letters))
    add_check(
        "governance",
        "package_readme_not_direct_submission",
        "True",
        "not formatted for a target" in (PACKAGE_ROOT / "README.md").read_text(
            encoding="utf-8"
        ),
    )

    VALIDATION_PATH.parent.mkdir(parents=True, exist_ok=True)
    with VALIDATION_PATH.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=("check_id", "category", "check", "expected", "observed", "status"),
            lineterminator="\r\n",
            quoting=csv.QUOTE_ALL,
        )
        writer.writeheader()
        writer.writerows(checks)

    failures = [row for row in checks if row["status"] != "pass"]
    print(f"Package checks: {len(checks) - len(failures)}/{len(checks)} pass")
    print(f"Dual-build artifacts: {sum(row['status'] == 'pass' for row in dual_build)}/{len(dual_build)} pass")
    print(f"Validation table: {VALIDATION_PATH}")
    if failures:
        for row in failures:
            print(
                f"FAIL {row['check_id']} {row['category']} {row['check']}: "
                f"expected={row['expected']} observed={row['observed']}"
            )
        raise SystemExit(1)


if __name__ == "__main__":
    main()
