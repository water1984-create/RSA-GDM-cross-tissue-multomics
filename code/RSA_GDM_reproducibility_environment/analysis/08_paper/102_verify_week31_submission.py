#!/usr/bin/env python
"""Verify the Week 31 BMC submission package and deterministic rebuild."""

from __future__ import annotations

import csv
import hashlib
import json
import re
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path
from typing import Sequence

from docx import Document
from docx.oxml.ns import qn
from PIL import Image


PROJECT_ROOT = Path(__file__).resolve().parents[2]
PACKAGE_ROOT = PROJECT_ROOT / "submission" / "week31"
ARCHIVE_PATH = PROJECT_ROOT / "submission" / "RSA_GDM_BMC_submission_v1.0.zip"
SOURCE_ROOT = PROJECT_ROOT / "submission" / "week30"
MANUSCRIPT = PACKAGE_ROOT / "manuscript_bmc.md"
COVER_LETTER = PACKAGE_ROOT / "cover_letter.md"
CONTRACT_PATH = PACKAGE_ROOT / "package_contract.json"
RESULTS_ROOT = PROJECT_ROOT / "results" / "tables"
DUAL_ROOT = PROJECT_ROOT / "results" / "logs" / "week31" / "dual_build"
BUILDER = PROJECT_ROOT / "analysis" / "08_paper" / "101_build_week31_submission.py"

TITLE = (
    "Evidence-graded cross-tissue multi-omics analysis of recurrent pregnancy "
    "loss and gestational diabetes reveals parallel rather than shared "
    "molecular programs"
)

FIGURES = {
    "Figure1.png": "Fig1.png",
    "Figure2.png": "Fig2.png",
    "Figure3.png": "Fig3.png",
    "Figure4.png": "Fig4.png",
    "Figure5.png": "Fig5.png",
    "Figure6.png": "Fig6.png",
    "FigureS1.png": "FigS1.png",
    "FigureS2.png": "FigS2.png",
    "FigureS3.png": "FigS3.png",
}

HUMAN_FIELDS = (
    "[AFFILIATION TO BE COMPLETED]",
    "[DATA-REPOSITORY-URL-PENDING]",
    "[DATA-DOI-PENDING]",
    "[CODE-REPOSITORY-URL-PENDING]",
    "[CODE-DOI-PENDING]",
    "[AUTHOR-CONTRIBUTION-CONFIRMATION]",
    "[COMPETING-INTERESTS-TO-BE-CONFIRMED]",
    "[FUNDING-TO-BE-CONFIRMED]",
    "[ACKNOWLEDGEMENTS-TO-BE-CONFIRMED]",
)

COVER_LETTER_FIELDS = (
    "[SUBMISSION-STATUS-TO-BE-CONFIRMED]",
    "[AUTHOR-APPROVAL-TO-BE-CONFIRMED]",
)

CORE_VALUES = (
    "950",
    "80",
    "9 of 46",
    "19.6%",
    "38,109",
    "0.6983111",
    "1,092",
    "268/481",
    "0.0137",
    "0.629637",
    "0.047776",
)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def sha256_bytes(payload: bytes) -> str:
    return hashlib.sha256(payload).hexdigest().upper()


def pixel_hash(image: Image.Image) -> str:
    header = f"{image.mode}|{image.width}x{image.height}|".encode("ascii")
    return sha256_bytes(header + image.tobytes())


def read_csv_dicts(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv_dicts(
    path: Path,
    fieldnames: Sequence[str],
    rows: Sequence[dict[str, object]],
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames,
            lineterminator="\r\n",
            quoting=csv.QUOTE_ALL,
        )
        writer.writeheader()
        writer.writerows(rows)


def word_count(text: str) -> int:
    plain = re.sub(r"\*\*", "", text)
    return len(re.findall(r"\b[\w'-]+\b", plain))


def safe_clear_tree(path: Path) -> None:
    root = DUAL_ROOT.resolve()
    resolved = path.resolve()
    if root not in (resolved, *resolved.parents):
        raise RuntimeError(f"Refusing to clear path outside dual-build root: {resolved}")
    if resolved.exists():
        shutil.rmtree(resolved)


def build_dual_reproduction() -> list[dict[str, object]]:
    run_rows: list[tuple[Path, Path]] = []
    for run_number in (1, 2):
        run_root = DUAL_ROOT / f"run{run_number}"
        package_root = run_root / "package"
        archive_path = run_root / "RSA_GDM_BMC_submission_v1.0.zip"
        safe_clear_tree(run_root)
        run_root.mkdir(parents=True, exist_ok=True)
        result = subprocess.run(
            [
                sys.executable,
                str(BUILDER),
                "--output-root",
                str(package_root),
                "--archive-path",
                str(archive_path),
            ],
            cwd=PROJECT_ROOT,
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            check=False,
        )
        if result.returncode != 0:
            raise RuntimeError(
                "Dual-build failed:\n"
                f"stdout:\n{result.stdout}\n"
                f"stderr:\n{result.stderr}"
            )
        run_rows.append((package_root, archive_path))

    files1 = {
        item.relative_to(run_rows[0][0]).as_posix(): item
        for item in run_rows[0][0].rglob("*")
        if item.is_file()
    }
    files2 = {
        item.relative_to(run_rows[1][0]).as_posix(): item
        for item in run_rows[1][0].rglob("*")
        if item.is_file()
    }
    paths = sorted(set(files1) | set(files2))
    rows: list[dict[str, object]] = []
    for relative in paths:
        path1 = files1.get(relative)
        path2 = files2.get(relative)
        if path1 is None or path2 is None:
            rows.append(
                {
                    "path": relative,
                    "run1_bytes": path1.stat().st_size if path1 else 0,
                    "run2_bytes": path2.stat().st_size if path2 else 0,
                    "run1_sha256": sha256_file(path1) if path1 else "",
                    "run2_sha256": sha256_file(path2) if path2 else "",
                    "status": "fail",
                }
            )
            continue
        hash1 = sha256_file(path1)
        hash2 = sha256_file(path2)
        rows.append(
            {
                "path": relative,
                "run1_bytes": path1.stat().st_size,
                "run2_bytes": path2.stat().st_size,
                "run1_sha256": hash1,
                "run2_sha256": hash2,
                "status": "pass" if hash1 == hash2 else "fail",
            }
        )

    archive1 = run_rows[0][1]
    archive2 = run_rows[1][1]
    hash1 = sha256_file(archive1)
    hash2 = sha256_file(archive2)
    rows.append(
        {
            "path": "RSA_GDM_BMC_submission_v1.0.zip",
            "run1_bytes": archive1.stat().st_size,
            "run2_bytes": archive2.stat().st_size,
            "run1_sha256": hash1,
            "run2_sha256": hash2,
            "status": "pass" if hash1 == hash2 else "fail",
        }
    )

    write_csv_dicts(
        RESULTS_ROOT / "week31_dual_build_comparison.csv",
        ("path", "run1_bytes", "run2_bytes", "run1_sha256", "run2_sha256", "status"),
        rows,
    )
    return rows


def main() -> None:
    checks: list[dict[str, object]] = []

    def add_check(
        category: str,
        check: str,
        expected: object,
        observed: object,
        passed: bool | None = None,
    ) -> None:
        status = passed if passed is not None else expected == observed
        checks.append(
            {
                "check_id": f"W31-{len(checks) + 1:03d}",
                "category": category,
                "check": check,
                "expected": expected,
                "observed": observed,
                "status": "pass" if status else "fail",
            }
        )

    signature = PROJECT_ROOT / "docs" / "week30_signature_record.md"
    acceptance = PROJECT_ROOT / "docs" / "week30_acceptance.md"
    signature_text = signature.read_text(encoding="utf-8") if signature.exists() else ""
    acceptance_text = acceptance.read_text(encoding="utf-8") if acceptance.exists() else ""
    add_check(
        "governance",
        "week30_signature",
        True,
        "W30-ACC-20261121-175732" in signature_text,
    )
    add_check(
        "governance",
        "week30_acceptance",
        True,
        "completed_formally_accepted" in acceptance_text,
    )

    manuscript_text = MANUSCRIPT.read_text(encoding="utf-8")
    source_text = (SOURCE_ROOT / "manuscript_v1.0.md").read_text(encoding="utf-8")
    target_title = manuscript_text.splitlines()[0].lstrip("# ").strip()
    source_title = source_text.splitlines()[0].lstrip("# ").strip()
    add_check("science", "title_unchanged", source_title, target_title)
    add_check("science", "frozen_title", TITLE, target_title)

    required_sections = (
        "Abstract",
        "Background",
        "Methods",
        "Results",
        "Discussion",
        "Conclusions",
        "Declarations",
        "References",
    )
    missing_sections = [
        name
        for name in required_sections
        if not re.search(rf"(?m)^## {re.escape(name)}\s*$", manuscript_text)
    ]
    add_check("format", "required_sections", [], missing_sections)

    abstract_match = re.search(
        r"(?ms)^## Abstract\s+(.*?)^\*\*Keywords:",
        manuscript_text,
    )
    if not abstract_match:
        raise RuntimeError("Could not isolate the target-journal abstract.")
    abstract = abstract_match.group(1).strip()
    abstract_words = word_count(abstract)
    add_check("format", "abstract_word_limit", True, abstract_words <= 350)
    abstract_labels = [
        label
        for label in ("Background:", "Methods:", "Results:", "Conclusions:")
        if f"**{label}" in abstract
    ]
    add_check("format", "abstract_four_sections", 4, len(abstract_labels))

    missing_values = [value for value in CORE_VALUES if value not in manuscript_text]
    add_check("science", "core_values_preserved", [], missing_values)
    required_accessions = (
        "GSE165004",
        "GSE183555",
        "GSE65099",
        "GSE203346",
        "GSE70493",
        "GSE214607",
        "GSE173193",
        "GSE203169",
        "GSE198700",
        "GSE43256",
        "GSE113600",
        "GSE200659",
        "GCST90841456",
        "GCST011887",
        "QTD000346",
    )
    add_check(
        "availability",
        "public_accessions",
        [],
        [accession for accession in required_accessions if accession not in manuscript_text],
    )
    required_software_versions = (
        "R 4.5.3",
        "Bioconductor 3.22",
        "limma 3.66.0",
        "fgsea 1.36.2",
        "WGCNA 1.74",
        "edgeR 4.8.2",
        "coloc 5.2.3",
        "org.Hs.eg.db 3.22.0",
        "TxDb.Hsapiens.UCSC.hg19.knownGene 3.22.1",
        "hta20transcriptcluster.db 8.8.0",
        "ggplot2 4.0.3",
        "digest 0.6.39",
    )
    add_check(
        "reproducibility",
        "core_software_versions",
        [],
        [
            version
            for version in required_software_versions
            if version not in manuscript_text
        ],
    )
    add_check(
        "references",
        "no_unresolved_reference_tokens",
        False,
        bool(re.search(r"\[REF-[^\]]+\]", manuscript_text)),
    )

    missing_human_fields = [
        field for field in HUMAN_FIELDS if field not in manuscript_text
    ]
    add_check("governance", "human_fields_retained", [], missing_human_fields)

    cover_text = COVER_LETTER.read_text(encoding="utf-8")
    missing_cover_fields = [
        field for field in COVER_LETTER_FIELDS + ("[COMPETING-INTERESTS-TO-BE-CONFIRMED]",)
        if field not in cover_text
    ]
    add_check("cover_letter", "human_fields_retained", [], missing_cover_fields)
    add_check(
        "cover_letter",
        "no_unconfirmed_publication_claim",
        False,
        "The manuscript has not been published" in cover_text,
    )

    references = read_csv_dicts(PACKAGE_ROOT / "references_bmc.csv")
    add_check("references", "reference_rows", 21, len(references))
    add_check(
        "references",
        "doi_fields",
        21,
        sum("doi:" in row["reference"].lower() for row in references),
    )

    source_xlsx = SOURCE_ROOT / "supplementary_tables.xlsx"
    target_xlsx = PACKAGE_ROOT / "Additional_file_1.xlsx"
    add_check(
        "additional_files",
        "workbook_byte_identity",
        sha256_file(source_xlsx),
        sha256_file(target_xlsx),
    )
    environment_archive = (
        PACKAGE_ROOT / "Additional_file_3_reproducibility_environment.zip"
    )
    with zipfile.ZipFile(environment_archive, "r") as archive:
        environment_names = set(archive.namelist())
        environment_text = {}
        for name in environment_names:
            if name.endswith(
                (
                    "sessionInfo_R-4.5.3_2026-11-28.txt",
                    "analysis_R_packages_2026-11-28.csv",
                )
            ):
                environment_text[name] = archive.read(name).decode(
                    "utf-8-sig", errors="replace"
                )
    required_environment_members = {
        "RSA_GDM_reproducibility_environment/README.md",
        "RSA_GDM_reproducibility_environment/analysis/08_paper/101_build_week31_submission.py",
        "RSA_GDM_reproducibility_environment/analysis/08_paper/102_verify_week31_submission.py",
        "RSA_GDM_reproducibility_environment/analysis_R_packages_2026-11-28.csv",
        "RSA_GDM_reproducibility_environment/bootstrap_analysis_environment.R",
        "RSA_GDM_reproducibility_environment/capture_R_session_info.R",
        "RSA_GDM_reproducibility_environment/installed_R_packages_2026-11-28.csv",
        "RSA_GDM_reproducibility_environment/sessionInfo_R-4.5.3_2026-11-28.txt",
    }
    add_check(
        "additional_files",
        "environment_members",
        [],
        sorted(required_environment_members - environment_names),
    )
    analysis_script_count = sum(
        name.startswith("RSA_GDM_reproducibility_environment/analysis/")
        for name in environment_names
    )
    add_check(
        "additional_files",
        "environment_analysis_scripts",
        True,
        analysis_script_count >= 100,
    )
    session_text = environment_text.get(
        "RSA_GDM_reproducibility_environment/sessionInfo_R-4.5.3_2026-11-28.txt",
        "",
    )
    environment_checks = {
        "R version": "R version 4.5.3" in session_text,
        "Bioconductor release": "Bioconductor release: 3.22" in session_text,
        "zero missing packages": "Missing analysis packages: 0" in session_text,
        "zero failed loads": "Failed analysis package loads: 0" in session_text,
        "no non-loaded package": "[loaded]" in session_text
        and "[not_installed]" not in session_text
        and "[failed]" not in session_text,
    }
    add_check(
        "additional_files",
        "environment_complete",
        [],
        [name for name, passed in environment_checks.items() if not passed],
    )
    dictionary = read_csv_dicts(
        PACKAGE_ROOT / "Additional_file_2_data_dictionary.csv"
    )
    add_check("additional_files", "data_dictionary_fields", 599, len(dictionary))

    figure_failures: list[str] = []
    for source_name, target_name in FIGURES.items():
        source = SOURCE_ROOT / "figures" / source_name
        target = PACKAGE_ROOT / "figures" / target_name
        with Image.open(source) as source_image, Image.open(target) as target_image:
            source_hash = pixel_hash(source_image)
            target_hash = pixel_hash(target_image)
            dpi = target_image.info.get("dpi")
            dpi_ok = bool(
                dpi and all(abs(float(value) - 300.0) <= 0.5 for value in dpi)
            )
            if source_hash != target_hash or not dpi_ok:
                figure_failures.append(target_name)
    add_check("figures", "pixel_and_dpi_failures", [], figure_failures)
    add_check(
        "figures",
        "figure_count",
        9,
        len(list((PACKAGE_ROOT / "figures").glob("*.png"))),
    )

    manuscript_docx = Document(PACKAGE_ROOT / "manuscript_bmc.docx")
    add_check(
        "docx",
        "paragraph_count_minimum",
        True,
        len(manuscript_docx.paragraphs) >= 180,
    )
    add_check("docx", "table_count", 3, len(manuscript_docx.tables))
    line_number_sections = 0
    for section_obj in manuscript_docx.sections:
        line_number_sections += bool(section_obj._sectPr.findall(qn("w:lnNumType")))
    add_check(
        "docx",
        "line_number_sections",
        len(manuscript_docx.sections),
        line_number_sections,
    )
    double_spaced = 0
    for paragraph in manuscript_docx.paragraphs:
        if paragraph.style.name in {"Title", "Heading 1", "Heading 2"}:
            continue
        if paragraph.text.strip() and paragraph.paragraph_format.line_spacing == 2.0:
            double_spaced += 1
    add_check("docx", "double_spaced_body_minimum", True, double_spaced >= 100)
    footer_xml = "\n".join(
        section_obj.footer._element.xml for section_obj in manuscript_docx.sections
    )
    add_check("docx", "page_number_field", True, 'w:instr="PAGE"' in footer_xml)

    cover_docx = Document(PACKAGE_ROOT / "cover_letter.docx")
    add_check(
        "cover_letter",
        "docx_paragraphs",
        True,
        len([p for p in cover_docx.paragraphs if p.text.strip()]) >= 8,
    )

    manifest = read_csv_dicts(PACKAGE_ROOT / "journal_submission_manifest.csv")
    expected_paths = sorted(
        item.relative_to(PACKAGE_ROOT).as_posix()
        for item in PACKAGE_ROOT.rglob("*")
        if item.is_file()
        and item.name not in {"journal_submission_manifest.csv", "checksums.sha256"}
    )
    manifest_paths = sorted(row["path"] for row in manifest)
    add_check("manifest", "path_set", expected_paths, manifest_paths)
    manifest_hash_failures = [
        row["path"]
        for row in manifest
        if sha256_file(PACKAGE_ROOT / row["path"]) != row["sha256"]
    ]
    add_check("manifest", "sha256_failures", [], manifest_hash_failures)
    upload_candidates = sum(
        row["journal_upload_candidate"] == "TRUE" for row in manifest
    )
    add_check("manifest", "journal_upload_candidates", 14, upload_candidates)

    checksum_lines = [
        line
        for line in (PACKAGE_ROOT / "checksums.sha256").read_text(
            encoding="utf-8"
        ).splitlines()
        if line.strip()
    ]
    total_package_files = sum(1 for item in PACKAGE_ROOT.rglob("*") if item.is_file())
    add_check("checksums", "line_count", total_package_files - 1, len(checksum_lines))
    checksum_failures: list[str] = []
    for line in checksum_lines:
        digest, relative = line.split("  ", 1)
        path = PACKAGE_ROOT / relative
        if not path.exists() or sha256_file(path) != digest:
            checksum_failures.append(relative)
    add_check("checksums", "verification_failures", [], checksum_failures)

    contract = json.loads(CONTRACT_PATH.read_text(encoding="utf-8"))
    add_check(
        "package",
        "technical_status",
        "journal_package_completed_pending_human_review",
        contract["technical_status"],
    )
    add_check(
        "package",
        "submission_readiness",
        "blocked_by_human_and_repository_fields",
        contract["submission_readiness"],
    )
    add_check(
        "package",
        "week32_gate",
        "hold_until_week31_human_confirmation",
        contract["week32_gate"],
    )
    add_check(
        "science",
        "scientific_content_changed",
        False,
        contract["scientific_content_changed"],
    )

    with zipfile.ZipFile(ARCHIVE_PATH, "r") as archive:
        names = archive.namelist()
        bad_zip = archive.testzip()
        unsafe = [
            name
            for name in names
            if name.startswith("/") or ".." in Path(name).parts
        ]
        root_entries = {
            name.split("/", 1)[0]
            for name in names
            if "/" in name
        }
    add_check("archive", "testzip", None, bad_zip)
    add_check("archive", "unsafe_paths", [], unsafe)
    add_check("archive", "root", {"RSA_GDM_BMC_submission_v1.0"}, root_entries)
    add_check("archive", "file_count", total_package_files, len(names))

    week31_signature = PROJECT_ROOT / "docs" / "week31_signature_record.md"
    week31_acceptance = PROJECT_ROOT / "docs" / "week31_acceptance.md"
    week31_signature_text = (
        week31_signature.read_text(encoding="utf-8")
        if week31_signature.exists()
        else ""
    )
    week31_acceptance_text = (
        week31_acceptance.read_text(encoding="utf-8")
        if week31_acceptance.exists()
        else ""
    )
    future_governance_files = sorted(
        str(path.relative_to(PROJECT_ROOT))
        for pattern in (
            "week32_signature*",
            "week32_acceptance*",
            "week33_*",
        )
        for path in (PROJECT_ROOT / "docs").glob(pattern)
    )
    add_check(
        "governance",
        "week31_signature_recorded",
        True,
        (
            "W31-ACC-20261121-180900" in week31_signature_text
            and "SIGNED_AND_ACCEPTED" in week31_signature_text
        ),
    )
    add_check(
        "governance",
        "week31_acceptance_recorded",
        True,
        "completed_formally_accepted" in week31_acceptance_text,
    )
    add_check(
        "governance",
        "no_unauthorized_future_governance",
        [],
        future_governance_files,
    )

    dual_rows = build_dual_reproduction()
    add_check(
        "reproduction",
        "dual_build_failures",
        0,
        sum(row["status"] != "pass" for row in dual_rows),
    )

    write_csv_dicts(
        RESULTS_ROOT / "week31_package_validation.csv",
        ("check_id", "category", "check", "expected", "observed", "status"),
        checks,
    )

    blockers = [
        {
            "blocker_id": "W31-B01",
            "priority": "P0",
            "blocker": "Author affiliation is not confirmed",
            "required_action": "Confirm institutional affiliation and address",
        },
        {
            "blocker_id": "W31-B02",
            "priority": "P0",
            "blocker": "Data repository and persistent identifier are absent",
            "required_action": "Deposit approved processed data and obtain a DOI",
        },
        {
            "blocker_id": "W31-B03",
            "priority": "P0",
            "blocker": "Code repository and version DOI are absent",
            "required_action": "Release approved code archive and obtain a DOI",
        },
        {
            "blocker_id": "W31-B04",
            "priority": "P0",
            "blocker": "Author contribution confirmation is pending",
            "required_action": "Review and confirm the proposed contribution statement",
        },
        {
            "blocker_id": "W31-B05",
            "priority": "P0",
            "blocker": "Competing interests are unconfirmed",
            "required_action": "Provide the final competing-interest declaration",
        },
        {
            "blocker_id": "W31-B06",
            "priority": "P0",
            "blocker": "Funding is unconfirmed",
            "required_action": "Provide funding sources or confirm none",
        },
        {
            "blocker_id": "W31-B07",
            "priority": "P0",
            "blocker": "Acknowledgements are unconfirmed",
            "required_action": "Provide acknowledgements or confirm not applicable",
        },
        {
            "blocker_id": "W31-B08",
            "priority": "P0",
            "blocker": "Cover-letter approval and submission-status fields are pending",
            "required_action": "Confirm author approval and duplicate-submission status",
        },
        {
            "blocker_id": "W31-B09",
            "priority": "P1",
            "blocker": "Journal scope may exclude pooled public-data analyses",
            "required_action": "Consider a pre-submission editorial inquiry",
        },
        {
            "blocker_id": "W31-B10",
            "priority": "P1",
            "blocker": "Independent third-party statistical review is absent",
            "required_action": "Arrange external review if required by the journal or author",
        },
    ]
    write_csv_dicts(
        RESULTS_ROOT / "week31_submission_blockers.csv",
        ("blocker_id", "priority", "blocker", "required_action"),
        blockers,
    )

    failures = [row for row in checks if row["status"] != "pass"]
    print(f"Package checks: {len(checks) - len(failures)}/{len(checks)} pass")
    print(f"Dual-build artifacts: {sum(row['status'] == 'pass' for row in dual_rows)}/{len(dual_rows)} pass")
    print(f"Validation table: {RESULTS_ROOT / 'week31_package_validation.csv'}")
    if failures:
        for row in failures:
            print(
                f"FAIL {row['check_id']} {row['category']} {row['check']}: "
                f"expected={row['expected']} observed={row['observed']}"
            )
        raise SystemExit(1)
    print("Week 31 package verification passed.")
    print("Status: completed_formally_accepted")
    print("Week 32 gate: unlocked_after_week31_acceptance")


if __name__ == "__main__":
    main()
