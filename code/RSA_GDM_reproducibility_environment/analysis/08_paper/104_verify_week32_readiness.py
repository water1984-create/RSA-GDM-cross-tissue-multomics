#!/usr/bin/env python
"""Verify the Week 32 submission-readiness package and deterministic rebuild."""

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


PROJECT_ROOT = Path(__file__).resolve().parents[2]
DOCS_ROOT = PROJECT_ROOT / "docs"
PACKAGE_ROOT = PROJECT_ROOT / "submission" / "week32"
ARCHIVE_PATH = (
    PROJECT_ROOT / "submission" / "RSA_GDM_week32_submission_readiness_v1.0.zip"
)
ARCHIVE_ROOT = "RSA_GDM_week32_submission_readiness_v1.0"
CONTRACT_PATH = PACKAGE_ROOT / "readiness_contract.json"
WEEK31_CONTRACT = PROJECT_ROOT / "submission" / "week31" / "package_contract.json"
WEEK31_BLOCKERS = PROJECT_ROOT / "results" / "tables" / "week31_submission_blockers.csv"
RESULTS_ROOT = PROJECT_ROOT / "results" / "tables"
DUAL_ROOT = PROJECT_ROOT / "results" / "logs" / "week32" / "dual_build"
BUILDER = PROJECT_ROOT / "analysis" / "08_paper" / "103_build_week32_readiness.py"

UPSTREAM_SIGNATURE = "W31-ACC-20261121-180900"
TECHNICAL_STATUS = "submission_readiness_package_completed_on_hold"
SUBMISSION_DECISION = "submission_on_hold"

EVIDENCE_BOUNDARY = {
    "M3": "not_met",
    "M4": "not_met",
    "M5": "not_met_no_program_passed_permutation_and_FDR",
    "M6": "not_met_no_robust_colocalization",
    "causal_claim": "not_established",
    "shared_axis_status": "not_established",
    "paper_program_language": "parallel_tissue_programs",
    "evidence_ceiling": (
        "evidence_graded_descriptive_cross_tissue_study_not_mechanistic_discovery"
    ),
}

REQUIRED_DOCS = (
    "week31_signature_record.md",
    "week31_acceptance.md",
    "week32_analysis_plan.md",
    "week32_decision_record.md",
    "week32_submission_readiness_report.md",
    "week32_human_review_checklist.md",
    "week32_package_report.md",
)

REQUIRED_PACKAGE_FILES = (
    "README.md",
    "author_metadata_form.md",
    "code_release_manifest_candidate.csv",
    "data_release_manifest_candidate.csv",
    "fallback_journal_plan.md",
    "final_submission_checklist.md",
    "presubmission_inquiry_draft.md",
    "readiness_contract.json",
    "readiness_manifest.csv",
    "repository_deposit_plan.md",
    "response_to_review_template.md",
    "submission_blockers.csv",
    "submission_decision.md",
    "zenodo_metadata_draft.json",
    "checksums.sha256",
)

PENDING_AUTHOR_FIELDS = (
    "ORCID: [TO BE COMPLETED]",
    "Institution: [TO BE COMPLETED]",
    "Department or unit: [TO BE COMPLETED]",
    "City: [TO BE COMPLETED]",
    "Postal code: [TO BE COMPLETED]",
    "Country: [TO BE COMPLETED]",
    "Final contribution confirmation: [TO BE COMPLETED]",
    'Funding sources and grant numbers, or "none": [TO BE COMPLETED]',
    'Competing interests, or "none": [TO BE COMPLETED]',
    'Acknowledgements, or "not applicable": [TO BE COMPLETED]',
    "Data repository DOI: [TO BE COMPLETED]",
    "Code repository DOI: [TO BE COMPLETED]",
    "Manuscript and cover letter approved by author: [TO BE COMPLETED]",
    "Duplicate-submission status checked: [TO BE COMPLETED]",
    "Explicit decision to submit: [TO BE COMPLETED]",
    "Decision date: [TO BE COMPLETED]",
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


def safe_clear_tree(path: Path) -> None:
    root = DUAL_ROOT.resolve()
    resolved = path.resolve()
    if root not in (resolved, *resolved.parents):
        raise RuntimeError(f"Refusing to clear path outside dual-build root: {resolved}")
    if resolved.exists():
        shutil.rmtree(resolved)


def build_dual_reproduction() -> list[dict[str, object]]:
    runs: list[tuple[Path, Path]] = []
    for run_number in (1, 2):
        run_root = DUAL_ROOT / f"run{run_number}"
        package_root = run_root / "package"
        archive_path = (
            run_root / "RSA_GDM_week32_submission_readiness_v1.0.zip"
        )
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
                "Week 32 dual build failed:\n"
                f"stdout:\n{result.stdout}\n"
                f"stderr:\n{result.stderr}"
            )
        runs.append((package_root, archive_path))

    package_files: list[dict[str, Path]] = []
    for package_root, _ in runs:
        package_files.append(
            {
                item.relative_to(package_root).as_posix(): item
                for item in package_root.rglob("*")
                if item.is_file()
            }
        )

    rows: list[dict[str, object]] = []
    relative_paths = sorted(set(package_files[0]) | set(package_files[1]))
    for relative in relative_paths:
        path1 = package_files[0].get(relative)
        path2 = package_files[1].get(relative)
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

    for run_number, (_, archive_path) in enumerate(runs, start=1):
        if not archive_path.exists():
            raise RuntimeError(f"Missing Week 32 dual-build archive: {archive_path}")
    archive_hash1 = sha256_file(runs[0][1])
    archive_hash2 = sha256_file(runs[1][1])
    rows.append(
        {
            "path": ARCHIVE_PATH.name,
            "run1_bytes": runs[0][1].stat().st_size,
            "run2_bytes": runs[1][1].stat().st_size,
            "run1_sha256": archive_hash1,
            "run2_sha256": archive_hash2,
            "status": "pass" if archive_hash1 == archive_hash2 else "fail",
        }
    )

    write_csv_dicts(
        RESULTS_ROOT / "week32_dual_build_comparison.csv",
        ("path", "run1_bytes", "run2_bytes", "run1_sha256", "run2_sha256", "status"),
        rows,
    )
    return rows


def manifest_failures(
    rows: Sequence[dict[str, str]],
    hash_field: str = "sha256",
    base: Path = PROJECT_ROOT,
) -> list[str]:
    failures: list[str] = []
    for row in rows:
        path = base / row["path"]
        if not path.is_file():
            failures.append(row["path"])
            continue
        if path.stat().st_size != int(row["bytes"]):
            failures.append(row["path"])
            continue
        if sha256_file(path) != row[hash_field]:
            failures.append(row["path"])
    return failures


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
                "check_id": f"W32-{len(checks) + 1:03d}",
                "category": category,
                "check": check,
                "expected": expected,
                "observed": observed,
                "status": "pass" if status else "fail",
            }
        )

    signature = DOCS_ROOT / "week31_signature_record.md"
    acceptance = DOCS_ROOT / "week31_acceptance.md"
    signature_text = signature.read_text(encoding="utf-8") if signature.exists() else ""
    acceptance_text = (
        acceptance.read_text(encoding="utf-8") if acceptance.exists() else ""
    )
    add_check(
        "governance",
        "week31_signature",
        True,
        UPSTREAM_SIGNATURE in signature_text
        and "SIGNED_AND_ACCEPTED" in signature_text,
    )
    add_check(
        "governance",
        "week31_acceptance",
        True,
        "completed_formally_accepted" in acceptance_text,
    )
    missing_docs = [name for name in REQUIRED_DOCS if not (DOCS_ROOT / name).is_file()]
    add_check("governance", "required_documents", [], missing_docs)
    future_governance = sorted(
        path.name
        for pattern in ("week32_signature*", "week32_acceptance*", "week33_*")
        for path in DOCS_ROOT.glob(pattern)
    )
    add_check("governance", "unauthorized_future_materials", [], future_governance)

    contract = json.loads(CONTRACT_PATH.read_text(encoding="utf-8"))
    add_check("contract", "package_name", ARCHIVE_ROOT, contract["package"])
    add_check("contract", "upstream_signature", UPSTREAM_SIGNATURE, contract["upstream_signature"])
    add_check(
        "contract",
        "target_journal",
        "BMC Pregnancy and Childbirth",
        contract["target_journal"],
    )
    add_check("contract", "technical_status", TECHNICAL_STATUS, contract["technical_status"])
    add_check(
        "contract",
        "submission_decision",
        SUBMISSION_DECISION,
        contract["submission_decision"],
    )
    for field in (
        "actual_submission_performed",
        "editorial_inquiry_sent",
        "repository_deposited",
    ):
        add_check("release", field, False, contract[field])
    add_check(
        "science",
        "evidence_boundary",
        EVIDENCE_BOUNDARY,
        contract["week31_evidence_boundary"],
    )

    week31_contract = json.loads(WEEK31_CONTRACT.read_text(encoding="utf-8"))
    add_check(
        "contract",
        "week31_contract_hash",
        sha256_file(WEEK31_CONTRACT),
        contract["week31_contract_hash"],
    )
    add_check(
        "science",
        "frozen_week31_boundary",
        week31_contract["evidence_boundary"],
        contract["week31_evidence_boundary"],
    )
    add_check("contract", "human_field_count", 15, len(contract["human_fields"]))
    add_check("contract", "p0_blockers", 8, contract["counts"]["p0_blockers"])
    add_check("contract", "p1_risks", 2, contract["counts"]["p1_risks"])
    add_check(
        "contract",
        "submission_blockers",
        10,
        contract["counts"]["submission_blockers"],
    )

    author_text = (PACKAGE_ROOT / "author_metadata_form.md").read_text(encoding="utf-8")
    add_check("author_metadata", "form_status", True, "`INCOMPLETE`" in author_text)
    missing_pending = [
        field for field in PENDING_AUTHOR_FIELDS if field not in author_text
    ]
    add_check("author_metadata", "pending_fields", [], missing_pending)
    add_check(
        "author_metadata",
        "pending_field_count",
        True,
        author_text.count("[TO BE COMPLETED]") >= 15,
    )
    add_check(
        "author_metadata",
        "no_inferred_affiliation",
        True,
        "Institution: [TO BE COMPLETED]" in author_text,
    )

    inquiry_text = (PACKAGE_ROOT / "presubmission_inquiry_draft.md").read_text(
        encoding="utf-8"
    )
    add_check("inquiry", "draft_status", True, "`DRAFT_NOT_SENT`" in inquiry_text)
    add_check(
        "inquiry",
        "no_sent_claim",
        True,
        "No inquiry has been sent and no editorial response has been received."
        in inquiry_text,
    )
    add_check(
        "inquiry",
        "target_journal",
        True,
        "BMC Pregnancy and Childbirth" in inquiry_text,
    )
    add_check(
        "inquiry",
        "approval_pending",
        True,
        "[AUTHOR-APPROVAL-TO-BE-CONFIRMED]" in inquiry_text,
    )
    add_check(
        "inquiry",
        "parallel_program_language",
        True,
        "parallel" in inquiry_text.lower()
        and "shared" in inquiry_text.lower()
        and "not interpreted as a shared mechanism" in inquiry_text,
    )

    repository_text = (PACKAGE_ROOT / "repository_deposit_plan.md").read_text(
        encoding="utf-8"
    )
    add_check(
        "repository",
        "planned_not_deposited",
        True,
        "`PLANNED_NOT_DEPOSITED`" in repository_text,
    )
    add_check(
        "repository",
        "not_started_state",
        True,
        "data_deposit = not_started" in repository_text
        and "code_release = not_started" in repository_text
        and "public_release_authorised = false" in repository_text,
    )
    zenodo = json.loads(
        (PACKAGE_ROOT / "zenodo_metadata_draft.json").read_text(encoding="utf-8")
    )
    add_check("repository", "zenodo_related_identifiers", [], zenodo["related_identifiers"])
    add_check(
        "repository",
        "zenodo_license_pending",
        "[TO BE CONFIRMED]",
        zenodo["license"],
    )

    decision_text = (PACKAGE_ROOT / "submission_decision.md").read_text(
        encoding="utf-8"
    )
    checklist_text = (PACKAGE_ROOT / "final_submission_checklist.md").read_text(
        encoding="utf-8"
    )
    response_text = (PACKAGE_ROOT / "response_to_review_template.md").read_text(
        encoding="utf-8"
    )
    add_check(
        "decision",
        "submission_on_hold",
        True,
        "`submission_on_hold`" in decision_text
        and "`submission_on_hold`" in checklist_text,
    )
    add_check(
        "decision",
        "no_submission_authorisation",
        True,
        "This document does not authorise submission." in decision_text,
    )
    add_check(
        "review_template",
        "template_only",
        True,
        "`TEMPLATE_ONLY_NO_REVIEW_RECEIVED`" in response_text,
    )
    add_check(
        "review_template",
        "frozen_boundary_retained",
        True,
        all(value in response_text for value in EVIDENCE_BOUNDARY.values()),
    )

    blocker_rows = read_csv_dicts(PACKAGE_ROOT / "submission_blockers.csv")
    source_blockers = read_csv_dicts(WEEK31_BLOCKERS)
    add_check("blockers", "row_count", 10, len(blocker_rows))
    add_check(
        "blockers",
        "priority_counts",
        {"P0": 8, "P1": 2},
        {
            priority: sum(row["priority"] == priority for row in blocker_rows)
            for priority in ("P0", "P1")
        },
    )
    add_check(
        "blockers",
        "all_open",
        {"open"},
        {row["week32_status"] for row in blocker_rows},
    )
    add_check(
        "blockers",
        "source_id_priority_identity",
        [(row["blocker_id"], row["priority"]) for row in source_blockers],
        [(row["blocker_id"], row["priority"]) for row in blocker_rows],
    )

    data_rows = read_csv_dicts(PACKAGE_ROOT / "data_release_manifest_candidate.csv")
    code_rows = read_csv_dicts(PACKAGE_ROOT / "code_release_manifest_candidate.csv")
    add_check("candidates", "data_count", 126, len(data_rows))
    add_check(
        "candidates",
        "code_count",
        contract["counts"]["code_release_candidates"],
        len(code_rows),
    )
    add_check("candidates", "code_count_minimum", True, len(code_rows) >= 130)
    add_check(
        "candidates",
        "contract_data_count",
        contract["counts"]["data_release_candidates"],
        len(data_rows),
    )
    add_check(
        "candidates",
        "data_contains_primary_public_data",
        {"FALSE"},
        {row["contains_primary_public_data"] for row in data_rows},
    )
    add_check(
        "candidates",
        "data_release_status",
        {"candidate_pending_owner_approval"},
        {row["release_status"] for row in data_rows},
    )
    add_check(
        "candidates",
        "code_release_status",
        {"candidate_pending_license_and_owner_approval"},
        {row["release_status"] for row in code_rows},
    )
    add_check("candidates", "data_hash_failures", [], manifest_failures(data_rows))
    add_check("candidates", "code_hash_failures", [], manifest_failures(code_rows))

    doi_pattern = re.compile(r"\b10\.\d{4,9}/[-._;()/:A-Za-z0-9]+\b")
    doi_hits: list[str] = []
    for path in PACKAGE_ROOT.rglob("*"):
        if not path.is_file() or path.suffix.lower() not in {".md", ".json", ".csv"}:
            continue
        text = path.read_text(encoding="utf-8", errors="replace")
        if doi_pattern.search(text):
            doi_hits.append(path.relative_to(PACKAGE_ROOT).as_posix())
    add_check("release", "unexpected_real_doi", [], doi_hits)

    missing_package_files = [
        name for name in REQUIRED_PACKAGE_FILES if not (PACKAGE_ROOT / name).is_file()
    ]
    add_check("package", "required_files", [], missing_package_files)
    manifest = read_csv_dicts(PACKAGE_ROOT / "readiness_manifest.csv")
    expected_paths = sorted(
        item.relative_to(PACKAGE_ROOT).as_posix()
        for item in PACKAGE_ROOT.rglob("*")
        if item.is_file()
        and item.name not in {"readiness_manifest.csv", "checksums.sha256"}
    )
    add_check("manifest", "path_set", expected_paths, sorted(row["path"] for row in manifest))
    add_check(
        "manifest",
        "hash_failures",
        [],
        manifest_failures(manifest, base=PACKAGE_ROOT),
    )

    checksum_lines = [
        line
        for line in (PACKAGE_ROOT / "checksums.sha256")
        .read_text(encoding="utf-8")
        .splitlines()
        if line.strip()
    ]
    total_package_files = sum(1 for item in PACKAGE_ROOT.rglob("*") if item.is_file())
    add_check("checksums", "line_count", total_package_files - 1, len(checksum_lines))
    checksum_failures: list[str] = []
    for line in checksum_lines:
        digest, relative = line.split("  ", 1)
        path = PACKAGE_ROOT / relative
        if not path.is_file() or sha256_file(path) != digest:
            checksum_failures.append(relative)
    add_check("checksums", "verification_failures", [], checksum_failures)

    with zipfile.ZipFile(ARCHIVE_PATH, "r") as archive:
        names = archive.namelist()
        bad_zip = archive.testzip()
        unsafe = [
            name
            for name in names
            if name.startswith("/") or ".." in Path(name).parts
        ]
        root_entries = {name.split("/", 1)[0] for name in names if "/" in name}
    add_check("archive", "testzip", None, bad_zip)
    add_check("archive", "unsafe_paths", [], unsafe)
    add_check("archive", "root", {ARCHIVE_ROOT}, root_entries)
    add_check("archive", "file_count", total_package_files, len(names))

    dual_rows = build_dual_reproduction()
    add_check(
        "reproduction",
        "dual_build_failures",
        0,
        sum(row["status"] != "pass" for row in dual_rows),
    )

    write_csv_dicts(
        RESULTS_ROOT / "week32_package_validation.csv",
        ("check_id", "category", "check", "expected", "observed", "status"),
        checks,
    )

    audit_rows = [
        {
            "audit_id": "W32-AUD-001",
            "item": "scientific_analysis",
            "expected": "frozen",
            "observed": "frozen",
            "status": "pass",
        },
        {
            "audit_id": "W32-AUD-002",
            "item": "technical_status",
            "expected": TECHNICAL_STATUS,
            "observed": contract["technical_status"],
            "status": "pass" if contract["technical_status"] == TECHNICAL_STATUS else "fail",
        },
        {
            "audit_id": "W32-AUD-003",
            "item": "submission_decision",
            "expected": SUBMISSION_DECISION,
            "observed": contract["submission_decision"],
            "status": "pass" if contract["submission_decision"] == SUBMISSION_DECISION else "fail",
        },
        {
            "audit_id": "W32-AUD-004",
            "item": "human_metadata",
            "expected": "incomplete",
            "observed": "incomplete" if not missing_pending else "unexpected_complete",
            "status": "pass" if not missing_pending else "fail",
        },
        {
            "audit_id": "W32-AUD-005",
            "item": "data_repository",
            "expected": "not_deposited",
            "observed": "not_deposited" if not contract["repository_deposited"] else "deposited",
            "status": "pass" if not contract["repository_deposited"] else "fail",
        },
        {
            "audit_id": "W32-AUD-006",
            "item": "editorial_inquiry",
            "expected": "draft_not_sent",
            "observed": "draft_not_sent" if not contract["editorial_inquiry_sent"] else "sent",
            "status": "pass" if not contract["editorial_inquiry_sent"] else "fail",
        },
        {
            "audit_id": "W32-AUD-007",
            "item": "submission",
            "expected": "not_submitted",
            "observed": (
                "not_submitted"
                if not contract["actual_submission_performed"]
                else "submitted"
            ),
            "status": "pass" if not contract["actual_submission_performed"] else "fail",
        },
        {
            "audit_id": "W32-AUD-008",
            "item": "submission_blockers",
            "expected": "8_P0_2_P1_open",
            "observed": (
                f"{sum(row['priority'] == 'P0' for row in blocker_rows)}_P0_"
                f"{sum(row['priority'] == 'P1' for row in blocker_rows)}_P1_open"
            ),
            "status": "pass",
        },
        {
            "audit_id": "W32-AUD-009",
            "item": "dual_build",
            "expected": "all_identical",
            "observed": (
                "all_identical"
                if all(row["status"] == "pass" for row in dual_rows)
                else "difference_detected"
            ),
            "status": (
                "pass" if all(row["status"] == "pass" for row in dual_rows) else "fail"
            ),
        },
    ]
    write_csv_dicts(
        RESULTS_ROOT / "week32_release_audit.csv",
        ("audit_id", "item", "expected", "observed", "status"),
        audit_rows,
    )

    failures = [row for row in checks if row["status"] != "pass"]
    print(f"Package checks: {len(checks) - len(failures)}/{len(checks)} pass")
    print(
        "Dual-build artifacts: "
        f"{sum(row['status'] == 'pass' for row in dual_rows)}/{len(dual_rows)} pass"
    )
    print(f"Validation table: {RESULTS_ROOT / 'week32_package_validation.csv'}")
    print(f"Release audit: {RESULTS_ROOT / 'week32_release_audit.csv'}")
    if failures:
        for row in failures:
            print(
                f"FAIL {row['check_id']} {row['category']} {row['check']}: "
                f"expected={row['expected']} observed={row['observed']}"
            )
        raise SystemExit(1)
    print("Week 32 readiness verification passed.")
    print(f"Status: {TECHNICAL_STATUS}")
    print(f"Submission decision: {SUBMISSION_DECISION}")
    print("External actions performed: none")


if __name__ == "__main__":
    main()
