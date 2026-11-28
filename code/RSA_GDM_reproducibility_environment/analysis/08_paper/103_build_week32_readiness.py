#!/usr/bin/env python
"""Build the Week 32 submission-readiness and response-preparation package."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import shutil
import time
import zipfile
from pathlib import Path
from typing import Iterable, Sequence


PROJECT_ROOT = Path(__file__).resolve().parents[2]
TARGET_ROOT = PROJECT_ROOT / "submission" / "week32"
ARCHIVE_PATH = (
    PROJECT_ROOT / "submission" / "RSA_GDM_week32_submission_readiness_v1.0.zip"
)
ARCHIVE_ROOT = "RSA_GDM_week32_submission_readiness_v1.0"
FIXED_ZIP_TIME = (1980, 1, 1, 0, 0, 0)
RESULTS_ROOT = PROJECT_ROOT / "results" / "tables"

HUMAN_FIELDS = (
    "institution",
    "department",
    "city",
    "postal_code",
    "country",
    "orcid",
    "author_contributions",
    "funding",
    "competing_interests",
    "acknowledgements",
    "data_repository_doi",
    "code_repository_doi",
    "apc_support",
    "submission_status",
    "author_submission_approval",
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-root", default=str(TARGET_ROOT))
    parser.add_argument("--archive-path", default=str(ARCHIVE_PATH))
    return parser.parse_args()


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8", newline="\n")


def write_csv_dicts(
    path: Path,
    fieldnames: Sequence[str],
    rows: Iterable[dict[str, object]],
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
        for row in rows:
            writer.writerow(row)


def prepare_output_root(output_root: Path) -> None:
    expected = (PROJECT_ROOT / "submission" / "week32").resolve()
    if output_root == expected:
        if output_root.exists():
            shutil.rmtree(output_root)
    elif output_root.exists() and any(output_root.iterdir()):
        raise RuntimeError(
            "Non-default output roots must be empty to avoid deleting unrelated files."
        )
    output_root.mkdir(parents=True, exist_ok=True)


def copy_documentation(output_root: Path) -> None:
    documentation = output_root / "documentation"
    documentation.mkdir(parents=True, exist_ok=True)
    names = (
        "week31_signature_record.md",
        "week31_acceptance.md",
        "week32_analysis_plan.md",
        "week32_decision_record.md",
        "week32_submission_readiness_report.md",
        "week32_human_review_checklist.md",
        "week32_package_report.md",
    )
    for name in names:
        source = PROJECT_ROOT / "docs" / name
        if not source.exists():
            raise RuntimeError(f"Missing Week 32 governance file: {name}")
        shutil.copyfile(source, documentation / name)


def build_data_candidate_manifest() -> list[dict[str, object]]:
    patterns = (
        "main_evidence_table.csv",
        "week12_*.csv",
        "week19_*.csv",
        "week20_*.csv",
        "week21_*.csv",
        "week22_*.csv",
        "week23_*.csv",
        "week24_*.csv",
        "week25_*.csv",
        "week30_*.csv",
        "week31_*.csv",
    )
    paths: set[Path] = set()
    for pattern in patterns:
        paths.update(RESULTS_ROOT.glob(pattern))
    manuscript_root = PROJECT_ROOT / "manuscript"
    for name in (
        "week30_data_dictionary.csv",
        "week30_references_verified.csv",
        "week30_supplementary_table_manifest.csv",
        "week30_supplementary_table_map.csv",
    ):
        path = manuscript_root / name
        if path.exists():
            paths.add(path)
    rows: list[dict[str, object]] = []
    for path in sorted(paths, key=lambda item: item.relative_to(PROJECT_ROOT).as_posix()):
        relative = path.relative_to(PROJECT_ROOT).as_posix()
        rows.append(
            {
                "path": relative,
                "category": (
                    "field_dictionary"
                    if "dictionary" in path.name
                    else "derived_result_or_governance_table"
                ),
                "contains_primary_public_data": "FALSE",
                "bytes": path.stat().st_size,
                "sha256": sha256_file(path),
                "release_status": "candidate_pending_owner_approval",
            }
        )
    return rows


def build_code_candidate_manifest() -> list[dict[str, object]]:
    roots = (
        PROJECT_ROOT / "analysis",
        PROJECT_ROOT / "reproducibility" / "week29",
    )
    extensions = {".r", ".py", ".ps1", ".mjs"}
    paths: set[Path] = set()
    for root in roots:
        if not root.exists():
            continue
        for path in root.rglob("*"):
            if (
                path.is_file()
                and path.suffix.lower() in extensions
                and "__pycache__" not in path.parts
            ):
                paths.add(path)
    rows: list[dict[str, object]] = []
    for path in sorted(paths, key=lambda item: item.relative_to(PROJECT_ROOT).as_posix()):
        relative = path.relative_to(PROJECT_ROOT).as_posix()
        rows.append(
            {
                "path": relative,
                "language": {
                    ".r": "R",
                    ".py": "Python",
                    ".ps1": "PowerShell",
                    ".mjs": "JavaScript",
                }[path.suffix.lower()],
                "bytes": path.stat().st_size,
                "sha256": sha256_file(path),
                "release_status": "candidate_pending_license_and_owner_approval",
            }
        )
    return rows


def build_submission_blockers() -> list[dict[str, object]]:
    source = RESULTS_ROOT / "week31_submission_blockers.csv"
    if not source.exists():
        raise RuntimeError(f"Missing Week 31 blocker register: {source}")
    rows: list[dict[str, object]] = []
    for row in csv.DictReader(source.open("r", encoding="utf-8-sig", newline="")):
        priority = row["priority"]
        rows.append(
            {
                "blocker_id": row["blocker_id"],
                "priority": priority,
                "blocker": row["blocker"],
                "required_action": row["required_action"],
                "week32_status": "open",
                "owner": "project_owner",
                "submission_gate": "hard_block" if priority == "P0" else "risk_control",
            }
        )
    return rows


def inquiry_draft() -> str:
    return """# BMC presubmission inquiry draft

**Status:** `DRAFT_NOT_SENT`
**Target journal:** BMC Pregnancy and Childbirth
**Article type:** Research article
**Required approval:** `[AUTHOR-APPROVAL-TO-BE-CONFIRMED]`

---

**Subject:** Presubmission inquiry: evidence-graded cross-tissue reanalysis of recurrent pregnancy loss and gestational diabetes

Dear Editors,

I am considering submitting the manuscript "Evidence-graded cross-tissue multi-omics analysis of recurrent pregnancy loss and gestational diabetes reveals parallel rather than shared molecular programs" as a Research article to BMC Pregnancy and Childbirth.

The study asks what currently available public molecular data can support about disease-internal programs in recurrent pregnancy loss and gestational diabetes, and whether those data establish convergence across the two conditions. Candidate features and thresholds were frozen before external disease evaluation. The manuscript reports both completed analyses and the points at which prespecified evidence thresholds were not met.

The analysis is not a meta-analysis of selected published studies and does not pool raw expression matrices across diseases. RPL and GDM are analyzed through separate disease-specific comparisons and tissues, and descriptive program overlap is not interpreted as a shared mechanism. No causal, biomarker, drug-target or clinical-management claim is made.

Would the editors advise whether this evidence-graded secondary analysis would be considered within the journal's Research article scope? I can provide the complete manuscript, supplementary files and reproducibility documentation for editorial assessment.

The author affiliation and correspondence details are recorded as `[AFFILIATION TO BE COMPLETED]`. No inquiry has been sent and no editorial response has been received.

Yours sincerely,

Jing Wang

wangjing@zgwhfe.com
"""


def author_metadata_form() -> str:
    return """# Author and submission metadata form

**Status:** `INCOMPLETE`
**Instructions:** Complete only information personally confirmed by the author. Do not infer an institution, funder, conflict, acknowledgement or identifier from public sources.

## Author identity

- Full name: Jing Wang
- Email: wangjing@zgwhfe.com
- ORCID: [TO BE COMPLETED]

## Primary affiliation

- Institution: [TO BE COMPLETED]
- Department or unit: [TO BE COMPLETED]
- City: [TO BE COMPLETED]
- Postal code: [TO BE COMPLETED]
- Country: [TO BE COMPLETED]
- Full institutional address for the title page: [TO BE COMPLETED]

## Contributions

Proposed statement for final confirmation:

> Jing Wang: conceptualization, data curation, formal analysis, investigation, methodology, project administration, validation, visualization, original drafting, and review and editing. The author reviewed all AI-assisted outputs and accepts responsibility for the work.

- Final contribution confirmation: [TO BE COMPLETED]

## Declarations

- Funding sources and grant numbers, or "none": [TO BE COMPLETED]
- Competing interests, or "none": [TO BE COMPLETED]
- Acknowledgements, or "not applicable": [TO BE COMPLETED]
- Consent for publication: Not applicable, because no individual-person data are presented.

## Repositories

- Data repository DOI: [TO BE COMPLETED]
- Code repository DOI: [TO BE COMPLETED]
- Data license: [TO BE COMPLETED]
- Code license: [TO BE COMPLETED]

## Submission authorisation

- Manuscript and cover letter approved by author: [TO BE COMPLETED]
- Duplicate-submission status checked: [TO BE COMPLETED]
- APC budget or waiver confirmed: [TO BE COMPLETED]
- Explicit decision to submit: [TO BE COMPLETED]
- Decision date: [TO BE COMPLETED]
"""


def repository_plan() -> str:
    return """# Data and code repository deposit plan

**Status:** `PLANNED_NOT_DEPOSITED`
**Approval requirement:** project owner approval before public release

---

## 1. Data deposit

### Include

- derived result tables listed in `data_release_manifest_candidate.csv`;
- data dictionary and supplementary table map;
- package contracts and verification summaries;
- a README describing source accessions, processing scope and missingness;
- software and R environment records needed to interpret outputs.

### Exclude

- controlled-access or licence-restricted raw data;
- third-party files that cannot be redistributed;
- local caches, credentials, tokens and personal information;
- temporary files or unpublished reviewer materials.

### Required before deposit

1. Approve the exact candidate file list;
2. confirm redistribution rights for every file;
3. select a data licence;
4. create a repository record with title, creators and affiliation;
5. reserve or publish a DOI;
6. test anonymous download and checksum verification.

## 2. Code deposit

Recommended route:

```text
private Git repository
  -> remove credentials and local paths
  -> add environment/setup instructions
  -> tag v1.0.0
  -> archive release in Zenodo or equivalent
  -> obtain version DOI and concept DOI
```

The release manifest candidate contains all current analysis scripts but is not yet an approved public release list. The project owner must confirm the code licence and whether historical scripts with external download locations should remain included.

### Code release must include

- frozen analysis order and entry points;
- R and Python environment records;
- expected inputs and accession identifiers;
- deterministic package verification commands;
- a statement distinguishing documented public-data reanalysis from third-party reproduction;
- AI assistance disclosure.

## 3. DOI write-back

After DOI assignment:

1. replace `[DATA-REPOSITORY-PLACEHOLDER]`;
2. replace `[CODE-REPOSITORY-PLACEHOLDER]`;
3. update the BMC manuscript, title page and repository declaration;
4. regenerate the target-journal DOCX and archive;
5. rerun the Week 31 and Week 32 verification scripts.

## 4. Current state

```text
data_deposit = not_started
code_release = not_started
data_doi = absent
code_doi = absent
public_release_authorised = false
```
"""


def zenodo_metadata() -> dict[str, object]:
    return {
        "upload_type": "dataset",
        "publication_date": "2026-11-21",
        "title": (
            "Processed results and data dictionary for an evidence-graded "
            "cross-tissue analysis of recurrent pregnancy loss and gestational "
            "diabetes"
        ),
        "creators": [
            {
                "name": "Wang, Jing",
                "affiliation": "[TO BE COMPLETED]",
                "orcid": "[TO BE COMPLETED]",
            }
        ],
        "description": (
            "Draft metadata for derived result tables, field dictionaries and "
            "verification records. Raw third-party public datasets are not "
            "redistributed. The manuscript reports disease-specific analyses and "
            "does not establish a shared RPL-GDM regulatory axis or causal mechanism."
        ),
        "access_right": "open",
        "license": "[TO BE CONFIRMED]",
        "keywords": [
            "recurrent pregnancy loss",
            "gestational diabetes mellitus",
            "multi-omics",
            "evidence grading",
            "reproducibility",
        ],
        "related_identifiers": [],
        "notes": (
            "DRAFT ONLY. Not deposited. Complete affiliation, licence, file list "
            "and project-owner approval before publication."
        ),
    }


def final_submission_checklist() -> str:
    return """# Final BMC submission checklist

**Current decision:** `submission_on_hold`

## Author and declarations

- [ ] Institution, department, city, postal code and country confirmed;
- [ ] author contribution statement approved;
- [ ] funding or no-funding statement approved;
- [ ] competing-interest statement approved;
- [ ] acknowledgements or not-applicable statement approved;
- [ ] cover letter author approval;
- [ ] duplicate-submission status confirmed.

## Repositories

- [ ] Data DOI resolves anonymously;
- [ ] Code DOI resolves anonymously;
- [ ] repository licences confirmed;
- [ ] no credentials, restricted data, caches or personal information in release;
- [ ] DOI placeholders replaced in manuscript and title page.

## Journal and files

- [ ] BMC scope inquiry sent and response recorded, if used;
- [ ] APC budget or waiver confirmed;
- [ ] manuscript_bmc.docx opens and contains the final metadata;
- [ ] cover_letter.docx contains no unresolved approval field;
- [ ] Additional_file_1.xlsx is below 20 MB and opens;
- [ ] Additional_file_2_data_dictionary.csv opens;
- [ ] Fig. 1-6 and Fig. S1-S3 upload previews are acceptable;
- [ ] line numbering and page numbering visible;
- [ ] all P0 blockers cleared.

## Final author gate

- [ ] Author explicitly approves submission;
- [ ] submission date and target journal recorded;
- [ ] no concurrent submission to another journal.
"""


def response_template() -> str:
    return """# Response-to-review template

**Status:** `TEMPLATE_ONLY_NO_REVIEW_RECEIVED`

## Review register

| ID | Reviewer comment | Evidence location | Proposed response | Action type | Scientific-boundary check | Status |
|---|---|---|---|---|---|---|
| R1-01 | [TO BE COMPLETED] | [TO BE COMPLETED] | [TO BE COMPLETED] | clarify / text / analysis / decline | [TO BE COMPLETED] | open |

## Response structure

### Comment R1-01

**Reviewer comment:** [verbatim comment]

**Response:** [point-by-point response]

**Change:** [manuscript section, line or supplementary file]

## Revision rules

1. Do not alter the candidate lock or external-validation isolation retrospectively;
2. do not promote non-significant program overlap to a shared axis;
3. do not describe MR audit, colocalization or methylation direction as causal or validated mechanism;
4. if a reviewer requests new analysis, create a separate change record and state whether it is exploratory;
5. keep the original submission, revised manuscript and point-by-point response under version control;
6. rerun package hashes and format checks after every revision.

## Boundary reminder

```text
M3 = not_met
M4 = not_met
M5 = not_met_no_program_passed_permutation_and_FDR
M6 = not_met_no_robust_colocalization
causal_claim = not_established
shared_axis_status = not_established
paper_program_language = parallel_tissue_programs
evidence_ceiling = evidence_graded_descriptive_cross_tissue_study_not_mechanistic_discovery
```
"""


def fallback_plan() -> str:
    return """# Fallback journal plan

**Trigger:** explicit BMC scope rejection, presubmission inquiry indicating lack of fit, or a post-review decision that the work cannot proceed at BMC.

## Order

1. PLOS ONE;
2. Scientific Reports;
3. a pregnancy or reproductive biology journal selected only after reviewing the actual rejection reason.

## Rules

- Do not submit to multiple journals simultaneously.
- Do not perform a new analysis solely to change the apparent result.
- Reuse the frozen scientific content and evidence boundaries.
- Adapt abstract length, declarations, reference style and file naming to the selected journal.
- Rerun similarity, author metadata, repository DOI and figure checks.
- Record the rejection/transfer rationale in the decision log.

## Expected additional adaptation

| Journal | Main expected change |
|---|---|
| PLOS ONE | Abstract and title-page format; explicit data/code availability; journal-specific cover letter |
| Scientific Reports | Shorter abstract; Introduction-Results-Discussion-Methods order; journal file checks |
| Pregnancy/reproductive journal | Scope-specific cover letter and possibly a more compact discussion |

No fallback package is generated until the trigger occurs.
"""


def submission_decision() -> str:
    return """# Final submission decision

**Decision:** `submission_on_hold`
**Decision date:** 2026-11-21
**Target journal:** BMC Pregnancy and Childbirth

## Rationale

The scientific manuscript, target-journal files and verification records are complete. Submission is blocked because author metadata and declarations are incomplete and the data and code repositories do not yet have persistent identifiers.

## Required before changing decision

```text
all P0 author metadata = complete
data DOI = resolvable
code DOI = resolvable
cover letter approval = confirmed
duplicate submission status = confirmed
APC decision = confirmed
author submission approval = confirmed
```

## Authorisation

This document does not authorise submission. A future explicit author decision and a new readiness verification are required.
"""


def package_readme(contract: dict[str, object]) -> str:
    return f"""# RSA_GDM Week 32 submission-readiness package

**Technical status:** `{contract["technical_status"]}`
**Submission decision:** `{contract["submission_decision"]}`
**Target journal:** BMC Pregnancy and Childbirth
**Upstream signature:** `W31-ACC-20261121-180900`

## Purpose

This package contains the final submission-readiness audit, presubmission inquiry draft, author metadata form, repository deposit plan, final checklist, review-response template and fallback plan.

## Important boundary

No manuscript was submitted, no inquiry was sent and no repository was published. All human metadata and repository fields remain incomplete. The package is not a submission receipt or editorial invitation.

## Contents

- `presubmission_inquiry_draft.md`
- `author_metadata_form.md`
- `repository_deposit_plan.md`
- `zenodo_metadata_draft.json`
- `final_submission_checklist.md`
- `response_to_review_template.md`
- `fallback_journal_plan.md`
- `submission_decision.md`
- `submission_blockers.csv`
- `data_release_manifest_candidate.csv`
- `code_release_manifest_candidate.csv`
- `readiness_contract.json`
- `readiness_manifest.csv`
- `checksums.sha256`
- `documentation/`

## End state

Technical preparation is complete, but submission remains blocked until all P0 metadata and repository conditions are satisfied and the author explicitly approves submission.
"""


def classify(relative: str) -> str:
    if relative.startswith("documentation/"):
        return "governance_documentation"
    if relative.endswith(".csv"):
        return "candidate_manifest_or_form"
    if relative.endswith(".json"):
        return "machine_readable_metadata"
    if relative.endswith(".md"):
        return "readiness_document"
    return "supporting_file"


def build_manifest(output_root: Path) -> list[dict[str, object]]:
    excluded = {"readiness_manifest.csv", "checksums.sha256"}
    rows: list[dict[str, object]] = []
    for path in sorted(
        (item for item in output_root.rglob("*") if item.is_file()),
        key=lambda item: item.relative_to(output_root).as_posix(),
    ):
        relative = path.relative_to(output_root).as_posix()
        if relative in excluded:
            continue
        rows.append(
            {
                "path": relative,
                "category": classify(relative),
                "bytes": path.stat().st_size,
                "sha256": sha256_file(path),
            }
        )
    write_csv_dicts(
        output_root / "readiness_manifest.csv",
        ("path", "category", "bytes", "sha256"),
        rows,
    )
    return rows


def write_checksums(output_root: Path) -> None:
    checksum_path = output_root / "checksums.sha256"
    targets = sorted(
        (
            item
            for item in output_root.rglob("*")
            if item.is_file() and item.name != checksum_path.name
        ),
        key=lambda item: item.relative_to(output_root).as_posix(),
    )
    lines = [
        f"{sha256_file(item)}  {item.relative_to(output_root).as_posix()}"
        for item in targets
    ]
    checksum_path.write_text(
        "\r\n".join(lines) + "\r\n",
        encoding="utf-8",
        newline="",
    )


def build_archive(output_root: Path, archive_path: Path) -> None:
    archive_path.parent.mkdir(parents=True, exist_ok=True)
    temporary = archive_path.with_name(f".{archive_path.name}.build")
    entries = sorted(
        (item for item in output_root.rglob("*") if item.is_file()),
        key=lambda item: item.relative_to(output_root).as_posix(),
    )
    with zipfile.ZipFile(
        temporary,
        "w",
        compression=zipfile.ZIP_DEFLATED,
        compresslevel=9,
        allowZip64=True,
    ) as archive:
        for path in entries:
            relative = path.relative_to(output_root).as_posix()
            if relative.startswith("/") or ".." in Path(relative).parts:
                raise RuntimeError(f"Unsafe archive path: {relative}")
            info = zipfile.ZipInfo(
                f"{ARCHIVE_ROOT}/{relative}",
                date_time=FIXED_ZIP_TIME,
            )
            info.compress_type = zipfile.ZIP_DEFLATED
            info.create_system = 0
            info.external_attr = 0o100644 << 16
            info.flag_bits = 0x800
            archive.writestr(info, path.read_bytes())
    for attempt in range(5):
        try:
            if archive_path.exists():
                archive_path.unlink()
            os.replace(temporary, archive_path)
            break
        except PermissionError:
            if attempt == 4:
                raise
            time.sleep(0.4 * (attempt + 1))


def main() -> None:
    args = parse_args()
    output_root = Path(args.output_root).resolve()
    archive_path = Path(args.archive_path).resolve()
    prepare_output_root(output_root)

    copy_documentation(output_root)
    write_text(output_root / "presubmission_inquiry_draft.md", inquiry_draft())
    write_text(output_root / "author_metadata_form.md", author_metadata_form())
    write_text(output_root / "repository_deposit_plan.md", repository_plan())
    write_text(
        output_root / "zenodo_metadata_draft.json",
        json.dumps(zenodo_metadata(), indent=2, ensure_ascii=True) + "\n",
    )
    write_text(
        output_root / "final_submission_checklist.md",
        final_submission_checklist(),
    )
    write_text(
        output_root / "response_to_review_template.md",
        response_template(),
    )
    write_text(output_root / "fallback_journal_plan.md", fallback_plan())
    write_text(output_root / "submission_decision.md", submission_decision())
    blocker_rows = build_submission_blockers()
    write_csv_dicts(
        output_root / "submission_blockers.csv",
        (
            "blocker_id",
            "priority",
            "blocker",
            "required_action",
            "week32_status",
            "owner",
            "submission_gate",
        ),
        blocker_rows,
    )

    data_rows = build_data_candidate_manifest()
    code_rows = build_code_candidate_manifest()
    if not data_rows:
        raise RuntimeError("No data release candidates were found.")
    if not code_rows:
        raise RuntimeError("No code release candidates were found.")
    write_csv_dicts(
        output_root / "data_release_manifest_candidate.csv",
        (
            "path",
            "category",
            "contains_primary_public_data",
            "bytes",
            "sha256",
            "release_status",
        ),
        data_rows,
    )
    write_csv_dicts(
        output_root / "code_release_manifest_candidate.csv",
        ("path", "language", "bytes", "sha256", "release_status"),
        code_rows,
    )

    week31_contract = json.loads(
        (PROJECT_ROOT / "submission" / "week31" / "package_contract.json").read_text(
            encoding="utf-8"
        )
    )
    contract = {
        "package": "RSA_GDM_week32_submission_readiness_v1.0",
        "production_date": "2026-11-21",
        "upstream_signature": "W31-ACC-20261121-180900",
        "target_journal": "BMC Pregnancy and Childbirth",
        "technical_status": "submission_readiness_package_completed_on_hold",
        "submission_decision": "submission_on_hold",
        "actual_submission_performed": False,
        "editorial_inquiry_sent": False,
        "repository_deposited": False,
        "week31_contract_hash": sha256_file(
            PROJECT_ROOT / "submission" / "week31" / "package_contract.json"
        ),
        "week31_abstract_words": week31_contract["counts"]["abstract_words"],
        "week31_references": week31_contract["counts"]["references"],
        "week31_evidence_boundary": week31_contract["evidence_boundary"],
        "counts": {
            "human_fields": len(HUMAN_FIELDS),
            "p0_blockers": sum(row["priority"] == "P0" for row in blocker_rows),
            "p1_risks": sum(row["priority"] == "P1" for row in blocker_rows),
            "submission_blockers": len(blocker_rows),
            "data_release_candidates": len(data_rows),
            "code_release_candidates": len(code_rows),
        },
        "human_fields": list(HUMAN_FIELDS),
        "required_before_submission": [
            "author affiliation",
            "author contribution confirmation",
            "funding statement",
            "competing interests",
            "acknowledgements",
            "cover letter author approval and submission status",
            "resolvable data DOI",
            "resolvable code DOI",
            "explicit author decision to submit",
        ],
    }
    write_text(
        output_root / "readiness_contract.json",
        json.dumps(contract, indent=2, ensure_ascii=True) + "\n",
    )
    write_text(output_root / "README.md", package_readme(contract))

    manifest = build_manifest(output_root)
    write_checksums(output_root)
    build_archive(output_root, archive_path)

    print(f"Readiness package: {output_root}")
    print(f"Data candidates: {len(data_rows)}")
    print(f"Code candidates: {len(code_rows)}")
    print(f"Manifest rows: {len(manifest)}")
    print("Submission decision: submission_on_hold")
    print(f"Archive: {archive_path}")


if __name__ == "__main__":
    main()
