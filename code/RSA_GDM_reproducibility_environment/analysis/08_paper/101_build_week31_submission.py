#!/usr/bin/env python
"""Build the Week 31 BMC Pregnancy and Childbirth submission package."""

from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
import os
import re
import shutil
import time
import zipfile
from pathlib import Path
from types import ModuleType
from typing import Iterable, Sequence

from docx import Document
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Pt
from PIL import Image


PROJECT_ROOT = Path(__file__).resolve().parents[2]
SOURCE_ROOT = PROJECT_ROOT / "submission" / "week30"
TARGET_ROOT = PROJECT_ROOT / "submission" / "week31"
ARCHIVE_PATH = PROJECT_ROOT / "submission" / "RSA_GDM_BMC_submission_v1.0.zip"
RESULTS_TABLE_ROOT = PROJECT_ROOT / "results" / "tables"
WEEK31_DATE = "2026-11-21"
FIXED_ZIP_TIME = (1980, 1, 1, 0, 0, 0)
ARCHIVE_ROOT = "RSA_GDM_BMC_submission_v1.0"
ENVIRONMENT_ROOT = PROJECT_ROOT / "reproducibility" / "environment_2026-11-28"

TITLE = (
    "Evidence-graded cross-tissue multi-omics analysis of recurrent pregnancy "
    "loss and gestational diabetes reveals parallel rather than shared "
    "molecular programs"
)

ABSTRACT = """**Background:** Recurrent pregnancy loss (RPL) and gestational diabetes mellitus (GDM) occur at different pregnancy stages and in different tissues, yet both are discussed through overlapping inflammatory, metabolic and placental programs. Whether public molecular data support a shared regulatory architecture remains uncertain.

**Methods:** We performed a prespecified, evidence-graded secondary analysis of public transcriptomic, single-cell, methylation, eQTL and GWAS data. RPL discovery used endometrium from GSE165004 (24 controls, 24 RPL), with GSE183555 and GSE65099 as external cohorts. GDM discovery used placenta from GSE203346 (41 donors), with GSE70493 as the only independent external expression cohort. Candidate features and thresholds were frozen before external disease results were evaluated. Analyses included differential expression, pathways, co-expression programs, donor-level single-cell pseudobulk, same-donor expression-methylation data, external methylation, exact-key program comparison with 10,000 matched permutations, an exploratory Mendelian randomization audit and restricted colocalization.

**Results:** RPL discovery identified 950 primary-threshold and 80 strict-core genes. Only 9 of 46 evaluable strict-core genes retained the frozen direction in both external cohorts (19.6%); nine features met a candidate-level meta rule, but disease-level replication was not established. GDM had no gene-level candidate among 38,109 tested genes (minimum false discovery rate [FDR] 0.6983111) and 38 exploratory programs; GSE70493 provided only single-cohort directional support. Single-cell analyses produced 21 exploratory RPL and 10 GDM models without stable localization. In GDM, 1,092 direct cis expression-methylation pairs across 67 genes showed no formal coupling. External methylation showed aggregate CpG direction agreement (268/481; 55.7%; P=0.0137) without stable differentially methylated positions. Two exact-key programs overlapped descriptively, but neither passed matched permutation and FDR control (both empirical FDR 0.629637). The Mendelian randomization audit found three independent instruments against a prespecified minimum of five, and the full outcome file was not evaluable. Among 45 colocalization-evaluable RPL candidates, maximum primary PP.H4 was 0.047776.

**Conclusions:** Public data support disease-internal discovery and evidence grading, but not a shared RPL-GDM regulatory axis, causal or stable cell-type mechanism, expression-methylation coupling, clinical biomarker or drug target. Findings indicate parallel tissue programs and provide a reproducible basis for studies using common tissues, additional cohorts and targeted experiments."""

KEYWORDS = (
    "recurrent pregnancy loss; gestational diabetes mellitus; multi-omics; "
    "evidence grading; external replication; single-cell RNA sequencing; "
    "DNA methylation; colocalization"
)

METHODS_SOFTWARE = """### Software and package versions

Analyses were performed in R 4.5.3 under Bioconductor 3.22. Core package versions were limma 3.66.0, fgsea 1.36.2, WGCNA 1.74, edgeR 4.8.2, coloc 5.2.3, org.Hs.eg.db 3.22.0, TxDb.Hsapiens.UCSC.hg19.knownGene 3.22.1, hta20transcriptcluster.db 8.8.0, ggplot2 4.0.3 and digest 0.6.39. The complete R and Bioconductor package inventory, including transitive dependencies, package library paths and the `sessionInfo()` record, is provided in Additional file 3."""

DATA_AVAILABILITY_BMC = """All datasets analysed in this study are publicly available. Transcriptomic and DNA methylation datasets are available from NCBI GEO under accessions GSE165004, GSE183555, GSE65099, GSE203346, GSE70493, GSE214607, GSE173193, GSE203169, GSE198700, GSE43256, GSE113600 and GSE200659. Genetic summary statistics are available from the GWAS Catalog under GCST90841456 and GCST011887, and uterus eQTL summary statistics are available from the eQTL Catalogue under QTD000346. The Japanese hum0197 outcome resource was audited but was not available as a complete summary-statistic file and was therefore not used for a primary Mendelian randomization estimate.

Processed result tables, the data dictionary, input manifests, checksums and verification records generated in this study are available from the corresponding author on reasonable request. A versioned public data archive is pending at [DATA-REPOSITORY-URL-PENDING] under [DATA-DOI-PENDING], release v1.0.0. Source datasets remain subject to the terms of use of their original repositories and are not redistributed here."""

CODE_AVAILABILITY_BMC = """### Code availability

Analysis scripts, the frozen analysis order, R environment records, the verbatim `sessionInfo()` output and verification commands are provided in Additional file 3 and are available from the corresponding author on reasonable request. A versioned public code archive is pending at [CODE-REPOSITORY-URL-PENDING] under [CODE-DOI-PENDING], release v1.0.0."""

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

JOURNAL_ABBREVIATIONS = {
    "Human Reproduction Open": "Hum Reprod Open",
    "Journal of Reproductive Immunology": "J Reprod Immunol",
    "Current Opinion in Biotechnology": "Curr Opin Biotechnol",
    "Nucleic Acids Research": "Nucleic Acids Res",
    "Proceedings of the National Academy of Sciences of the United States of America": (
        "Proc Natl Acad Sci U S A"
    ),
    "Nature Communications": "Nat Commun",
    "PLoS Genetics": "PLoS Genet",
    "Nature Genetics": "Nat Genet",
    "PLoS Medicine": "PLoS Med",
    "Communications Biology": "Commun Biol",
    "Scientific Reports": "Sci Rep",
    "Nature Reviews Endocrinology": "Nat Rev Endocrinol",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--output-root",
        default=str(TARGET_ROOT),
        help="Destination for the Week 31 journal package.",
    )
    parser.add_argument(
        "--archive-path",
        default=str(ARCHIVE_PATH),
        help="Deterministic journal package ZIP.",
    )
    return parser.parse_args()


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def sha256_bytes(payload: bytes) -> str:
    return hashlib.sha256(payload).hexdigest().upper()


def read_csv_dicts(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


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


def load_week30_builder() -> ModuleType:
    script = PROJECT_ROOT / "analysis" / "08_paper" / "98_build_week30_production.py"
    spec = importlib.util.spec_from_file_location("rsa_gdm_week30_builder", script)
    if spec is None or spec.loader is None:
        raise RuntimeError("Could not load the Week 30 DOCX and OpenXML helpers.")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def section(text: str, heading: str) -> str:
    match = re.search(
        rf"(?ms)^## {re.escape(heading)}\s*\r?\n(.*?)(?=^## |\Z)",
        text,
    )
    if not match:
        raise RuntimeError(f"Missing source section: {heading}")
    return match.group(1).strip()


def word_count(text: str) -> int:
    plain = re.sub(r"\*\*", "", text)
    return len(re.findall(r"\b[\w'-]+\b", plain))


def format_references(reference_body: str) -> tuple[str, list[dict[str, str]]]:
    rows: list[dict[str, str]] = []
    transformed_lines: list[str] = []
    for line in reference_body.splitlines():
        match = re.match(r"^(\d+)\.\s+(.+)$", line.strip())
        if not match:
            continue
        number = match.group(1)
        reference = match.group(2).strip()
        for full_name, abbreviation in JOURNAL_ABBREVIATIONS.items():
            reference = reference.replace(full_name, abbreviation)
        transformed_lines.append(f"{number}. {reference}")
        rows.append(
            {
                "number": number,
                "style": "Vancouver_approximate_BMC",
                "reference": reference,
                "source_verification": "manuscript/week30_references_verified.csv",
            }
        )
    if len(rows) != 21:
        raise RuntimeError(f"Expected 21 references, observed {len(rows)}.")
    return "\n".join(transformed_lines), rows


def pixel_hash(image: Image.Image) -> str:
    header = f"{image.mode}|{image.width}x{image.height}|".encode("ascii")
    return sha256_bytes(header + image.tobytes())


def build_figure_copies(output_root: Path) -> list[dict[str, object]]:
    figure_root = output_root / "figures"
    figure_root.mkdir(parents=True, exist_ok=True)
    rows: list[dict[str, object]] = []
    for source_name, target_name in FIGURES.items():
        source = SOURCE_ROOT / "figures" / source_name
        target = figure_root / target_name
        with Image.open(source) as image:
            source_hash = pixel_hash(image)
            image.save(target, format="PNG", dpi=(300, 300))
        with Image.open(target) as rendered:
            target_hash = pixel_hash(rendered)
            dpi = rendered.info.get("dpi")
            if source_hash != target_hash:
                raise RuntimeError(f"Pixel content changed: {source_name}")
            if not dpi or any(abs(float(value) - 300.0) > 0.5 for value in dpi):
                raise RuntimeError(f"Could not apply 300 DPI metadata: {target_name}")
            rows.append(
                {
                    "source_file": source_name,
                    "target_file": target_name,
                    "width": rendered.width,
                    "height": rendered.height,
                    "dpi_x": float(dpi[0]),
                    "dpi_y": float(dpi[1]),
                    "pixel_sha256": target_hash,
                    "pixel_match": "TRUE",
                }
            )
    return rows


def build_target_manuscript(source_text: str, output_path: Path) -> None:
    if word_count(ABSTRACT) > 350:
        raise RuntimeError("BMC abstract exceeds 350 words.")

    background = section(source_text, "Introduction")
    methods = section(source_text, "Methods")
    results = section(source_text, "Results")
    discussion = section(source_text, "Discussion")
    limitations = section(source_text, "Limitations")
    conclusions = section(source_text, "Conclusion")
    figure_legends = section(source_text, "Figure Legends")
    ethics = section(source_text, "Ethics Statement")
    contributions = section(source_text, "Author Contributions")
    competing = section(source_text, "Competing Interests")
    funding = section(source_text, "Funding")
    acknowledgements = section(source_text, "Acknowledgements")
    references = section(source_text, "References")
    formatted_references, reference_rows = format_references(references)

    abbreviation_lines = [
        "CpG: cytosine-phosphate-guanine dinucleotide",
        "eQTL: expression quantitative trait locus",
        "eQTM: expression quantitative trait methylation",
        "FDR: false discovery rate",
        "GDM: gestational diabetes mellitus",
        "GEO: Gene Expression Omnibus",
        "GWAS: genome-wide association study",
        "MR: Mendelian randomization",
        "PP.H4: posterior probability of a shared causal variant",
        "RPL: recurrent pregnancy loss",
        "RRBS: reduced representation bisulfite sequencing",
    ]

    target = f"""# {TITLE}

**Running title:** Parallel tissue programs in RPL and GDM

**Author:** Jing Wang^1,\\*
**Affiliation:** ^1 [AFFILIATION TO BE COMPLETED]
**Correspondence:** wangjing@zgwhfe.com
**Manuscript version:** v1.0, BMC Pregnancy and Childbirth adaptation
**Production date:** {WEEK31_DATE}
**Status:** `journal_package_completed_pending_human_review`

## Abstract

{ABSTRACT}

**Keywords:** {KEYWORDS}

## Background

{background}

## Methods

{methods}

{METHODS_SOFTWARE}

### Use of large language model assistance

OpenAI Codex/ChatGPT was used as an AI research assistant for code drafting and execution support, reproducibility checks, result organization and language editing. Jing Wang reviewed all generated outputs, made the scientific decisions and accepts responsibility for the integrity of the work. The AI system is not an author and did not provide independent peer review.

## Results

{results}

## Discussion

{discussion}

### Limitations

{limitations}

## Conclusions

{conclusions}

## Figure Legends

{figure_legends}

## List of abbreviations

{os.linesep.join(f"- {line}" for line in abbreviation_lines)}

## Declarations

### Ethics approval and consent to participate

{ethics}

### Consent for publication

Not applicable. This study used de-identified public data and contains no individual person's data, images or videos.

### Availability of data and materials

{DATA_AVAILABILITY_BMC}

{CODE_AVAILABILITY_BMC}

### Competing interests

{competing}

### Funding

{funding}

### Authors' contributions

{contributions}

### Acknowledgements

{acknowledgements}

## Additional files

**Additional file 1: Supplementary Tables S1-S18.** XLSX. Thirty-one worksheets containing the frozen supplementary tables and field-level source mappings.

**Additional file 2: Supplementary Data Dictionary.** CSV. Observation units, field roles, missingness and interpretation boundaries for all 31 worksheets.

**Additional file 3: Code and reproducibility environment.** ZIP. Analysis scripts, frozen analysis order, complete R package inventory, package library paths, verbatim `sessionInfo()` output and environment reconstruction scripts.

## References

References are numbered in order of first citation. Identifiers were verified on {WEEK31_DATE} against PubMed or Crossref; journal names were abbreviated for the target-journal adaptation without changing bibliographic identity.

{formatted_references}
"""
    output_path.write_text(target, encoding="utf-8", newline="\n")
    write_csv_dicts(
        output_path.parent / "references_bmc.csv",
        ("number", "style", "reference", "source_verification"),
        reference_rows,
    )


def add_line_numbers(document: Document) -> None:
    for section_obj in document.sections:
        properties = section_obj._sectPr
        for existing in properties.findall(qn("w:lnNumType")):
            properties.remove(existing)
        line_numbers = OxmlElement("w:lnNumType")
        line_numbers.set(qn("w:countBy"), "1")
        line_numbers.set(qn("w:restart"), "continuous")
        line_numbers.set(qn("w:distance"), "360")
        properties.append(line_numbers)


def configure_manuscript_docx(path: Path) -> None:
    document = Document(path)
    add_line_numbers(document)
    for paragraph in document.paragraphs:
        if paragraph.style.name in {"Title", "Heading 1", "Heading 2"}:
            continue
        paragraph.paragraph_format.line_spacing = 2.0
    for style_name in ("Normal", "List Bullet"):
        style = document.styles[style_name]
        style.paragraph_format.line_spacing = 2.0
    document.core_properties.title = TITLE
    document.core_properties.subject = "BMC Pregnancy and Childbirth submission adaptation"
    document.core_properties.author = "Jing Wang"
    document.core_properties.last_modified_by = "Jing Wang"
    document.core_properties.comments = (
        "Week 31 target-journal package completed pending human review."
    )
    document.save(path)


def build_cover_letter() -> str:
    return f"""# Cover letter

**Date:** {WEEK31_DATE}

**To:** The Editor, BMC Pregnancy and Childbirth

Dear Editor,

We request consideration of our manuscript, "{TITLE}," as a Research article in BMC Pregnancy and Childbirth.

The study asks what currently available public molecular data can support about disease-internal programs in recurrent pregnancy loss (RPL) and gestational diabetes mellitus (GDM), and whether those data establish convergence across the two conditions. We used a prespecified evidence framework, froze candidate features and thresholds before external disease evaluation, and report both completed analyses and the points at which evidence thresholds were not met. The manuscript describes parallel tissue programs rather than an established shared regulatory axis and does not make causal, biomarker, drug-target or clinical-management claims.

We believe the work fits the journal's interest in pregnancy-related computational research and transparent reporting. The analysis does not pool raw expression matrices across RPL and GDM, does not construct a combined disease case-control sample, and does not treat descriptive program overlap as mechanism. Separate tissues and independent disease-specific comparisons are preserved throughout.

Publication and duplicate-submission status are recorded as [SUBMISSION-STATUS-TO-BE-CONFIRMED]. The sole author's final approval is recorded as [AUTHOR-APPROVAL-TO-BE-CONFIRMED]. Competing interests are recorded as [COMPETING-INTERESTS-TO-BE-CONFIRMED].

The public source datasets are identified by accession in the manuscript. Processed results and code are subject to the approved repository records [DATA-REPOSITORY-URL-PENDING], [DATA-DOI-PENDING], [CODE-REPOSITORY-URL-PENDING] and [CODE-DOI-PENDING]. Additional file 1 contains Supplementary Tables S1-S18, Additional file 2 contains the field-level data dictionary, and Additional file 3 contains the R environment records and reproduction scripts.

No reviewer names are suggested because reviewer identities and institutional addresses have not been independently verified for this submission.

Yours sincerely,

Jing Wang

Correspondence: wangjing@zgwhfe.com
"""


def build_cover_letter_docx(markdown_text: str, output_path: Path) -> None:
    document = Document()
    normal = document.styles["Normal"]
    normal.font.name = "Arial"
    normal.font.size = Pt(11)
    normal.paragraph_format.line_spacing = 1.15
    normal.paragraph_format.space_after = Pt(8)
    for paragraph_text in markdown_text.split("\n\n"):
        stripped = paragraph_text.strip()
        if not stripped:
            continue
        if stripped.startswith("# "):
            paragraph = document.add_paragraph()
            run = paragraph.add_run(stripped[2:].strip())
            run.bold = True
            run.font.size = Pt(16)
        else:
            paragraph = document.add_paragraph()
            paragraph.add_run(stripped.replace("**", ""))
    document.core_properties.title = "Cover letter"
    document.core_properties.author = "Jing Wang"
    document.core_properties.comments = (
        "Draft for human confirmation; not final submission approval."
    )
    document.save(output_path)


def build_title_page(output_path: Path, abstract_words: int) -> None:
    text = f"""# Title page

**Title:** {TITLE}

**Running title:** Parallel tissue programs in RPL and GDM

**Author:** Jing Wang

**Affiliation:** [AFFILIATION TO BE COMPLETED]

**Corresponding author:** Jing Wang

**Email:** wangjing@zgwhfe.com

**Target journal:** BMC Pregnancy and Childbirth

**Article type:** Research article

**Keywords:** {KEYWORDS}

**Abstract word count:** {abstract_words}

**Main text word count:** Calculated in the machine-readable package contract.

**Trial registration:** Not applicable; this is a secondary analysis of public data.

**Repository status:** Data and code archive identifiers remain pending project-owner approval.
"""
    output_path.write_text(text, encoding="utf-8", newline="\n")


def build_environment_archive(output_path: Path) -> None:
    entries: list[tuple[Path, str]] = []
    for path in ENVIRONMENT_ROOT.rglob("*"):
        if path.is_file():
            relative = path.relative_to(ENVIRONMENT_ROOT).as_posix()
            entries.append(
                (path, f"RSA_GDM_reproducibility_environment/{relative}")
            )
    for path in (PROJECT_ROOT / "analysis").rglob("*"):
        if "__pycache__" in path.parts or path.suffix == ".pyc" or not path.is_file():
            continue
        relative = path.relative_to(PROJECT_ROOT).as_posix()
        entries.append((path, f"RSA_GDM_reproducibility_environment/{relative}"))
    entries.sort(key=lambda item: item[1])
    required = {
        "RSA_GDM_reproducibility_environment/README.md",
        "RSA_GDM_reproducibility_environment/analysis/08_paper/101_build_week31_submission.py",
        "RSA_GDM_reproducibility_environment/analysis/08_paper/102_verify_week31_submission.py",
        "RSA_GDM_reproducibility_environment/analysis_R_packages_2026-11-28.csv",
        "RSA_GDM_reproducibility_environment/bootstrap_analysis_environment.R",
        "RSA_GDM_reproducibility_environment/capture_R_session_info.R",
        "RSA_GDM_reproducibility_environment/installed_R_packages_2026-11-28.csv",
        "RSA_GDM_reproducibility_environment/sessionInfo_R-4.5.3_2026-11-28.txt",
    }
    missing = sorted(required - {archive_name for _, archive_name in entries})
    if missing:
        raise RuntimeError(
            "The reproducibility environment is incomplete: " + ", ".join(missing)
        )
    with zipfile.ZipFile(
        output_path,
        "w",
        compression=zipfile.ZIP_DEFLATED,
        compresslevel=9,
        allowZip64=True,
    ) as archive:
        for path, archive_name in entries:
            info = zipfile.ZipInfo(
                archive_name,
                date_time=FIXED_ZIP_TIME,
            )
            info.compress_type = zipfile.ZIP_DEFLATED
            info.create_system = 0
            info.external_attr = 0o100644 << 16
            info.flag_bits = 0x800
            archive.writestr(info, path.read_bytes())


def package_readme(contract: dict[str, object]) -> str:
    return f"""# RSA_GDM BMC submission package v1.0

**Target journal:** BMC Pregnancy and Childbirth
**Target article type:** Research article
**Technical status:** `{contract["technical_status"]}`
**Submission readiness:** `{contract["submission_readiness"]}`
**Week 32 gate:** `hold_until_week31_human_confirmation`

## Journal upload candidates

- `manuscript_bmc.docx`
- `cover_letter.docx`
- `Additional_file_1.xlsx`
- `Additional_file_2_data_dictionary.csv`
- `Additional_file_3_reproducibility_environment.zip`
- `figures/Fig1.png` through `figures/Fig6.png`
- `figures/FigS1.png` through `figures/FigS3.png`

## Internal production files

- `manuscript_bmc.md`
- `title_page.md`
- `references_bmc.csv`
- `journal_submission_manifest.csv`
- `package_contract.json`
- `checksums.sha256`
- `documentation/`

## Important boundary

This is a target-journal adaptation, not final submission approval. The manuscript and
cover letter retain human-confirmation fields for affiliation, author approval,
submission status, competing interests, funding, acknowledgements, contributions,
data and code repository URLs and data and code DOIs. The unresolved tokens are
`[DATA-REPOSITORY-URL-PENDING]`, `[DATA-DOI-PENDING]`,
`[CODE-REPOSITORY-URL-PENDING]` and `[CODE-DOI-PENDING]`.

The scientific content remains that of the accepted Week 30 v1.0 package. The package
does not establish a shared RPL-GDM regulatory axis, causal mechanism, stable
cell-type mechanism, expression-methylation coupling, clinical biomarker or drug
target.
"""


def copy_documentation(output_root: Path) -> None:
    documentation = output_root / "documentation"
    documentation.mkdir(parents=True, exist_ok=True)
    names = (
        "week30_signature_record.md",
        "week30_acceptance.md",
        "week31_analysis_plan.md",
        "week31_decision_record.md",
        "week31_journal_selection.md",
        "week31_internal_review.md",
        "week31_human_review_checklist.md",
        "week31_package_report.md",
    )
    for name in names:
        source = PROJECT_ROOT / "docs" / name
        if source.exists():
            shutil.copyfile(source, documentation / name)


def classify(relative: str) -> tuple[str, str]:
    if relative.startswith("figures/"):
        return "figure", "TRUE"
    if relative == "manuscript_bmc.docx":
        return "editable_manuscript", "TRUE"
    if relative == "cover_letter.docx":
        return "cover_letter", "TRUE"
    if relative.startswith("Additional_file_"):
        return "additional_file", "TRUE"
    if relative in {"manuscript_bmc.md", "title_page.md", "references_bmc.csv"}:
        return "source_or_internal", "FALSE"
    if relative.startswith("documentation/"):
        return "documentation", "FALSE"
    return "package_metadata", "FALSE"


def build_manifest(output_root: Path) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    excluded = {"journal_submission_manifest.csv", "checksums.sha256"}
    for path in sorted(
        (item for item in output_root.rglob("*") if item.is_file()),
        key=lambda item: item.relative_to(output_root).as_posix(),
    ):
        relative = path.relative_to(output_root).as_posix()
        if relative in excluded:
            continue
        category, upload_candidate = classify(relative)
        rows.append(
            {
                "path": relative,
                "category": category,
                "journal_upload_candidate": upload_candidate,
                "bytes": path.stat().st_size,
                "sha256": sha256_file(path),
            }
        )
    write_csv_dicts(
        output_root / "journal_submission_manifest.csv",
        ("path", "category", "journal_upload_candidate", "bytes", "sha256"),
        rows,
    )
    return rows


def write_checksums(output_root: Path) -> Path:
    path = output_root / "checksums.sha256"
    targets = sorted(
        (
            item
            for item in output_root.rglob("*")
            if item.is_file() and item.name != path.name
        ),
        key=lambda item: item.relative_to(output_root).as_posix(),
    )
    lines = [
        f"{sha256_file(item)}  {item.relative_to(output_root).as_posix()}"
        for item in targets
    ]
    path.write_text("\r\n".join(lines) + "\r\n", encoding="utf-8", newline="")
    return path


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


def prepare_output_root(output_root: Path) -> None:
    expected = (PROJECT_ROOT / "submission" / "week31").resolve()
    if output_root == expected:
        if output_root.exists():
            shutil.rmtree(output_root)
    elif output_root.exists() and any(output_root.iterdir()):
        raise RuntimeError(
            "Non-default output roots must be empty to avoid deleting unrelated files."
        )
    output_root.mkdir(parents=True, exist_ok=True)


def main() -> None:
    args = parse_args()
    output_root = Path(args.output_root).resolve()
    archive_path = Path(args.archive_path).resolve()
    prepare_output_root(output_root)

    source_manuscript = SOURCE_ROOT / "manuscript_v1.0.md"
    if not source_manuscript.exists():
        raise RuntimeError("The accepted Week 30 manuscript is missing.")
    source_text = source_manuscript.read_text(encoding="utf-8")

    manuscript_md = output_root / "manuscript_bmc.md"
    build_target_manuscript(source_text, manuscript_md)
    build_title_page(output_root / "title_page.md", word_count(ABSTRACT))

    cover_letter_text = build_cover_letter()
    (output_root / "cover_letter.md").write_text(
        cover_letter_text,
        encoding="utf-8",
        newline="\n",
    )
    build_cover_letter_docx(cover_letter_text, output_root / "cover_letter.docx")

    week30 = load_week30_builder()
    manuscript_docx = output_root / "manuscript_bmc.docx"
    week30.build_docx(manuscript_md, manuscript_docx)
    configure_manuscript_docx(manuscript_docx)
    week30.normalize_openxml(manuscript_docx)
    week30.normalize_openxml(output_root / "cover_letter.docx")

    shutil.copyfile(
        SOURCE_ROOT / "supplementary_tables.xlsx",
        output_root / "Additional_file_1.xlsx",
    )
    shutil.copyfile(
        SOURCE_ROOT / "data_dictionary.csv",
        output_root / "Additional_file_2_data_dictionary.csv",
    )
    build_environment_archive(
        output_root / "Additional_file_3_reproducibility_environment.zip"
    )

    figure_rows = build_figure_copies(output_root)
    write_csv_dicts(
        PROJECT_ROOT / "results" / "tables" / "week31_figure_adaptation.csv",
        (
            "source_file",
            "target_file",
            "width",
            "height",
            "dpi_x",
            "dpi_y",
            "pixel_sha256",
            "pixel_match",
        ),
        figure_rows,
    )

    copy_documentation(output_root)
    data_dictionary_rows = read_csv_dicts(
        output_root / "Additional_file_2_data_dictionary.csv"
    )
    main_text_match = re.search(
        r"(?ms)^## Background\s+(.*?)^## References\s+",
        manuscript_md.read_text(encoding="utf-8"),
    )
    if not main_text_match:
        raise RuntimeError("Could not calculate main text word count.")
    main_words = word_count(main_text_match.group(1))

    contract = {
        "package": "RSA_GDM_BMC_submission_v1.0",
        "target_journal": "BMC Pregnancy and Childbirth",
        "target_article_type": "Research article",
        "production_date": WEEK31_DATE,
        "upstream_signature": "W30-ACC-20261121-175732",
        "technical_status": "journal_package_completed_pending_human_review",
        "submission_readiness": "blocked_by_human_and_repository_fields",
        "week32_gate": "hold_until_week31_human_confirmation",
        "scientific_content_changed": False,
        "cover_letter_status": "draft_pending_author_approval",
        "independent_peer_review_completed": False,
        "counts": {
            "abstract_words": word_count(ABSTRACT),
            "main_text_words": main_words,
            "references": 21,
            "main_figures": 6,
            "supplementary_figures": 3,
            "supplementary_worksheets": 31,
            "data_dictionary_fields": len(data_dictionary_rows),
        },
        "evidence_boundary": {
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
        },
        "human_fields": list(HUMAN_FIELDS),
        "cover_letter_human_fields": list(COVER_LETTER_FIELDS),
    }
    (output_root / "package_contract.json").write_text(
        json.dumps(contract, indent=2, ensure_ascii=True) + "\n",
        encoding="utf-8",
        newline="\n",
    )
    (output_root / "README.md").write_text(
        package_readme(contract),
        encoding="utf-8",
        newline="\n",
    )

    manifest = build_manifest(output_root)
    write_checksums(output_root)
    build_archive(output_root, archive_path)

    print(f"BMC package: {output_root}")
    print(f"Abstract words: {contract['counts']['abstract_words']}")
    print(f"Main text words: {main_words}")
    print(f"Data dictionary fields: {len(data_dictionary_rows)}")
    print(f"Manifest rows: {len(manifest)}")
    print(f"Archive: {archive_path}")


if __name__ == "__main__":
    main()
