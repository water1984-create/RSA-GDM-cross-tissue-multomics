#!/usr/bin/env python
"""Build the Week 30 production package from frozen Week 28-30 sources."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import re
import shutil
import tempfile
import time
import zipfile
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterable, Sequence

from docx import Document
from docx.enum.section import WD_SECTION
from docx.enum.table import WD_ALIGN_VERTICAL, WD_CELL_VERTICAL_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Inches, Pt, RGBColor
from openpyxl import load_workbook


PROJECT_ROOT = Path(__file__).resolve().parents[2]
WEEK30_DATE = datetime(2026, 11, 21, tzinfo=timezone.utc)
FIXED_ZIP_TIME = (1980, 1, 1, 0, 0, 0)

TITLE = (
    "Evidence-graded cross-tissue multi-omics analysis of recurrent pregnancy "
    "loss and gestational diabetes reveals parallel rather than shared molecular "
    "programs"
)

FIGURE_SOURCES = {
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

EVIDENCE_ROLES = {
    "S1": "Accession provenance and independent analysis units",
    "S2": "Disease-internal discovery results",
    "S3": "Exploratory pathway and co-expression programs",
    "S4": "Frozen module membership",
    "S5": "External directional estimates",
    "S6": "Candidate-level synthesis and leave-one-cohort-out sensitivity",
    "S7": "Frozen strict-core candidate evidence master",
    "S8": "GDM disease-internal discovery",
    "S9": "GDM program inventory and external direction",
    "S10": "Exploratory donor-level single-cell localization",
    "S11": "Same-donor GDM expression-methylation test space",
    "S12": "External GDM methylation audit",
    "S13": "RPL methylation audit",
    "S14": "Exact-key program comparison and matched permutation",
    "S15": "Exploratory MR readiness audit",
    "S16": "Restricted colocalization audit",
    "S17": "Evidence grading matrix",
    "S18": "Claim-to-evidence boundary map",
}

PLACEHOLDER_ALLOWED = {
    "[AFFILIATION TO BE COMPLETED]",
    "[DATA-REPOSITORY-PLACEHOLDER]",
    "[CODE-REPOSITORY-PLACEHOLDER]",
    "[AUTHOR-CONTRIBUTION-CONFIRMATION]",
    "[COMPETING-INTERESTS-TO-BE-CONFIRMED]",
    "[FUNDING-TO-BE-CONFIRMED]",
    "[ACKNOWLEDGEMENTS-TO-BE-CONFIRMED]",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--output-root",
        default=str(PROJECT_ROOT / "submission" / "week30"),
        help="Directory receiving the production package.",
    )
    parser.add_argument(
        "--skip-docx",
        action="store_true",
        help="Build text, CSV, figures, dictionaries and README only.",
    )
    parser.add_argument(
        "--xlsx-source",
        default=str(PROJECT_ROOT / "submission" / "week30" / "supplementary_tables.xlsx"),
        help="Canonical artifact-tool workbook used for deterministic production copies.",
    )
    return parser.parse_args()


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
    path: Path, fieldnames: Sequence[str], rows: Iterable[dict[str, object]]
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


def normalize_openxml(path: Path) -> None:
    """Canonicalize OpenXML ZIP metadata and document timestamps."""
    with zipfile.ZipFile(path, "r") as source:
        entries = [(entry.filename, source.read(entry.filename)) for entry in source.infolist()]

    canonical_entries: list[tuple[str, bytes]] = []
    for name, payload in sorted(entries, key=lambda item: item[0]):
        if name == "docProps/core.xml":
            text = payload.decode("utf-8")
            text = re.sub(
                r"(<dcterms:created[^>]*>).*?(</dcterms:created>)",
                r"\g<1>2026-11-21T00:00:00Z\g<2>",
                text,
            )
            text = re.sub(
                r"(<dcterms:modified[^>]*>).*?(</dcterms:modified>)",
                r"\g<1>2026-11-21T00:00:00Z\g<2>",
                text,
            )
            payload = text.encode("utf-8")
        canonical_entries.append((name, payload))

    temporary = path.with_name(f".{path.stem}.build{path.suffix}")
    with zipfile.ZipFile(
        temporary,
        "w",
        compression=zipfile.ZIP_DEFLATED,
        compresslevel=9,
        allowZip64=True,
    ) as target:
        for name, payload in canonical_entries:
            info = zipfile.ZipInfo(name, date_time=FIXED_ZIP_TIME)
            info.compress_type = zipfile.ZIP_DEFLATED
            info.create_system = 0
            info.external_attr = 0o100644 << 16
            info.flag_bits = 0x800
            target.writestr(info, payload)
    for attempt in range(5):
        try:
            if path.exists():
                path.unlink()
            os.replace(temporary, path)
            break
        except PermissionError:
            if attempt == 4:
                raise
            time.sleep(0.4 * (attempt + 1))


def infer_field_role(name: str) -> str:
    lower = name.lower()
    if lower in {
        "accession",
        "dataset_accession",
        "ensembl_gene_id",
        "ensembl_id",
        "gene_name",
        "gene_symbol",
        "model_id",
        "module",
        "pathway",
        "SNP".lower(),
        "variant_id",
        "cpg_id",
    } or lower.endswith("_id"):
        return "identifier"
    if any(
        token in lower
        for token in (
            "p_value",
            "pval",
            "padj",
            "fdr",
            "log2fc",
            "_se",
            "_df",
            "ci95",
            "hedges",
            "meta_effect",
            "meta_p",
            "meta_q",
            "meta_i2",
            "spearman",
            "pearson",
            "rho",
            "beta",
            "pp.h",
            "f_statistic",
            "r2",
        )
    ):
        return "model_estimate_or_test_statistic"
    if any(
        token in lower
        for token in ("status", "evidence", "label", "claim", "decision", "support")
    ):
        return "evidence_or_claim_boundary"
    if any(
        token in lower
        for token in (
            "donor",
            "subject",
            "participant",
            "cells",
            "count",
            "tested",
            "mapped",
            "overlap",
            "size",
            "total",
        )
    ):
        return "count_or_analysis_unit"
    if any(
        token in lower
        for token in (
            "direction",
            "tier",
            "role",
            "module",
            "collection",
            "mapping",
            "scope",
            "region",
            "strata",
        )
    ):
        return "classification_or_design_field"
    return "source_field"


def infer_artifact_type(counter: Counter[str]) -> str:
    nonempty_types = {key for key, count in counter.items() if count > 0}
    if not nonempty_types:
        return "empty"
    if nonempty_types == {"number"}:
        return "number"
    if nonempty_types <= {"text"}:
        return "text"
    if nonempty_types <= {"number", "text"}:
        return "mixed_number_text"
    return "+".join(sorted(nonempty_types))


def build_data_dictionary(output_root: Path) -> tuple[list[dict[str, object]], Path, Path]:
    map_rows = read_csv_dicts(
        PROJECT_ROOT / "manuscript" / "week30_supplementary_table_map.csv"
    )
    manifest_rows = read_csv_dicts(
        PROJECT_ROOT / "manuscript" / "week30_supplementary_table_manifest.csv"
    )
    manifest_by_sheet = {row["sheet_name"]: row for row in manifest_rows}
    workbook = load_workbook(
        output_root / "supplementary_tables.xlsx",
        read_only=True,
        data_only=True,
    )

    dictionary_rows: list[dict[str, object]] = []
    workbook_summary: list[dict[str, object]] = []
    try:
        for mapping in map_rows:
            sheet_name = mapping["sheet_name"]
            if sheet_name not in workbook.sheetnames:
                raise RuntimeError(f"Workbook is missing {sheet_name}.")
            manifest = manifest_by_sheet[sheet_name]
            worksheet = workbook[sheet_name]
            rows = worksheet.iter_rows(values_only=True)
            header_row = next(rows)
            headers = [
                str(value).replace("\ufeff", "")
                for value in header_row
                if value is not None and str(value) != ""
            ]
            if len(headers) != int(manifest["artifact_columns"]):
                raise RuntimeError(
                    f"Column mismatch for {sheet_name}: {len(headers)} vs "
                    f"{manifest['artifact_columns']}"
                )

            type_counters = [Counter() for _ in headers]
            nonempty_counts = [0 for _ in headers]
            examples: list[str | None] = [None for _ in headers]
            data_rows = 0
            for row in rows:
                if not any(value is not None and value != "" for value in row):
                    continue
                data_rows += 1
                for index in range(len(headers)):
                    value = row[index] if index < len(row) else None
                    if value is None or value == "":
                        continue
                    nonempty_counts[index] += 1
                    type_counters[index].update(
                        ["number" if isinstance(value, (int, float)) else "text"]
                    )
                    if examples[index] is None:
                        examples[index] = str(value)[:180]

            if data_rows != int(manifest["artifact_data_rows"]):
                raise RuntimeError(
                    f"Row mismatch for {sheet_name}: {data_rows} vs "
                    f"{manifest['artifact_data_rows']}"
                )

            for index, header in enumerate(headers, start=1):
                artifact_type = infer_artifact_type(type_counters[index - 1])
                dictionary_rows.append(
                    {
                        "sheet_id": mapping["sheet_id"],
                        "table_number": mapping["table_number"],
                        "sheet_name": sheet_name,
                        "source_file": mapping["source_file"],
                        "source_sha256": manifest["source_sha256"],
                        "display_title": mapping["display_title"],
                        "observation_unit": mapping["observation_unit"],
                        "observation_count": data_rows,
                        "evidence_role": EVIDENCE_ROLES.get(
                            mapping["table_number"], "Frozen supplementary source"
                        ),
                        "interpretation_boundary": mapping[
                            "interpretation_boundary"
                        ],
                        "column_order": index,
                        "column_name": header,
                        "artifact_type": artifact_type,
                        "field_role": infer_field_role(header),
                        "nonempty_count": nonempty_counts[index - 1],
                        "missing_count": data_rows - nonempty_counts[index - 1],
                        "example_value": examples[index - 1] or "",
                    }
                )

            numeric_columns = sum(
                1
                for counter in type_counters
                if infer_artifact_type(counter) == "number"
            )
            text_columns = sum(
                1
                for counter in type_counters
                if infer_artifact_type(counter) == "text"
            )
            mixed_columns = len(headers) - numeric_columns - text_columns
            key_fields = [
                header
                for header in headers
                if infer_field_role(header)
                in {
                    "identifier",
                    "model_estimate_or_test_statistic",
                    "evidence_or_claim_boundary",
                }
            ][:8]
            workbook_summary.append(
                {
                    "sheet_id": mapping["sheet_id"],
                    "table_number": mapping["table_number"],
                    "sheet_name": sheet_name,
                    "display_title": mapping["display_title"],
                    "rows": data_rows,
                    "columns": len(headers),
                    "observation_unit": mapping["observation_unit"],
                    "evidence_role": EVIDENCE_ROLES.get(
                        mapping["table_number"], "Frozen supplementary source"
                    ),
                    "numeric_columns": numeric_columns,
                    "text_columns": text_columns,
                    "mixed_columns": mixed_columns,
                    "key_fields": key_fields,
                    "interpretation_boundary": mapping["interpretation_boundary"],
                }
            )
    finally:
        workbook.close()

    dictionary_fields = [
        "sheet_id",
        "table_number",
        "sheet_name",
        "source_file",
        "source_sha256",
        "display_title",
        "observation_unit",
        "observation_count",
        "evidence_role",
        "interpretation_boundary",
        "column_order",
        "column_name",
        "artifact_type",
        "field_role",
        "nonempty_count",
        "missing_count",
        "example_value",
    ]
    dictionary_csv = PROJECT_ROOT / "manuscript" / "week30_data_dictionary.csv"
    dictionary_md = (
        PROJECT_ROOT / "manuscript" / "week30_data_dictionary_v1.0.md"
    )
    write_csv_dicts(dictionary_csv, dictionary_fields, dictionary_rows)

    lines = [
        "# Week 30 Supplementary Data Dictionary v1.0",
        "",
        "**Project:** RSA_GDM_project",
        "**Date:** 2026-11-21",
        "**Scope:** 31 worksheets in 18 supplementary tables (S1-S18)",
        "**Status:** `completed_pending_human_review`",
        "",
        "This dictionary describes the frozen files copied into "
        "`supplementary_tables.xlsx`. It records the observation unit, row count, "
        "column roles, missingness and interpretation boundary for every source "
        "field. A model, test-space or matching count is not a positive-result count.",
        "",
        "## Workbook Summary",
        "",
        "| ID | Table | Worksheet | Rows | Columns | Observation unit | Evidence role |",
        "|---|---:|---|---:|---:|---|---|",
    ]
    for row in workbook_summary:
        lines.append(
            f"| {row['sheet_id']} | {row['table_number']} | {row['sheet_name']} | "
            f"{row['rows']:,} | {row['columns']} | {row['observation_unit']} | "
            f"{row['evidence_role']} |"
        )

    lines.extend(["", "## Worksheet Field Profiles", ""])
    for row in workbook_summary:
        key_fields = ", ".join(f"`{field}`" for field in row["key_fields"])
        lines.extend(
            [
                f"### {row['table_number']} / {row['sheet_name']}",
                "",
                f"- Display title: {row['display_title']}",
                f"- Observation count: {row['rows']:,}",
                f"- Column profile: {row['numeric_columns']} numeric, "
                f"{row['text_columns']} text, {row['mixed_columns']} mixed number/text",
                f"- Key fields: {key_fields if key_fields else 'See machine-readable dictionary'}",
                f"- Interpretation boundary: {row['interpretation_boundary']}",
                "",
            ]
        )
    lines.extend(
        [
            "## Type Rules",
            "",
            "- Numbers are stored as spreadsheet numbers when they do not have "
            "identifier semantics.",
            "- Gene symbols, accessions, model IDs, module labels and other "
            "identifiers are stored as text.",
            "- Fields containing both numeric values and non-numeric missing or "
            "status codes are labelled `mixed_number_text`; blanks remain blank.",
            "- No source rows were filtered, sorted or recalculated during workbook "
            "assembly.",
            "",
        ]
    )
    dictionary_md.write_text("\n".join(lines), encoding="utf-8")
    return workbook_summary, dictionary_csv, dictionary_md


def set_cell_shading(cell, fill: str) -> None:
    properties = cell._tc.get_or_add_tcPr()
    shading = OxmlElement("w:shd")
    shading.set(qn("w:fill"), fill)
    properties.append(shading)


def add_formatted_runs(paragraph, text: str) -> None:
    token_pattern = re.compile(r"(\*\*.*?\*\*|`.*?`)")
    cursor = 0
    for match in token_pattern.finditer(text):
        if match.start() > cursor:
            paragraph.add_run(text[cursor : match.start()])
        token = match.group(0)
        if token.startswith("**"):
            run = paragraph.add_run(token[2:-2])
            run.bold = True
        else:
            run = paragraph.add_run(token[1:-1])
            run.font.name = "Courier New"
            run.font.size = Pt(9)
        cursor = match.end()
    if cursor < len(text):
        paragraph.add_run(text[cursor:])


def add_page_number_footer(document: Document) -> None:
    for section in document.sections:
        footer = section.footer
        paragraph = footer.paragraphs[0]
        paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
        paragraph.add_run("Page ")
        field = OxmlElement("w:fldSimple")
        field.set(qn("w:instr"), "PAGE")
        paragraph._p.append(field)
        paragraph.add_run(" of ")
        field = OxmlElement("w:fldSimple")
        field.set(qn("w:instr"), "NUMPAGES")
        paragraph._p.append(field)


def configure_docx(document: Document) -> None:
    styles = document.styles
    normal = styles["Normal"]
    normal.font.name = "Arial"
    normal.font.size = Pt(10)
    normal.paragraph_format.space_after = Pt(5)
    normal.paragraph_format.line_spacing = 1.15
    normal._element.rPr.rFonts.set(qn("w:eastAsia"), "Arial")

    for style_name, size in (("Title", 18), ("Heading 1", 14), ("Heading 2", 12)):
        style = styles[style_name]
        style.font.name = "Arial"
        style.font.size = Pt(size)
        style.font.color.rgb = RGBColor(23, 54, 93)
        style._element.rPr.rFonts.set(qn("w:eastAsia"), "Arial")

    styles["Heading 1"].paragraph_format.space_before = Pt(16)
    styles["Heading 1"].paragraph_format.space_after = Pt(8)
    styles["Heading 2"].paragraph_format.space_before = Pt(11)
    styles["Heading 2"].paragraph_format.space_after = Pt(5)

    for section in document.sections:
        section.top_margin = Cm(2.3)
        section.bottom_margin = Cm(2.3)
        section.left_margin = Cm(2.4)
        section.right_margin = Cm(2.4)
    add_page_number_footer(document)


def add_markdown_table(document: Document, table_lines: Sequence[str]) -> None:
    parsed = []
    for line in table_lines:
        cells = [cell.strip() for cell in line.strip().strip("|").split("|")]
        if all(re.fullmatch(r":?-{3,}:?", cell) for cell in cells):
            continue
        parsed.append(cells)
    if not parsed:
        return
    column_count = max(len(row) for row in parsed)
    table = document.add_table(rows=len(parsed), cols=column_count)
    table.style = "Table Grid"
    table.autofit = True
    for row_index, row in enumerate(parsed):
        for column_index in range(column_count):
            cell = table.cell(row_index, column_index)
            text = row[column_index] if column_index < len(row) else ""
            cell.text = ""
            paragraph = cell.paragraphs[0]
            paragraph.paragraph_format.space_after = Pt(0)
            add_formatted_runs(paragraph, text)
            for run in paragraph.runs:
                run.font.name = "Arial"
                run.font.size = Pt(8)
            cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
            if row_index == 0:
                set_cell_shading(cell, "17365D")
                for run in paragraph.runs:
                    run.font.bold = True
                    run.font.color.rgb = RGBColor(255, 255, 255)
    document.add_paragraph()


def build_docx(markdown_path: Path, output_path: Path) -> None:
    document = Document()
    configure_docx(document)
    lines = markdown_path.read_text(encoding="utf-8").splitlines()
    paragraph_buffer: list[str] = []
    index = 0

    def flush_paragraph() -> None:
        if not paragraph_buffer:
            return
        paragraph = document.add_paragraph()
        add_formatted_runs(paragraph, " ".join(part.strip() for part in paragraph_buffer))
        paragraph_buffer.clear()

    while index < len(lines):
        line = lines[index]
        stripped = line.strip()
        if stripped.startswith("|"):
            flush_paragraph()
            table_lines = []
            while index < len(lines) and lines[index].strip().startswith("|"):
                table_lines.append(lines[index])
                index += 1
            add_markdown_table(document, table_lines)
            continue
        if not stripped:
            flush_paragraph()
            index += 1
            continue
        if stripped.startswith("# "):
            flush_paragraph()
            paragraph = document.add_paragraph(style="Title")
            add_formatted_runs(paragraph, stripped[2:].strip())
        elif stripped.startswith("## "):
            flush_paragraph()
            heading_text = stripped[3:].strip()
            paragraph = document.add_paragraph(style="Heading 1")
            add_formatted_runs(paragraph, heading_text)
            if heading_text in {"References", "Figure Legends"}:
                paragraph.paragraph_format.page_break_before = True
        elif stripped.startswith("### "):
            flush_paragraph()
            paragraph = document.add_paragraph(style="Heading 2")
            add_formatted_runs(paragraph, stripped[4:].strip())
        elif stripped.startswith("> "):
            flush_paragraph()
            paragraph = document.add_paragraph()
            paragraph.paragraph_format.left_indent = Cm(0.8)
            add_formatted_runs(paragraph, stripped[2:].strip())
            for run in paragraph.runs:
                run.italic = True
        elif re.match(r"^\d+\.\s+", stripped):
            flush_paragraph()
            paragraph = document.add_paragraph()
            paragraph.paragraph_format.left_indent = Cm(0.65)
            paragraph.paragraph_format.first_line_indent = Cm(-0.45)
            add_formatted_runs(paragraph, stripped)
        elif stripped.startswith("- "):
            flush_paragraph()
            paragraph = document.add_paragraph(style="List Bullet")
            add_formatted_runs(paragraph, stripped[2:].strip())
        else:
            paragraph_buffer.append(stripped)
        index += 1
    flush_paragraph()

    document.core_properties.title = TITLE
    document.core_properties.subject = (
        "Week 30 generic submission core package; not journal-formatted"
    )
    document.core_properties.author = "Jing Wang"
    document.core_properties.last_modified_by = "Jing Wang"
    document.core_properties.comments = (
        "Completed pending human review. Target-journal formatting remains Week 31."
    )
    document.core_properties.created = WEEK30_DATE
    document.core_properties.modified = WEEK30_DATE
    output_path.parent.mkdir(parents=True, exist_ok=True)
    document.save(output_path)
    normalize_openxml(output_path)


def copy_byte_exact(source: Path, destination: Path) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(source, destination)
    if sha256_file(source) != sha256_file(destination):
        raise RuntimeError(f"Byte copy mismatch: {source} -> {destination}")


def package_readme() -> str:
    return f"""# RSA/GDM Submission Core Package v1.0

**Status:** `completed_pending_human_review`

**Package date:** 2026-11-21

This is a generic submission core package. It is not formatted for a target
journal and is not ready for direct submission until the registered human-action
fields are completed and the package is confirmed by Jing Wang.

## Scientific Boundary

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

The package must not be described as mechanistic discovery, causal evidence,
validated cell-type localization, stable expression-methylation coupling, a
clinical biomarker or a validated drug target.

## Contents

- `manuscript_v1.0.md`: source manuscript with 21 verified references;
- `manuscript_v1.0.docx`: editable production document;
- `supplementary_tables.xlsx`: 31 worksheets representing S1-S18;
- `supplementary_table_map.csv`: one-to-one worksheet-to-source map;
- `supplementary_table_manifest.csv`: source hashes and row/column audit;
- `data_dictionary.md` and `data_dictionary.csv`: observation units, field
  roles, missingness, evidence roles and interpretation limits;
- `references_verified.csv`: PubMed/Crossref verification record;
- `figures/Figure1.png` to `Figure6.png` and `FigureS1.png` to
  `FigureS3.png`: byte-exact production copies of signed source images;
- `package_contract.json`: machine-readable status and evidence boundary;
- `submission_manifest.csv` and `checksums.sha256`: package inventory and
  integrity record.

## Human-Action Fields

The manuscript intentionally retains these registered fields:

```text
[AFFILIATION TO BE COMPLETED]
[DATA-REPOSITORY-PLACEHOLDER]
[CODE-REPOSITORY-PLACEHOLDER]
[AUTHOR-CONTRIBUTION-CONFIRMATION]
[COMPETING-INTERESTS-TO-BE-CONFIRMED]
[FUNDING-TO-BE-CONFIRMED]
[ACKNOWLEDGEMENTS-TO-BE-CONFIRMED]
```

They were not invented or silently replaced. No `[REF-*]` placeholder remains.

## Reproduction and Scope

The workbook was authored with `@oai/artifact-tool`. OpenXML package timestamps
and archive entry timestamps are fixed. Exact verification is available through
`analysis/08_paper/99_verify_week30_package.ps1`.

The included reproducibility evidence is a single-machine build check. It does
not claim third-party reproduction or a complete rerun from raw GEO/GWAS files.
"""


def main() -> None:
    args = parse_args()
    output_root = Path(args.output_root).resolve()
    output_root.mkdir(parents=True, exist_ok=True)

    manuscript_source = PROJECT_ROOT / "manuscript" / "week30_manuscript_v1.0.md"
    manuscript = manuscript_source.read_text(encoding="utf-8")
    if manuscript.splitlines()[0].lstrip("# ").strip() != TITLE:
        raise RuntimeError("Frozen manuscript title changed.")
    if re.search(r"\[REF-[^\]]+\]", manuscript):
        raise RuntimeError("Unresolved [REF-*] placeholder remains in manuscript.")
    placeholder_candidates = set(
        re.findall(r"\[[A-Z][A-Z0-9_-]*(?: [A-Z0-9_-]+)*\]", manuscript)
    )
    unresolved = sorted(placeholder_candidates - PLACEHOLDER_ALLOWED)
    if unresolved:
        raise RuntimeError(f"Unexpected manuscript bracket fields: {unresolved}")

    figure_dir = output_root / "figures"
    for production_name, source_name in FIGURE_SOURCES.items():
        copy_byte_exact(PROJECT_ROOT / source_name, figure_dir / production_name)

    copy_byte_exact(
        manuscript_source, output_root / "manuscript_v1.0.md"
    )
    copy_byte_exact(
        PROJECT_ROOT / "manuscript" / "week30_references_verified.csv",
        output_root / "references_verified.csv",
    )
    copy_byte_exact(
        PROJECT_ROOT / "manuscript" / "week30_supplementary_table_map.csv",
        output_root / "supplementary_table_map.csv",
    )
    copy_byte_exact(
        PROJECT_ROOT / "manuscript" / "week30_supplementary_table_manifest.csv",
        output_root / "supplementary_table_manifest.csv",
    )

    xlsx_source = Path(args.xlsx_source).resolve()
    xlsx_path = output_root / "supplementary_tables.xlsx"
    if xlsx_source != xlsx_path:
        if not xlsx_source.exists() or xlsx_source.stat().st_size == 0:
            raise RuntimeError("The canonical artifact-tool workbook is missing.")
        copy_byte_exact(xlsx_source, xlsx_path)
    if not xlsx_path.exists() or xlsx_path.stat().st_size == 0:
        raise RuntimeError("The artifact-tool supplementary workbook is missing.")
    normalize_openxml(xlsx_path)

    if not args.skip_docx:
        build_docx(manuscript_source, output_root / "manuscript_v1.0.docx")

    summary, dictionary_csv, dictionary_md = build_data_dictionary(output_root)
    copy_byte_exact(dictionary_csv, output_root / "data_dictionary.csv")
    copy_byte_exact(dictionary_md, output_root / "data_dictionary.md")

    contract = {
        "package": "RSA_GDM_submission_core_v1.0",
        "production_date": "2026-11-21",
        "technical_status": "completed_pending_human_review",
        "week31_gate": "hold_until_week30_human_confirmation",
        "journal_specific_formatting": False,
        "cover_letter_included": False,
        "registered_human_fields": sorted(PLACEHOLDER_ALLOWED),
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
        "counts": {
            "verified_references": 21,
            "supplementary_tables": 18,
            "supplementary_worksheets": 31,
            "main_figures": 6,
            "supplementary_figures": 3,
            "data_dictionary_fields": (
                int(
                    read_csv_dicts(PROJECT_ROOT / "manuscript" / "week30_data_dictionary.csv")
                    and len(read_csv_dicts(
                        PROJECT_ROOT / "manuscript" / "week30_data_dictionary.csv"
                    ))
                )
            ),
        },
        "worksheet_summary": summary,
    }
    (output_root / "package_contract.json").write_text(
        json.dumps(contract, indent=2, ensure_ascii=True) + "\n",
        encoding="utf-8",
    )
    (output_root / "README.md").write_text(package_readme(), encoding="utf-8")

    print(f"Production package: {output_root}")
    print(f"Worksheets: {len(summary)}")
    print(f"Data dictionary fields: {contract['counts']['data_dictionary_fields']}")


if __name__ == "__main__":
    main()
