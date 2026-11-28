#!/usr/bin/env python
"""Create manifests, checksums and the deterministic Week 30 archive."""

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


PROJECT_ROOT = Path(__file__).resolve().parents[2]
ARCHIVE_NAME = "RSA_GDM_submission_core_v1.0.zip"
ARCHIVE_ROOT = "RSA_GDM_submission_core_v1.0"
FIXED_ZIP_TIME = (1980, 1, 1, 0, 0, 0)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--package-root",
        default=str(PROJECT_ROOT / "submission" / "week30"),
    )
    parser.add_argument(
        "--archive-path",
        default=str(PROJECT_ROOT / "submission" / ARCHIVE_NAME),
    )
    parser.add_argument(
        "--include-docs",
        action="store_true",
        help="Copy available Week 30 governance documents into documentation/.",
    )
    return parser.parse_args()


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def classify(relative_path: str) -> tuple[str, str]:
    if relative_path.startswith("figures/"):
        return "figure", "Signed source figure copied byte for byte"
    if relative_path.endswith(".docx"):
        return "editable_manuscript", "Generated from frozen manuscript v1.0"
    if relative_path.endswith(".xlsx"):
        return "supplementary_workbook", "Authored with @oai/artifact-tool"
    if relative_path.endswith(".md"):
        return "documentation", "Text, dictionary or package documentation"
    if relative_path.endswith(".csv"):
        return "data_table", "Frozen source-derived table or verification record"
    if relative_path.endswith(".json"):
        return "machine_readable_metadata", "Package status and evidence contract"
    if relative_path.endswith(".png"):
        return "figure", "Figure file"
    return "supporting_file", "Supporting package file"


def copy_documentation(package_root: Path) -> None:
    documentation_dir = package_root / "documentation"
    documentation_dir.mkdir(parents=True, exist_ok=True)
    documents = {
        "week30_analysis_plan.md": "week30_analysis_plan.md",
        "week30_decision_record.md": "week30_decision_record.md",
        "week30_human_review_checklist.md": "week30_human_review_checklist.md",
        "week30_package_report.md": "week30_package_report.md",
    }
    for source_name, target_name in documents.items():
        source = PROJECT_ROOT / "docs" / source_name
        if source.exists():
            shutil.copyfile(source, documentation_dir / target_name)


def file_inventory(package_root: Path) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    excluded = {"submission_manifest.csv", "checksums.sha256"}
    for path in sorted(
        (item for item in package_root.rglob("*") if item.is_file()),
        key=lambda item: item.relative_to(package_root).as_posix(),
    ):
        relative = path.relative_to(package_root).as_posix()
        if relative in excluded:
            continue
        category, description = classify(relative)
        rows.append(
            {
                "path": relative,
                "category": category,
                "required": "TRUE",
                "bytes": path.stat().st_size,
                "sha256": sha256_file(path),
                "description": description,
            }
        )
    return rows


def write_manifest(package_root: Path, rows: list[dict[str, object]]) -> Path:
    path = package_root / "submission_manifest.csv"
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=("path", "category", "required", "bytes", "sha256", "description"),
            lineterminator="\r\n",
            quoting=csv.QUOTE_ALL,
        )
        writer.writeheader()
        writer.writerows(rows)
    return path


def write_checksums(package_root: Path) -> Path:
    checksum_path = package_root / "checksums.sha256"
    targets = sorted(
        (
            path
            for path in package_root.rglob("*")
            if path.is_file() and path.name != checksum_path.name
        ),
        key=lambda item: item.relative_to(package_root).as_posix(),
    )
    lines = [
        f"{sha256_file(path)}  {path.relative_to(package_root).as_posix()}"
        for path in targets
    ]
    with checksum_path.open("w", encoding="utf-8", newline="") as handle:
        handle.write("\r\n".join(lines) + "\r\n")
    return checksum_path


def build_archive(package_root: Path, archive_path: Path) -> None:
    archive_path.parent.mkdir(parents=True, exist_ok=True)
    temporary = archive_path.with_name(f".{archive_path.name}.build")
    entries = sorted(
        (
            path
            for path in package_root.rglob("*")
            if path.is_file()
        ),
        key=lambda item: item.relative_to(package_root).as_posix(),
    )
    with zipfile.ZipFile(
        temporary,
        "w",
        compression=zipfile.ZIP_DEFLATED,
        compresslevel=9,
        allowZip64=True,
    ) as archive:
        for path in entries:
            relative = path.relative_to(package_root).as_posix()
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
    package_root = Path(args.package_root).resolve()
    archive_path = Path(args.archive_path).resolve()
    if args.include_docs:
        copy_documentation(package_root)
    inventory = file_inventory(package_root)
    write_manifest(package_root, inventory)
    write_checksums(package_root)
    build_archive(package_root, archive_path)

    print(f"Manifest rows: {len(inventory)}")
    print(f"Checksums: {package_root / 'checksums.sha256'}")
    print(f"Archive: {archive_path}")


if __name__ == "__main__":
    main()
