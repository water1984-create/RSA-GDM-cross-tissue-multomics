#!/usr/bin/env python
"""Download and audit Week 13 public scRNA-seq data from NCBI GEO."""

from __future__ import annotations

import argparse
import concurrent.futures
import csv
import gzip
import hashlib
import os
import re
import shutil
import ssl
import subprocess
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

import certifi


PROJECT_ROOT = Path(__file__).resolve().parents[2]
METADATA_ROOT = PROJECT_ROOT / "data" / "metadata" / "raw"
RAW_ROOT = PROJECT_ROOT / "data" / "raw" / "singlecell"
SAMPLE_MAP_PATH = PROJECT_ROOT / "data" / "metadata" / "week13_singlecell_sample_map.csv"
DOWNLOAD_MANIFEST_PATH = (
    PROJECT_ROOT / "results" / "tables" / "week13_singlecell_download_manifest.csv"
)
DOWNLOAD_AUDIT_PATH = PROJECT_ROOT / "results" / "tables" / "week13_singlecell_download_audit.csv"

GEO_TEXT_URL = (
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
    "?acc={accession}&targ={target}&form=text&view=brief"
)


@dataclass(frozen=True)
class AccessionConfig:
    accession: str
    include_group: bool

    def group(self, condition: str) -> str:
        text = condition.lower()
        if "control" in text or "normal" in text:
            return "Control"
        if "recurrent" in text or "miscarriage" in text or re.search(r"\brm\b", text):
            return "RPL"
        if "gdm" in text or "gestational diabetes" in text:
            return "GDM"
        return condition.strip() or "Unknown"

    def include(self, group: str) -> bool:
        if not self.include_group:
            return True
        return group in {"Control", "GDM"}


CONFIGS = (
    AccessionConfig("GSE214607", include_group=False),
    AccessionConfig("GSE173193", include_group=True),
)


def build_ssl_context() -> ssl.SSLContext:
    return ssl.create_default_context(cafile=certifi.where())


SSL_CONTEXT = build_ssl_context()
USER_AGENT = "RSA-GDM-project/Week13 Python-urllib"


def request_url(url: str, extra_headers: dict[str, str] | None = None) -> urllib.request.Request:
    headers = {"User-Agent": USER_AGENT}
    if extra_headers:
        headers.update(extra_headers)
    return urllib.request.Request(url, headers=headers)


def fetch_text(url: str) -> str:
    request = request_url(url)
    with urllib.request.urlopen(request, timeout=120, context=SSL_CONTEXT) as response:
        return response.read().decode("utf-8", errors="replace")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def parse_sample_blocks(text: str) -> list[dict[str, list[str] | str]]:
    blocks: list[dict[str, list[str] | str]] = []
    current: dict[str, list[str] | str] | None = None
    for raw_line in text.splitlines():
        line = raw_line.rstrip("\r")
        if line.startswith("^SAMPLE = "):
            if current is not None:
                blocks.append(current)
            current = {"__sample__": [line.split("=", 1)[1].strip()]}
            continue
        if current is None or not line.startswith("!Sample_"):
            continue
        key, value = line[1:].split(" = ", 1)
        current.setdefault(key, [])
        assert isinstance(current[key], list)
        current[key].append(value.strip())
    if current is not None:
        blocks.append(current)
    return blocks


def first_value(block: dict[str, list[str] | str], key: str) -> str:
    values = block.get(key, [])
    if isinstance(values, str):
        return values
    return values[0] if values else ""


def characteristic(block: dict[str, list[str] | str], name: str) -> str:
    values = block.get("Sample_characteristics_ch1", [])
    if isinstance(values, str):
        values = [values]
    prefix = f"{name.lower()}:"
    for value in values:
        if value.lower().startswith(prefix):
            return value.split(":", 1)[1].strip()
    return ""


def derive_donor_id(accession: str, title: str, description: str) -> str:
    if accession == "GSE214607":
        match = re.search(r"\b(NC|RM)_[DV](\d+)", description or title, flags=re.IGNORECASE)
        if match:
            return f"{match.group(1).upper()}{match.group(2)}"
    return description.strip() or title.strip().split(",")[0]


def sanitize_library_id(accession: str, gsm: str, title: str, description: str) -> str:
    raw = description or title
    raw = re.sub(r"[^A-Za-z0-9._-]+", "_", raw).strip("_")
    return f"{accession}_{gsm}_{raw}" if raw else f"{accession}_{gsm}"


def supplementary_urls(block: dict[str, list[str] | str]) -> list[str]:
    urls: list[str] = []
    for key, value in block.items():
        if not key.startswith("Sample_supplementary_file"):
            continue
        values = value if isinstance(value, list) else [value]
        for item in values:
            url = item.strip()
            if url:
                urls.append(url.replace("ftp://", "https://", 1))
    return urls


def file_role(url: str) -> str:
    name = urllib.parse.urlparse(url).path.rsplit("/", 1)[-1].lower()
    if "barcode" in name:
        return "barcodes"
    if "feature" in name or "gene" in name:
        return "features"
    if "matrix" in name:
        return "matrix"
    return "supplementary"


def write_csv(path: Path, rows: Iterable[dict[str, object]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def collect_samples(config: AccessionConfig) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    series_url = GEO_TEXT_URL.format(accession=config.accession, target="self")
    gsm_url = GEO_TEXT_URL.format(accession=config.accession, target="gsm")
    series_text = fetch_text(series_url)
    gsm_text = fetch_text(gsm_url)

    metadata_dir = METADATA_ROOT / config.accession
    metadata_dir.mkdir(parents=True, exist_ok=True)
    (metadata_dir / f"{config.accession}_series_brief.txt").write_text(
        series_text, encoding="utf-8"
    )
    (metadata_dir / f"{config.accession}_gsm_brief.txt").write_text(
        gsm_text, encoding="utf-8"
    )

    samples: list[dict[str, str]] = []
    downloads: list[dict[str, str]] = []
    for block in parse_sample_blocks(gsm_text):
        gsm = first_value(block, "__sample__")
        title = first_value(block, "Sample_title")
        description = first_value(block, "Sample_description")
        tissue = characteristic(block, "tissue") or first_value(
            block, "Sample_source_name_ch1"
        )
        condition = (
            characteristic(block, "condition")
            or characteristic(block, "disease state")
            or title
        )
        group = config.group(condition)
        if not config.include(group):
            continue
        urls = supplementary_urls(block)
        if len(urls) != 3:
            raise RuntimeError(
                f"{config.accession}:{gsm} has {len(urls)} supplementary files; expected 3."
            )
        donor_id = derive_donor_id(config.accession, title, description)
        library_id = sanitize_library_id(config.accession, gsm, title, description)
        samples.append(
            {
                "accession": config.accession,
                "gsm": gsm,
                "library_id": library_id,
                "title": title,
                "donor_id": donor_id,
                "tissue": tissue,
                "condition_raw": condition,
                "group": group,
                "analysis_role": (
                    "rpl_cell_localization"
                    if config.accession == "GSE214607"
                    else "gdm_exploratory_cell_localization_2v2"
                ),
            }
        )
        for url in urls:
            filename = urllib.parse.urlparse(url).path.rsplit("/", 1)[-1]
            relative_path = (
                Path("data")
                / "raw"
                / "singlecell"
                / config.accession
                / gsm
                / filename
            )
            downloads.append(
                {
                    "accession": config.accession,
                    "gsm": gsm,
                    "donor_id": donor_id,
                    "group": group,
                    "tissue": tissue,
                    "file_role": file_role(url),
                    "filename": filename,
                    "url": url,
                    "relative_path": relative_path.as_posix(),
                }
            )
    return samples, downloads


def validate_gzip(path: Path) -> None:
    with gzip.open(path, "rb") as handle:
        handle.read(1024)


def run_curl(arguments: list[str], timeout: int = 1800) -> subprocess.CompletedProcess[str]:
    command = ["curl.exe", "--ipv4", "--http1.1", "--ssl-no-revoke"]
    command.extend(arguments)
    return subprocess.run(
        command,
        cwd=PROJECT_ROOT,
        capture_output=True,
        text=True,
        timeout=timeout,
        check=False,
    )


def remote_file_size(url: str) -> int:
    header_path = PROJECT_ROOT / "data" / "processed" / "week13_range_header.tmp"
    header_path.parent.mkdir(parents=True, exist_ok=True)
    result = run_curl(
        [
            "--range",
            "0-0",
            "--dump-header",
            str(header_path),
            "--output",
            os.devnull,
            url,
        ],
        timeout=120,
    )
    if result.returncode != 0:
        raise OSError(f"Unable to query remote size: {result.stderr.strip()}")
    header_text = header_path.read_text(encoding="iso-8859-1", errors="replace")
    match = re.search(r"content-range:\s*bytes\s+0-0/(\d+)", header_text, re.IGNORECASE)
    if not match:
        raise OSError(f"Missing Content-Range for {url}")
    return int(match.group(1))


def download_range(url: str, start: int, end: int, destination: Path) -> None:
    expected_bytes = end - start + 1
    if destination.exists() and destination.stat().st_size == expected_bytes:
        return
    temporary = destination.with_name(destination.name + ".tmp")
    last_error: Exception | None = None
    for attempt in range(1, 5):
        try:
            result = run_curl(
                [
                    "--fail",
                    "--retry",
                    "2",
                    "--retry-delay",
                    "2",
                    "--connect-timeout",
                    "30",
                    "--speed-time",
                    "120",
                    "--speed-limit",
                    "512",
                    "--range",
                    f"{start}-{end}",
                    "--output",
                    str(temporary),
                    url,
                ],
                timeout=600,
            )
            if result.returncode != 0:
                raise OSError(
                    f"range {start}-{end} curl exit {result.returncode}: "
                    f"{result.stderr.strip()}"
                )
            if not temporary.exists() or temporary.stat().st_size != expected_bytes:
                actual = temporary.stat().st_size if temporary.exists() else 0
                raise OSError(
                    f"range {start}-{end} returned {actual} bytes; "
                    f"expected {expected_bytes}"
                )
            os.replace(temporary, destination)
            return
        except (OSError, subprocess.TimeoutExpired) as error:
            last_error = error
            if temporary.exists() and temporary.stat().st_size == 0:
                temporary.unlink()
            time.sleep(2 * attempt)
    raise RuntimeError(f"Failed range download {start}-{end}: {last_error}")


def download_segmented(url: str, destination: Path) -> None:
    total_bytes = remote_file_size(url)
    segment_bytes = 8 * 1024 * 1024
    chunk_dir = destination.parent / ".chunks" / destination.name
    chunk_dir.mkdir(parents=True, exist_ok=True)
    ranges: list[tuple[int, int, Path]] = []
    for start in range(0, total_bytes, segment_bytes):
        end = min(start + segment_bytes - 1, total_bytes - 1)
        ranges.append((start, end, chunk_dir / f"{start:012d}-{end:012d}.part"))

    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as executor:
        futures = [
            executor.submit(download_range, url, start, end, chunk_path)
            for start, end, chunk_path in ranges
        ]
        for future in concurrent.futures.as_completed(futures):
            future.result()

    assembling = destination.with_name(destination.name + ".assembling")
    with assembling.open("wb") as output_handle:
        for _, _, chunk_path in ranges:
            with chunk_path.open("rb") as input_handle:
                shutil.copyfileobj(input_handle, output_handle, length=1024 * 1024)
    if assembling.stat().st_size != total_bytes:
        raise OSError(
            f"Assembled matrix has {assembling.stat().st_size} bytes; "
            f"expected {total_bytes}"
        )
    validate_gzip(assembling)
    os.replace(assembling, destination)
    shutil.rmtree(chunk_dir)


def download_file(item: dict[str, str]) -> dict[str, object]:
    destination = PROJECT_ROOT / item["relative_path"]
    destination.parent.mkdir(parents=True, exist_ok=True)
    part_path = destination.with_suffix(destination.suffix + ".part")

    if destination.exists() and destination.stat().st_size > 0:
        validate_gzip(destination)
        return {
            **item,
            "bytes": destination.stat().st_size,
            "sha256": sha256_file(destination),
            "download_status": "reused_existing",
        }

    last_error: Exception | None = None
    for attempt in range(1, 5):
        try:
            if item["file_role"] == "matrix":
                download_segmented(item["url"], destination)
                if part_path.exists():
                    part_path.unlink()
                return {
                    **item,
                    "bytes": destination.stat().st_size,
                    "sha256": sha256_file(destination),
                    "download_status": f"segmented_attempt_{attempt}",
                }
            result = run_curl(
                [
                "--location",
                "--fail",
                "--retry",
                "4",
                "--retry-delay",
                "2",
                "--connect-timeout",
                "30",
                "--speed-time",
                "180",
                "--speed-limit",
                "1024",
                "--output",
                str(part_path),
                item["url"],
                ],
                timeout=1800,
            )
            if result.returncode != 0:
                raise OSError(
                    f"curl exit {result.returncode}: {result.stderr.strip()}"
                )
            os.replace(part_path, destination)
            validate_gzip(destination)
            return {
                **item,
                "bytes": destination.stat().st_size,
                "sha256": sha256_file(destination),
                "download_status": f"downloaded_attempt_{attempt}",
            }
        except (urllib.error.URLError, TimeoutError, OSError, EOFError) as error:
            last_error = error
            if part_path.exists() and part_path.stat().st_size == 0:
                part_path.unlink()
            time.sleep(2 * attempt)
    raise RuntimeError(f"Failed to download {item['url']}: {last_error}")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--metadata-only",
        action="store_true",
        help="Fetch metadata and build the sample/download manifests without downloading matrices.",
    )
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()

    all_samples: list[dict[str, str]] = []
    all_downloads: list[dict[str, str]] = []
    for config in CONFIGS:
        print(f"Fetching {config.accession} metadata...")
        samples, downloads = collect_samples(config)
        all_samples.extend(samples)
        all_downloads.extend(downloads)
        print(
            f"{config.accession}: {len(samples)} libraries, "
            f"{len(downloads)} supplementary files selected."
        )

    sample_fields = [
        "accession",
        "gsm",
        "library_id",
        "title",
        "donor_id",
        "tissue",
        "condition_raw",
        "group",
        "analysis_role",
    ]
    write_csv(SAMPLE_MAP_PATH, all_samples, sample_fields)

    pending_fields = [
        "accession",
        "gsm",
        "donor_id",
        "group",
        "tissue",
        "file_role",
        "filename",
        "url",
        "relative_path",
    ]
    pending_path = DOWNLOAD_MANIFEST_PATH.with_name(
        "week13_singlecell_download_pending.csv"
    )
    write_csv(pending_path, all_downloads, pending_fields)
    write_csv(DOWNLOAD_MANIFEST_PATH, all_downloads, pending_fields)

    if args.metadata_only:
        print(f"Metadata-only mode complete: {SAMPLE_MAP_PATH}")
        print(f"Download manifest: {DOWNLOAD_MANIFEST_PATH}")
        return 0

    audit_rows: list[dict[str, object]] = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as executor:
        futures = {executor.submit(download_file, item): item for item in all_downloads}
        for index, future in enumerate(concurrent.futures.as_completed(futures), start=1):
            item = futures[future]
            try:
                result = future.result()
            except Exception as error:
                audit_rows.append(
                    {
                        **item,
                        "bytes": 0,
                        "sha256": "",
                        "download_status": f"failed:{error}",
                    }
                )
                print(f"[{index}/{len(all_downloads)}] FAILED {item['filename']}: {error}")
            else:
                audit_rows.append(result)
                print(
                    f"[{index}/{len(all_downloads)}] {result['download_status']} "
                    f"{item['filename']} ({result['bytes']} bytes)"
                )

    audit_fields = pending_fields + ["bytes", "sha256", "download_status"]
    audit_rows.sort(key=lambda row: (str(row["accession"]), str(row["gsm"]), str(row["file_role"])))
    write_csv(DOWNLOAD_AUDIT_PATH, audit_rows, audit_fields)
    write_csv(DOWNLOAD_MANIFEST_PATH, all_downloads, pending_fields)
    failures = [row for row in audit_rows if str(row["download_status"]).startswith("failed:")]
    if failures:
        print(f"{len(failures)} downloads failed.", file=sys.stderr)
        return 1
    print(f"Downloaded and audited {len(audit_rows)} files.")
    print(f"Sample map: {SAMPLE_MAP_PATH}")
    print(f"Audit: {DOWNLOAD_AUDIT_PATH}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
