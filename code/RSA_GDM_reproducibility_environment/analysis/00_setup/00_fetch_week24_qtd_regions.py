#!/usr/bin/env python
"""Fetch selected QTD000346 regions through HTTP Range and a local TBI index."""

from __future__ import annotations

import argparse
import concurrent.futures
import csv
import gzip
import hashlib
import json
import struct
import subprocess
import sys
import tempfile
import time
import urllib.error
import urllib.request
import zlib
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[2]
CURL_EXE = Path("C:/Windows/System32/curl.exe")
DEFAULT_REMOTE_URL = (
    "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/"
    "QTS000015/QTD000346/QTD000346.all.tsv.gz"
)
DEFAULT_REMOTE_BYTES = 2_916_333_236
DEFAULT_INDEX_URL = DEFAULT_REMOTE_URL + ".tbi"
DEFAULT_LOCAL_INDEX = (
    PROJECT_ROOT
    / "data"
    / "raw"
    / "eqtl"
    / "QTD000346"
    / "QTD000346.all.tsv.gz.tbi"
)
DEFAULT_CANDIDATES = (
    PROJECT_ROOT / "data" / "metadata" / "week23_candidate_gene_grch38.csv"
)
DEFAULT_OUTPUT = (
    PROJECT_ROOT
    / "data"
    / "processed"
    / "week24"
    / "QTD000346.candidate_regions.tsv.gz"
)
DEFAULT_REGION_AUDIT = (
    PROJECT_ROOT / "results" / "tables" / "week24_eqtl_region_fetch_audit.csv"
)
DEFAULT_HEADER_AUDIT = (
    PROJECT_ROOT / "results" / "tables" / "week24_eqtl_header_audit.csv"
)
DEFAULT_MANIFEST = (
    PROJECT_ROOT
    / "data"
    / "processed"
    / "week24"
    / "week24_qtd_fetch_manifest.json"
)

OUTPUT_COLUMNS = [
    "candidate_order",
    "gene_symbol",
    "ensembl_gene_id",
    "region_chr",
    "region_start",
    "region_end",
    "molecular_trait_id",
    "chromosome",
    "position",
    "ref",
    "alt",
    "variant",
    "rsid",
    "maf",
    "pvalue",
    "beta",
    "se",
    "type",
    "ac",
    "an",
    "molecular_trait_object_id",
    "gene_id",
    "median_tpm",
]


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest().upper()


def parse_content_range(value: str | None) -> tuple[int | None, int | None]:
    if not value:
        return None, None
    try:
        unit, rest = value.split(" ", 1)
        byte_range, total_text = rest.split("/", 1)
        start_text, end_text = byte_range.split("-", 1)
        if unit.lower() != "bytes":
            return None, None
        total = None if total_text == "*" else int(total_text)
        return int(start_text), total
    except (ValueError, TypeError):
        return None, None


class RemoteRangeReader:
    def __init__(
        self,
        url: str,
        max_retries: int = 5,
        remote_size: int | None = None,
    ) -> None:
        self.url = url
        self.max_retries = max_retries
        self.remote_size = remote_size
        self.request_count = 0
        self.bytes_fetched = 0
        self.block_cache: dict[int, bytes] = {}

    def fetch_with_curl(self, start: int, end: int) -> bytes:
        payload_path: Path | None = None
        try:
            with tempfile.NamedTemporaryFile(
                prefix="qtd_range_",
                suffix=".bin",
                delete=False,
            ) as handle:
                payload_path = Path(handle.name)
            command = [
                str(CURL_EXE),
                "-sS",
                "-L",
                "--fail",
                "--ssl-no-revoke",
                "--connect-timeout",
                "30",
                "--speed-limit",
                "512",
                "--speed-time",
                "90",
                "--max-time",
                "900",
                "-H",
                "Accept-Encoding: identity",
                "--range",
                f"{start}-{end}",
                "--output",
                str(payload_path),
                "--write-out",
                "%{http_code} %{size_download}",
                self.url,
            ]
            completed = subprocess.run(
                command,
                capture_output=True,
                text=True,
                timeout=920,
                check=False,
            )
            if completed.returncode != 0:
                raise RuntimeError(
                    "curl Range request failed: "
                    f"{completed.stderr.strip() or completed.returncode}"
                )
            status_tokens = completed.stdout.strip().split()
            if len(status_tokens) != 2:
                raise RuntimeError(
                    "curl did not return an HTTP status and byte count."
                )
            http_status = int(status_tokens[0])
            downloaded = int(status_tokens[1])
            if http_status != 206:
                raise RuntimeError(
                    f"Expected HTTP 206 for Range request, got {http_status}"
                )
            data = payload_path.read_bytes()
            if downloaded != len(data):
                raise RuntimeError(
                    "curl byte count does not match the payload size."
                )
            return data
        finally:
            if payload_path is not None:
                payload_path.unlink(missing_ok=True)

    def fetch_with_parallel_curl(self, start: int, end: int) -> bytes:
        span = end - start + 1
        if span <= 32_000_000:
            return self.fetch_with_curl(start, end)

        part_count = 4
        part_size = (span + part_count - 1) // part_count
        ranges = []
        for index in range(part_count):
            part_start = start + index * part_size
            part_end = min(end, part_start + part_size - 1)
            if part_start <= part_end:
                ranges.append((part_start, part_end))
        with concurrent.futures.ThreadPoolExecutor(
            max_workers=len(ranges)
        ) as executor:
            parts = list(executor.map(
                lambda bounds: self.fetch_with_curl(bounds[0], bounds[1]),
                ranges,
            ))
        return b"".join(parts)

    def fetch(self, start: int, end: int) -> bytes:
        if start < 0 or end < start:
            raise ValueError(f"Invalid HTTP Range: {start}-{end}")
        if self.remote_size is not None:
            end = min(end, self.remote_size - 1)

        last_error: Exception | None = None
        for attempt in range(1, self.max_retries + 1):
            if CURL_EXE.exists():
                try:
                    data = self.fetch_with_parallel_curl(start, end)
                    expected = end - start + 1
                    if self.remote_size is not None:
                        expected = min(expected, self.remote_size - start)
                    if len(data) != expected:
                        raise RuntimeError(
                            f"Short Range response: {len(data)} != {expected}"
                        )
                    self.request_count += 1
                    self.bytes_fetched += len(data)
                    return data
                except (
                    subprocess.SubprocessError,
                    OSError,
                    ValueError,
                    RuntimeError,
                ) as exc:
                    last_error = exc
                    if attempt < self.max_retries:
                        time.sleep(min(20, 2 * attempt))
                    continue

            request = urllib.request.Request(
                self.url,
                headers={
                    "Range": f"bytes={start}-{end}",
                    "User-Agent": "RSA_GDM_project/1.0",
                    "Accept-Encoding": "identity",
                },
            )
            try:
                with urllib.request.urlopen(request, timeout=180) as response:
                    status = getattr(response, "status", response.getcode())
                    if status != 206:
                        raise RuntimeError(
                            f"Expected HTTP 206 for Range request, got {status}"
                        )
                    data = response.read()
                    content_start, content_total = parse_content_range(
                        response.headers.get("Content-Range")
                    )
                    if content_start is not None and content_start != start:
                        raise RuntimeError(
                            "Server returned an unexpected Content-Range start."
                        )
                    expected = end - start + 1
                    if self.remote_size is not None:
                        expected = min(expected, self.remote_size - start)
                    if len(data) != expected:
                        raise RuntimeError(
                            f"Short Range response: {len(data)} != {expected}"
                        )
                    if content_total is not None:
                        self.remote_size = content_total
                    self.request_count += 1
                    self.bytes_fetched += len(data)
                    return data
            except (urllib.error.URLError, TimeoutError, OSError, RuntimeError) as exc:
                last_error = exc
                if attempt < self.max_retries:
                    time.sleep(min(20, 2 * attempt))
        raise RuntimeError(
            f"Remote Range failed after {self.max_retries} attempts: "
            f"{start}-{end}: {last_error}"
        )

def decompress_bgzf_blocks(
    payload: bytes, base_offset: int
) -> list[tuple[int, bytes, int]]:
    results: list[tuple[int, bytes, int]] = []
    cursor = 0
    while cursor + 18 <= len(payload):
        if payload[cursor : cursor + 2] != b"\x1f\x8b":
            raise ValueError("The requested Range does not start at a BGZF block.")
        xlen = struct.unpack_from("<H", payload, cursor + 10)[0]
        block_size = struct.unpack_from("<H", payload, cursor + 16)[0] + 1
        if block_size < 28 or cursor + block_size > len(payload):
            break
        payload_start = cursor + 12 + xlen
        payload_end = cursor + block_size - 8
        block = zlib.decompress(payload[payload_start:payload_end], -15)
        results.append((base_offset + cursor, block, block_size))
        cursor += block_size
    return results


class TabixIndex:
    def __init__(self, path: Path) -> None:
        with gzip.open(path, "rb") as handle:
            data = handle.read()
        if data[:4] != b"TBI\x01":
            raise ValueError("The local index is not a TBI file.")
        (
            self.n_ref,
            self.format,
            self.col_seq,
            self.col_beg,
            self.col_end,
            self.meta,
            self.skip,
            names_length,
        ) = struct.unpack_from("<8i", data, 4)
        names_start = 36
        names_raw = data[names_start : names_start + names_length]
        self.names = [
            name.decode("ascii") for name in names_raw.rstrip(b"\x00").split(b"\x00")
        ]
        if len(self.names) != self.n_ref:
            raise ValueError("TBI reference count does not match names.")

        offset = names_start + names_length
        self.references: list[dict] = []
        for _ in range(self.n_ref):
            n_bin = struct.unpack_from("<i", data, offset)[0]
            offset += 4
            bins: dict[int, list[tuple[int, int]]] = {}
            for _ in range(n_bin):
                bin_id, n_chunk = struct.unpack_from("<Ii", data, offset)
                offset += 8
                chunks = []
                for _ in range(n_chunk):
                    chunk_beg, chunk_end = struct.unpack_from("<QQ", data, offset)
                    offset += 16
                    chunks.append((chunk_beg, chunk_end))
                bins[bin_id] = chunks
            n_intv = struct.unpack_from("<i", data, offset)[0]
            offset += 4
            intervals = list(
                struct.unpack_from(f"<{n_intv}Q", data, offset)
            ) if n_intv else []
            offset += 8 * n_intv
            self.references.append({"bins": bins, "intervals": intervals})
        self.name_to_index = {
            name: index for index, name in enumerate(self.names)
        }

    def query_chunks(self, chromosome: str, start: int, end: int) -> list[tuple[int, int]]:
        ref_index = self.name_to_index.get(chromosome)
        if ref_index is None:
            return []
        reference = self.references[ref_index]
        start0 = max(0, start - 1)
        end0 = max(start0 + 1, end)
        bins = reg2bins(start0, end0)
        chunks = [
            chunk
            for bin_id in bins
            for chunk in reference["bins"].get(bin_id, [])
        ]
        intervals = reference["intervals"]
        if intervals:
            linear_index = min(start0 >> 14, len(intervals) - 1)
            minimum_offset = intervals[linear_index]
            chunks = [chunk for chunk in chunks if chunk[1] > minimum_offset]
        if not chunks:
            return []
        chunks.sort()
        merged = [chunks[0]]
        for begin, finish in chunks[1:]:
            last_begin, last_finish = merged[-1]
            if begin <= last_finish:
                merged[-1] = (last_begin, max(last_finish, finish))
            else:
                merged.append((begin, finish))
        return merged


def reg2bins(begin: int, end: int) -> list[int]:
    end -= 1
    bins = [0]
    for offset, shift in ((1, 26), (9, 23), (73, 20), (585, 17), (4681, 14)):
        first = offset + (begin >> shift)
        last = offset + (end >> shift)
        bins.extend(range(first, last + 1))
    return bins


def extract_virtual_range(
    reader: RemoteRangeReader,
    chunk_begin: int,
    chunk_end: int,
) -> bytes:
    compressed_begin = chunk_begin >> 16
    compressed_end = chunk_end >> 16
    payload = reader.fetch(compressed_begin, compressed_end + 65535)
    blocks = decompress_bgzf_blocks(payload, compressed_begin)
    if not blocks:
        raise RuntimeError("No complete BGZF blocks were returned for a chunk.")

    pieces: list[bytes] = []
    for block_offset, block_data, _ in blocks:
        block_begin = block_offset << 16
        block_end = (block_offset + 65536) << 16
        if block_end <= chunk_begin or block_begin > chunk_end:
            continue
        slice_begin = (chunk_begin & 0xFFFF) if block_offset == compressed_begin else 0
        if block_offset == compressed_end:
            slice_end = chunk_end & 0xFFFF
        else:
            slice_end = len(block_data)
        if slice_end > slice_begin:
            pieces.append(block_data[slice_begin:slice_end])
        if block_offset >= compressed_end:
            break
    return b"".join(pieces)


def fetch_header(reader: RemoteRangeReader) -> tuple[list[str], str]:
    payload = reader.fetch(0, 131071)
    blocks = decompress_bgzf_blocks(payload, 0)
    text = b"".join(block for _, block, _ in blocks).decode("utf-8", errors="replace")
    lines = text.splitlines()
    if not lines or not lines[0].startswith("molecular_trait_id\t"):
        raise RuntimeError("Could not recover the QTD000346 header from Range.")
    return lines[0].split("\t"), lines[0]


def parse_candidate(candidate: dict[str, str]) -> dict | None:
    if candidate.get("mapping_status") != "mapped_grch38":
        return None
    if not candidate.get("ensembl_gene_id") or not candidate.get("chr"):
        return None
    try:
        start = int(candidate["start"])
        end = int(candidate["end"])
        strand = int(candidate["strand"])
    except (KeyError, TypeError, ValueError):
        return None
    return {
        "candidate_order": int(candidate["candidate_order"]),
        "gene_symbol": candidate["gene_symbol"],
        "ensembl_gene_id": candidate["ensembl_gene_id"],
        "chr": candidate["chr"],
        "start": start,
        "end": end,
        "strand": strand,
        "tss": start if strand == 1 else end,
    }


def audit_base(candidate: dict[str, str]) -> dict:
    return {
        "candidate_order": candidate["candidate_order"],
        "gene_symbol": candidate["gene_symbol"],
        "ensembl_gene_id": candidate.get("ensembl_gene_id", ""),
        "chr": candidate.get("chr", ""),
        "tss": "",
        "region_start": "",
        "region_end": "",
        "autosomal": "",
        "mhc_region": "",
        "query_status": "",
        "n_chunks": 0,
        "n_raw_records": 0,
        "n_gene_snp_records": 0,
        "n_unique_gene_snps": 0,
        "fetched_bytes": 0,
        "remote_requests": 0,
        "error_message": "",
    }


def write_csv(path: Path, rows: list[dict], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def resolve_project_path(value: Path) -> Path:
    path = value if value.is_absolute() else PROJECT_ROOT / value
    return path.resolve()


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--remote-url", default=DEFAULT_REMOTE_URL)
    parser.add_argument("--index-url", default=DEFAULT_INDEX_URL)
    parser.add_argument("--local-index", type=Path, default=DEFAULT_LOCAL_INDEX)
    parser.add_argument("--candidate-map", type=Path, default=DEFAULT_CANDIDATES)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--region-audit", type=Path, default=DEFAULT_REGION_AUDIT)
    parser.add_argument("--header-audit", type=Path, default=DEFAULT_HEADER_AUDIT)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--window-bp", type=int, default=2_000_000)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--candidate-order", type=int, action="append")
    args = parser.parse_args()
    if not 1 <= args.workers <= 8:
        raise RuntimeError("--workers must be between 1 and 8.")

    for attribute in (
        "local_index",
        "candidate_map",
        "output",
        "region_audit",
        "header_audit",
        "manifest",
    ):
        setattr(args, attribute, resolve_project_path(getattr(args, attribute)))

    marker = PROJECT_ROOT / "analysis" / "00_setup" / "analysis_lock_v1.md"
    if not marker.exists():
        raise RuntimeError("Run the Week 24 eQTL fetch from the project root.")
    if not args.local_index.exists():
        raise RuntimeError(f"Local TBI index is missing: {args.local_index}")

    index = TabixIndex(args.local_index)
    if index.format not in (0, 2):
        raise RuntimeError(f"Unexpected TBI format value: {index.format}")

    with args.candidate_map.open("r", encoding="utf-8-sig", newline="") as handle:
        candidate_rows = list(csv.DictReader(handle))
    if len(candidate_rows) != 80:
        raise RuntimeError("Candidate map must contain 80 locked strict-core rows.")

    selected_orders = set(args.candidate_order or [])
    source_remote_size = (
        DEFAULT_REMOTE_BYTES
        if args.remote_url == DEFAULT_REMOTE_URL
        else None
    )
    header_reader = RemoteRangeReader(
        args.remote_url,
        remote_size=source_remote_size,
    )
    fields, header_line = fetch_header(header_reader)
    required_fields = {
        "molecular_trait_id",
        "chromosome",
        "position",
        "ref",
        "alt",
        "variant",
        "maf",
        "pvalue",
        "beta",
        "se",
        "type",
        "rsid",
    }
    missing_fields = sorted(required_fields - set(fields))
    if missing_fields:
        raise RuntimeError(f"QTD000346 header is missing fields: {missing_fields}")
    field_index = {field: position for position, field in enumerate(fields)}

    header_audit = [{
        "resource_id": "QTD000346_all_remote",
        "remote_url": args.remote_url,
        "index_url": args.index_url,
        "local_index_path": str(args.local_index.relative_to(PROJECT_ROOT)),
        "local_index_bytes": args.local_index.stat().st_size,
        "local_index_sha256": sha256_file(args.local_index),
        "remote_bytes": source_remote_size or "",
        "tabix_format": index.format,
        "sequence_column": index.col_seq,
        "begin_column": index.col_beg,
        "end_column": index.col_end,
        "header": header_line,
        "header_field_count": len(fields),
        "required_fields_present": "TRUE",
        "access_date": "2026-11-20",
    }]
    write_csv(args.header_audit, header_audit, list(header_audit[0]))

    region_audit: list[dict] = []
    output_rows: dict[tuple, dict] = {}

    def fetch_candidate(candidate: dict[str, str]) -> tuple[dict, dict[tuple, dict]]:
        order = int(candidate["candidate_order"])
        parsed = parse_candidate(candidate)
        base = audit_base(candidate)
        unique_rows: dict[tuple, dict] = {}
        if parsed is None:
            base["query_status"] = "not_queried_gene_not_mapped"
            return base, unique_rows
        chromosome = parsed["chr"]
        base["tss"] = parsed["tss"]
        base["autosomal"] = chromosome.isdigit() and 1 <= int(chromosome) <= 22
        base["mhc_region"] = (
            chromosome == "6"
            and parsed["start"] <= 35_000_000
            and parsed["end"] >= 25_000_000
        )
        if not base["autosomal"]:
            base["query_status"] = "not_queried_non_autosomal"
            return base, unique_rows

        region_start = max(1, parsed["tss"] - args.window_bp)
        region_end = parsed["tss"] + args.window_bp
        base["region_start"] = region_start
        base["region_end"] = region_end
        reader = RemoteRangeReader(
            args.remote_url,
            remote_size=source_remote_size,
        )
        try:
            chunks = index.query_chunks(chromosome, region_start, region_end)
            base["n_chunks"] = len(chunks)
            if not chunks:
                base["query_status"] = "no_remote_tabix_chunks"
            else:
                gene_rows: list[dict] = []
                for chunk_begin, chunk_end in chunks:
                    text = extract_virtual_range(reader, chunk_begin, chunk_end)
                    for line in text.decode("utf-8", errors="strict").splitlines():
                        values = line.split("\t")
                        if len(values) != len(fields):
                            continue
                        if values[field_index["molecular_trait_id"]] != parsed[
                            "ensembl_gene_id"
                        ]:
                            continue
                        if values[field_index["chromosome"]] != chromosome:
                            continue
                        try:
                            position = int(values[field_index["position"]])
                        except ValueError:
                            continue
                        if position < region_start or position > region_end:
                            continue
                        if values[field_index["type"]] != "SNP":
                            continue
                        row = {
                            key: values[field_index[key]] if key in field_index else ""
                            for key in OUTPUT_COLUMNS
                        }
                        row.update({
                            "candidate_order": order,
                            "gene_symbol": parsed["gene_symbol"],
                            "ensembl_gene_id": parsed["ensembl_gene_id"],
                            "region_chr": chromosome,
                            "region_start": region_start,
                            "region_end": region_end,
                        })
                        gene_rows.append(row)

                candidate_rows_by_key = {
                    (
                        row["molecular_trait_id"],
                        row["variant"],
                        row["rsid"],
                        row["chromosome"],
                        row["position"],
                        row["ref"],
                        row["alt"],
                    ): row
                    for row in gene_rows
                }
                unique_rows = {
                    (order, *key): row
                    for key, row in candidate_rows_by_key.items()
                }
                base["n_raw_records"] = len(gene_rows)
                base["n_gene_snp_records"] = len(gene_rows)
                base["n_unique_gene_snps"] = len(candidate_rows_by_key)
                base["query_status"] = (
                    "fetched_gene_snps"
                    if candidate_rows_by_key
                    else "fetched_no_gene_snps"
                )
        except Exception as exc:
            base["query_status"] = "remote_fetch_error"
            base["error_message"] = f"{type(exc).__name__}: {exc}"
        base["remote_requests"] = reader.request_count
        base["fetched_bytes"] = reader.bytes_fetched
        return base, unique_rows

    selected_candidates = [
        candidate
        for candidate in candidate_rows
        if not selected_orders
        or int(candidate["candidate_order"]) in selected_orders
    ]
    worker_count = max(1, min(args.workers, len(selected_candidates) or 1))
    with concurrent.futures.ThreadPoolExecutor(
        max_workers=worker_count
    ) as executor:
        future_map = {
            executor.submit(fetch_candidate, candidate): candidate
            for candidate in selected_candidates
        }
        for future in concurrent.futures.as_completed(future_map):
            candidate = future_map[future]
            base, fetched_rows = future.result()
            output_rows.update(fetched_rows)
            region_audit.append(base)
            print(
                f"order={base['candidate_order']} "
                f"gene={base['gene_symbol']} "
                f"status={base['query_status']} "
                f"snps={base['n_unique_gene_snps']}",
                flush=True,
            )

    if selected_orders:
        unselected = [
            row for row in candidate_rows
            if int(row["candidate_order"]) not in selected_orders
        ]
        for candidate in unselected:
            region_audit.append({
                **audit_base(candidate),
                "query_status": "not_queried_test_subset",
            })
    region_audit.sort(key=lambda row: int(row["candidate_order"]))

    args.output.parent.mkdir(parents=True, exist_ok=True)
    sorted_rows = [output_rows[key] for key in sorted(output_rows)]
    with gzip.open(args.output, "wt", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=OUTPUT_COLUMNS,
            extrasaction="ignore",
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(sorted_rows)

    audit_columns = list(region_audit[0])
    write_csv(args.region_audit, region_audit, audit_columns)

    manifest = {
        "resource": "QTD000346.all.tsv.gz",
        "remote_url": args.remote_url,
        "index_url": args.index_url,
        "local_index_path": str(args.local_index.relative_to(PROJECT_ROOT)),
        "local_index_bytes": args.local_index.stat().st_size,
        "local_index_sha256": sha256_file(args.local_index),
        "remote_bytes": source_remote_size,
        "window_bp": args.window_bp,
        "workers": worker_count,
        "candidate_rows": len(candidate_rows),
        "query_rows": len(region_audit),
        "fetched_region_rows": sum(
            row["query_status"].startswith("fetched_")
            for row in region_audit
        ),
        "remote_request_count": header_reader.request_count
        + sum(int(row["remote_requests"]) for row in region_audit),
        "remote_bytes_fetched": header_reader.bytes_fetched
        + sum(int(row["fetched_bytes"]) for row in region_audit),
        "output_rows": len(sorted_rows),
        "output_path": str(args.output.relative_to(PROJECT_ROOT)),
        "output_bytes": args.output.stat().st_size,
        "output_sha256": sha256_file(args.output),
        "output_delimiter": "tab",
        "access_start_date": "2026-11-20",
        "access_completion_date": "2026-11-21",
        "access_date": "2026-11-21",
        "access_method": "curl_http_range_bgzf_tbi_parallel",
        "notes": (
            "Rsamtools and Python urllib were unreliable for remote HTTPS on "
            "this network; the same TBI/BGZF ranges were fetched with the "
            "system curl and audited for HTTP 206 and byte counts."
        ),
    }
    args.manifest.parent.mkdir(parents=True, exist_ok=True)
    with args.manifest.open("w", encoding="utf-8") as handle:
        json.dump(manifest, handle, indent=2, ensure_ascii=False)
        handle.write("\n")

    print(f"QTD region rows: {len(sorted_rows)}")
    print(f"Remote requests: {manifest['remote_request_count']}")
    print(f"Remote bytes fetched: {manifest['remote_bytes_fetched']}")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as error:
        print(f"ERROR: {type(error).__name__}: {error}", file=sys.stderr)
        raise
