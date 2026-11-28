from __future__ import annotations

import csv
import gzip
import hashlib
import re
from collections import Counter
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[2]
RAW_ROOT = PROJECT_ROOT / "data" / "raw"
OUTPUT = PROJECT_ROOT / "results" / "tables" / "p0_file_validation_v1.csv"
CHECKSUM_OUTPUT = PROJECT_ROOT / "results" / "tables" / "p0_sha256sums_v1.txt"


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def inspect_text_lines(lines) -> dict:
    line_count = 0
    first_line = ""
    series_sample_ids = 0
    gsm_blocks = 0
    in_matrix_table = False
    matrix_header_columns = 0
    matrix_data_rows = 0

    for raw_line in lines:
        line = raw_line.rstrip("\r\n")
        line_count += 1
        if not first_line and line.strip():
            first_line = line[:300]
        if line.startswith("!Series_sample_id"):
            series_sample_ids += 1
        if line.startswith("^SAMPLE"):
            gsm_blocks += 1
        if line.startswith("!series_matrix_table_begin"):
            in_matrix_table = True
            continue
        if line.startswith("!series_matrix_table_end"):
            in_matrix_table = False
            continue
        if in_matrix_table and line.strip():
            columns = len(line.split("\t"))
            if matrix_header_columns == 0:
                matrix_header_columns = max(columns - 1, 0)
            else:
                matrix_data_rows += 1

    return {
        "line_count": line_count,
        "first_line": first_line,
        "series_sample_ids": series_sample_ids,
        "gsm_blocks": gsm_blocks,
        "matrix_header_columns": matrix_header_columns,
        "matrix_data_rows": matrix_data_rows,
    }


def inspect_processed_table(path: Path) -> dict:
    if path.suffix == ".gz":
        handle = gzip.open(path, "rt", encoding="utf-8", errors="replace", newline="")
    else:
        handle = path.open("rt", encoding="utf-8", errors="replace", newline="")

    with handle:
        preview = []
        for line in handle:
            if line.strip():
                preview.append(line.rstrip("\r\n"))
            if len(preview) == 10:
                break

        if not preview:
            raise ValueError("processed table is empty")

        delimiter = max(
            ("\t", ","),
            key=lambda candidate: sum(line.count(candidate) for line in preview[:3]),
        )
        if sum(line.count(delimiter) for line in preview[:3]) == 0:
            delimiter = "whitespace"

        def split_line(line: str) -> list[str]:
            if delimiter == "whitespace":
                return re.split(r"\s+", line.strip())
            return next(csv.reader([line], delimiter=delimiter))

        nonempty_counts = [sum(bool(value.strip()) for value in split_line(line)) for line in preview]
        threshold = max(nonempty_counts) * 0.5
        header_index = next(
            index for index, nonempty_count in enumerate(nonempty_counts) if nonempty_count >= threshold
        )
        header_columns = len(split_line(preview[header_index]))
        data_column_counts = [
            len(split_line(line))
            for line in preview[header_index + 1 :]
            if line.strip()
        ]
        data_column_counts.extend(len(split_line(line)) for line in handle if line.strip())
        column_modes = Counter(data_column_counts)
        modal_columns = column_modes.most_common(1)[0][0] if column_modes else 0
        structure_status = "match" if modal_columns == header_columns else "header_data_mismatch"

    return {
        "processed_header_row": header_index + 1,
        "processed_delimiter": "SPACE" if delimiter == "whitespace" else repr(delimiter),
        "processed_columns": header_columns,
        "processed_data_column_mode": modal_columns,
        "processed_data_column_min": min(data_column_counts) if data_column_counts else "",
        "processed_data_column_max": max(data_column_counts) if data_column_counts else "",
        "processed_data_rows": len(data_column_counts),
        "processed_structure_status": structure_status,
    }


def main() -> None:
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    rows = []

    for path in sorted(RAW_ROOT.rglob("*")):
        if not path.is_file() or path.name == "README.md":
            continue

        relative = path.relative_to(RAW_ROOT).as_posix()
        record = {
            "relative_path": relative,
            "size_bytes": path.stat().st_size,
            "sha256": sha256_file(path),
            "gzip_ok": "",
            "line_count": "",
            "first_line": "",
            "series_sample_ids": "",
            "gsm_blocks": "",
            "matrix_header_columns": "",
            "matrix_data_rows": "",
            "processed_header_row": "",
            "processed_delimiter": "",
            "processed_columns": "",
            "processed_data_column_mode": "",
            "processed_data_column_min": "",
            "processed_data_column_max": "",
            "processed_data_rows": "",
            "processed_structure_status": "",
            "validation_status": "ok",
            "error": "",
        }

        try:
            if path.suffix == ".gz":
                with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
                    text_info = inspect_text_lines(handle)
                record["gzip_ok"] = "true"
                record.update(text_info)
                if "series_matrix" not in path.name:
                    record.update(inspect_processed_table(path))
            elif path.suffix.lower() == ".txt":
                with path.open("rt", encoding="utf-8", errors="replace") as handle:
                    text_info = inspect_text_lines(handle)
                record.update(text_info)
            else:
                record["validation_status"] = "skipped_unknown_type"
        except Exception as exc:
            record["gzip_ok"] = "false" if path.suffix == ".gz" else ""
            record["validation_status"] = "failed"
            record["error"] = str(exc)

        rows.append(record)

    with OUTPUT.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    with CHECKSUM_OUTPUT.open("w", encoding="ascii", newline="\n") as handle:
        for row in rows:
            handle.write(f"{row['sha256']}  {row['relative_path']}\n")

    print(f"Validated {len(rows)} files")
    print(OUTPUT)
    print(CHECKSUM_OUTPUT)


if __name__ == "__main__":
    main()
