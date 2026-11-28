from __future__ import annotations

import csv
import gzip
import re
from collections import Counter, defaultdict
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[2]
METADATA_RAW = PROJECT_ROOT / "data" / "metadata" / "raw"
RAW_DATA = PROJECT_ROOT / "data" / "raw"
METADATA_OUT = PROJECT_ROOT / "data" / "metadata"

DATASETS = {
    "GSE165004": {
        "axis": "RPL",
        "planned_role": "primary_discovery",
        "matrix": RAW_DATA / "GSE165004" / "GSE165004_series_matrix.txt.gz",
        "metadata": METADATA_RAW / "GSE165004" / "GSE165004_gsm_brief.txt",
    },
    "GSE183555": {
        "axis": "RPL",
        "planned_role": "external_directional_replication",
        "matrix": RAW_DATA / "GSE183555" / "GSE183555_series_matrix.txt.gz",
        "metadata": METADATA_RAW / "GSE183555" / "GSE183555_gsm_brief.txt",
    },
    "GSE65099": {
        "axis": "RPL",
        "planned_role": "conditional_external_replication",
        "matrix": RAW_DATA / "GSE65099" / "GSE65099_series_matrix.txt.gz",
        "metadata": METADATA_RAW / "GSE65099" / "GSE65099_gsm_brief.txt",
    },
    "GSE203346": {
        "axis": "GDM",
        "planned_role": "primary_discovery",
        "matrix": RAW_DATA / "GSE203346" / "GSE203346_series_matrix.txt.gz",
        "metadata": METADATA_RAW / "GSE203346" / "GSE203346_gsm_brief.txt",
    },
    "GSE70493": {
        "axis": "GDM",
        "planned_role": "external_replication",
        "matrix": RAW_DATA / "GSE70493" / "GSE70493_series_matrix.txt.gz",
        "metadata": METADATA_RAW / "GSE70493" / "GSE70493_gsm_brief.txt",
    },
}

SAMPLE_FIELDS = [
    "dataset_accession",
    "axis",
    "planned_role",
    "gsm_id",
    "sample_title",
    "series_matrix_present",
    "source_subject_id",
    "subject_id_confidence",
    "subject_id_evidence",
    "tissue",
    "tissue_detail",
    "native_group",
    "analysis_group",
    "group_assignment_note",
    "replicate_group_id",
    "technical_replicate_index",
    "technical_replicate_count",
    "sample_unit",
    "map_status",
    "inclusion_status",
    "age_years",
    "bmi",
    "gestational_week",
    "cycle_day",
    "cycle_phase",
    "maternal_weight_kg",
    "maternal_height_cm",
    "ogtt_1h_mmol_l",
    "ogtt_2h_mmol_l",
    "birth_weight_g",
    "prior_loss_count",
    "live_birth_count",
    "fetal_sex",
    "library_or_array_batch",
    "available_covariates",
    "source_description",
]


def parse_geo_brief(path: Path) -> list[dict[str, list[str]]]:
    records: list[dict[str, list[str]]] = []
    current: dict[str, list[str]] | None = None

    with path.open("rt", encoding="utf-8", errors="replace") as handle:
        for raw_line in handle:
            line = raw_line.rstrip("\r\n")
            if line.startswith("^SAMPLE"):
                if current is not None:
                    records.append(current)
                current = {}
            elif current is not None and line.startswith("!Sample_"):
                key, separator, value = line.partition(" = ")
                if separator:
                    current.setdefault(key.removeprefix("!Sample_"), []).append(value)

    if current is not None:
        records.append(current)
    return records


def series_matrix_gsm_ids(path: Path) -> list[str]:
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("!Sample_geo_accession"):
                return [value.strip().strip('"') for value in line.rstrip("\r\n").split("\t")[1:]]
    raise ValueError(f"series matrix has no GSM header: {path}")


def processed_matrix_header(path: Path) -> tuple[int, str, list[str]]:
    with gzip.open(path, "rt", encoding="utf-8", errors="replace", newline="") as handle:
        preview = []
        for line in handle:
            if line.strip():
                preview.append(line.rstrip("\r\n"))
            if len(preview) == 5:
                break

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
    header = [value.strip() for value in split_line(preview[header_index])]
    delimiter_label = "SPACE" if delimiter == "whitespace" else repr(delimiter)
    return header_index + 1, delimiter_label, header


def first(record: dict[str, list[str]], key: str, default: str = "") -> str:
    values = record.get(key, [])
    return values[0] if values else default


def characteristic_map(record: dict[str, list[str]]) -> dict[str, str]:
    output: dict[str, str] = {}
    for value in record.get("characteristics_ch1", []):
        key, separator, content = value.partition(": ")
        if separator:
            output[key.strip()] = content.strip()
    return output


def clean_value(value: str) -> str:
    value = value.strip()
    return "" if value.lower() in {"", "n/a", "na", "nan", "unknown"} else value


def numeric_text(value: str, digits: int | None = None) -> str:
    value = clean_value(value)
    if not value:
        return ""
    try:
        number = float(value)
    except ValueError:
        return value
    return str(round(number, digits)) if digits is not None else str(number).rstrip("0").rstrip(".")


def base_row(
    accession: str,
    config: dict[str, str],
    record: dict[str, list[str]],
    series_ids: set[str],
) -> dict[str, str]:
    gsm_id = first(record, "geo_accession")
    return {
        "dataset_accession": accession,
        "axis": config["axis"],
        "planned_role": config["planned_role"],
        "gsm_id": gsm_id,
        "sample_title": first(record, "title"),
        "series_matrix_present": "true" if gsm_id in series_ids else "false",
        "source_subject_id": "",
        "subject_id_confidence": "",
        "subject_id_evidence": "",
        "tissue": "",
        "tissue_detail": first(record, "source_name_ch1"),
        "native_group": "",
        "analysis_group": "",
        "group_assignment_note": "",
        "replicate_group_id": "",
        "technical_replicate_index": "1",
        "technical_replicate_count": "1",
        "sample_unit": "subject-tissue-library",
        "map_status": "mapped",
        "inclusion_status": "eligible",
        "age_years": "",
        "bmi": "",
        "gestational_week": "",
        "cycle_day": "",
        "cycle_phase": "",
        "maternal_weight_kg": "",
        "maternal_height_cm": "",
        "ogtt_1h_mmol_l": "",
        "ogtt_2h_mmol_l": "",
        "birth_weight_g": "",
        "prior_loss_count": "",
        "live_birth_count": "",
        "fetal_sex": "",
        "library_or_array_batch": "",
        "available_covariates": "",
        "source_description": "; ".join(record.get("description", [])),
    }


def map_gse165004(records: list[dict[str, list[str]]], series_ids: set[str]) -> list[dict[str, str]]:
    config = DATASETS["GSE165004"]
    rows = []
    for record in records:
        row = base_row("GSE165004", config, record, series_ids)
        title = row["sample_title"]
        match = re.search(r"_(\d+)$", title)
        cohort_code = "CTRL" if "Control" in title else "RPL" if "_RPL_" in title else "UIF"
        index = int(match.group(1)) if match else 0
        row["source_subject_id"] = f"GSE165004_{cohort_code}_{index:02d}"
        row["subject_id_confidence"] = "inferred_unique_sample"
        row["subject_id_evidence"] = "unique sample title; donor identifier not provided"
        row["tissue"] = "endometrium"
        characteristics = characteristic_map(record)
        native_group = characteristics.get("subject status/group", "")
        row["native_group"] = native_group
        row["analysis_group"] = (
            "Control" if native_group == "Control" else "RPL" if native_group == "patient with RPL" else "UIF"
        )
        row["cycle_phase"] = "mid_secretory_day19_21_cohort_level"
        row["available_covariates"] = "group;tissue;cohort_cycle_phase;age_under_35_cohort_level"
        row["group_assignment_note"] = "group from GSM characteristic"
        if row["analysis_group"] == "UIF":
            row["inclusion_status"] = "mapped_excluded_from_primary_comparison"
            row["group_assignment_note"] += "; UIF is not a normal control"
        rows.append(row)
    return rows


def map_gse183555(records: list[dict[str, list[str]]], series_ids: set[str]) -> list[dict[str, str]]:
    config = DATASETS["GSE183555"]
    rows = []
    for record in records:
        row = base_row("GSE183555", config, record, series_ids)
        characteristics = characteristic_map(record)
        subject_id = first(record, "description") or row["sample_title"].replace(" ", "_")
        row["source_subject_id"] = subject_id
        row["subject_id_confidence"] = "reported_sample_description"
        row["subject_id_evidence"] = "Sample_description provides C# or RPL# donor key"
        row["tissue"] = "endometrial_gland"
        row["native_group"] = characteristics.get("condition", "")
        row["analysis_group"] = "RPL" if "Recurrent" in row["native_group"] else "Control"
        row["cycle_phase"] = characteristics.get("stage of menstrual cycle", "")
        row["available_covariates"] = "group;tissue;cycle_phase"
        row["group_assignment_note"] = "group from GSM condition"
        rows.append(row)
    return rows


def map_gse65099(records: list[dict[str, list[str]]], series_ids: set[str]) -> list[dict[str, str]]:
    config = DATASETS["GSE65099"]
    rows = []
    for record in records:
        row = base_row("GSE65099", config, record, series_ids)
        characteristics = characteristic_map(record)
        title = row["sample_title"]
        row["source_subject_id"] = title
        row["subject_id_confidence"] = "title_derived_unique_donor_key"
        row["subject_id_evidence"] = "unique C# or M# sample title and BioSample relation"
        row["tissue"] = "endometrium"
        row["native_group"] = "Control" if title.startswith("C") else "RPL"
        row["analysis_group"] = row["native_group"]
        row["cycle_day"] = characteristics.get("cycle day", "")
        row["cycle_phase"] = "mid_luteal_window_of_implantation"
        row["age_years"] = characteristics.get("age", "")
        row["bmi"] = characteristics.get("bmi", "")
        row["prior_loss_count"] = characteristics.get("first trimester losses", "")
        row["live_birth_count"] = characteristics.get("live births", "")
        losses = clean_value(row["prior_loss_count"])
        if title == "C8":
            row["map_status"] = "mapped_flagged"
            row["inclusion_status"] = "eligible_with_sensitivity"
            row["group_assignment_note"] = (
                "source label Control conflicts with 5 prior first-trimester losses; "
                "retain for SAP inclusion/exclusion/C8-only sensitivity analyses"
            )
        else:
            row["group_assignment_note"] = "group inferred from C#/M# sample title"
        row["available_covariates"] = (
            "group;tissue;cycle_day;age;bmi;prior_loss_count;live_birth_count"
            + (";phenotype_label_discordance" if losses and int(float(losses)) >= 3 else "")
        )
        rows.append(row)
    return rows


def donor_covariates(records: list[dict[str, list[str]]]) -> dict[str, dict[str, str]]:
    candidates: dict[str, dict[str, str]] = defaultdict(dict)
    for record in records:
        title = first(record, "title")
        match = re.search(r"(17A\d+)", title)
        if not match:
            continue
        donor = match.group(1)
        characteristics = characteristic_map(record)
        field_map = {
            "group": "group",
            "ogtt_1h": "ogtt_1h_mmol_l",
            "ogtt_2h": "ogtt_2h_mmol_l",
            "maternal_weight": "maternal_weight_kg",
            "maternal_height": "maternal_height_cm",
            "gestational_week": "gestational_week",
            "maternal_age": "age_years",
            "birth_weight_infant": "birth_weight_g",
        }
        for source_key, target_key in field_map.items():
            value = clean_value(characteristics.get(source_key, ""))
            if value and not candidates[donor].get(target_key):
                candidates[donor][target_key] = value
    return dict(candidates)


def map_gse203346(records: list[dict[str, list[str]]], series_ids: set[str]) -> list[dict[str, str]]:
    config = DATASETS["GSE203346"]
    covariates = donor_covariates(records)
    rows = []
    donor_tissue_counts: Counter[tuple[str, str]] = Counter()

    for record in records:
        title = first(record, "title")
        match = re.search(r"(17A\d+)", title)
        if not match:
            raise ValueError(f"cannot derive donor ID from GSE203346 title: {title}")
        tissue_detail = first(record, "source_name_ch1")
        tissue = "placenta" if tissue_detail == "Placenta" else "cord_blood"
        donor = match.group(1)
        donor_tissue_counts[(donor, tissue)] += 1

    donor_tissue_index: Counter[tuple[str, str]] = Counter()
    for record in records:
        row = base_row("GSE203346", config, record, series_ids)
        title = row["sample_title"]
        donor = re.search(r"(17A\d+)", title).group(1)  # type: ignore[union-attr]
        tissue_detail = first(record, "source_name_ch1")
        tissue = "placenta" if tissue_detail == "Placenta" else "cord_blood"
        group = characteristic_map(record).get("group", "")
        donor_tissue_index[(donor, tissue)] += 1
        count = donor_tissue_counts[(donor, tissue)]

        row["source_subject_id"] = f"GSE203346:{donor}"
        row["subject_id_confidence"] = "title_derived_explicit_donor_id"
        row["subject_id_evidence"] = "17A donor identifier embedded in GSM title"
        row["tissue"] = tissue
        row["native_group"] = group
        row["analysis_group"] = group
        row["group_assignment_note"] = "group from GSM characteristic; donor group verified across tissues"
        row["replicate_group_id"] = f"GSE203346:{donor}:{tissue}"
        row["technical_replicate_index"] = str(donor_tissue_index[(donor, tissue)])
        row["technical_replicate_count"] = str(count)
        batch_match = re.search(r"_(L\d+)$", title)
        row["library_or_array_batch"] = batch_match.group(1) if batch_match else ""
        if tissue == "cord_blood":
            row["inclusion_status"] = "mapped_not_in_primary_placental_comparison"

        donor_values = covariates.get(donor, {})
        row["age_years"] = donor_values.get("age_years", "")
        row["gestational_week"] = donor_values.get("gestational_week", "")
        row["maternal_weight_kg"] = donor_values.get("maternal_weight_kg", "")
        row["maternal_height_cm"] = donor_values.get("maternal_height_cm", "")
        row["ogtt_1h_mmol_l"] = donor_values.get("ogtt_1h_mmol_l", "")
        row["ogtt_2h_mmol_l"] = donor_values.get("ogtt_2h_mmol_l", "")
        row["birth_weight_g"] = donor_values.get("birth_weight_g", "")
        weight = clean_value(row["maternal_weight_kg"])
        height = clean_value(row["maternal_height_cm"])
        if weight and height:
            row["bmi"] = numeric_text(str(float(weight) / (float(height) / 100) ** 2), digits=2)

        available = [
            "group",
            "tissue",
            "donor_id",
            "age",
            "bmi_derived",
            "gestational_week",
            "ogtt_1h",
            "ogtt_2h",
            "birth_weight",
            "library_batch",
        ]
        row["available_covariates"] = ";".join(available)
        rows.append(row)

    donor_groups: dict[str, set[str]] = defaultdict(set)
    for row in rows:
        donor_groups[row["source_subject_id"]].add(row["analysis_group"])
    conflicts = [donor for donor, groups in donor_groups.items() if len(groups) > 1]
    if conflicts:
        raise ValueError(f"GSE203346 donors with conflicting groups: {conflicts}")
    return rows


def map_gse70493(records: list[dict[str, list[str]]], series_ids: set[str]) -> list[dict[str, str]]:
    config = DATASETS["GSE70493"]
    counts: Counter[str] = Counter()
    parsed: list[tuple[dict[str, list[str]], str]] = []
    for record in records:
        title = first(record, "title")
        match = re.search(r"_ID(\d+)(?:_|$)", title)
        if not match:
            raise ValueError(f"cannot derive subject ID from GSE70493 title: {title}")
        donor = match.group(1)
        counts[donor] += 1
        parsed.append((record, donor))

    indexes: Counter[str] = Counter()
    rows = []
    for record, donor in parsed:
        row = base_row("GSE70493", config, record, series_ids)
        title = row["sample_title"]
        indexes[donor] += 1
        group_value = characteristic_map(record).get("gestational diabetes", "")
        row["source_subject_id"] = f"GSE70493:ID{donor}"
        row["subject_id_confidence"] = "title_derived_explicit_subject_id"
        row["subject_id_evidence"] = "ID number embedded in GSM title"
        row["tissue"] = "placenta"
        row["native_group"] = f"gestational diabetes: {group_value}"
        row["analysis_group"] = "GDM" if group_value == "Yes" else "Control"
        description = row["source_description"].lower()
        description_conflict = (
            row["analysis_group"] == "GDM" and "without maternal complications" in description
        ) or (
            row["analysis_group"] == "Control" and "case of gestational diabetes" in description
        )
        row["group_assignment_note"] = "group from GSM gestational diabetes characteristic and title"
        if description_conflict:
            row["map_status"] = "mapped_flagged"
            row["group_assignment_note"] += (
                "; Sample_description conflicts with the group field and is not used for assignment"
            )
        row["replicate_group_id"] = f"GSE70493:ID{donor}"
        row["technical_replicate_index"] = str(indexes[donor])
        row["technical_replicate_count"] = str(counts[donor])
        row["library_or_array_batch"] = "GPL17586"
        row["available_covariates"] = "group;tissue;subject_id;platform"
        rows.append(row)

    donor_groups: dict[str, set[str]] = defaultdict(set)
    for row in rows:
        donor_groups[row["source_subject_id"]].add(row["analysis_group"])
    conflicts = [donor for donor, groups in donor_groups.items() if len(groups) > 1]
    if conflicts:
        raise ValueError(f"GSE70493 subjects with conflicting groups: {conflicts}")
    return rows


def write_csv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def build_processed_matrix_column_map(
    rows_by_dataset: dict[str, list[dict[str, str]]],
) -> list[dict[str, str]]:
    matrix_specs = [
        (
            "GSE203346",
            RAW_DATA / "GSE203346" / "GSE203346_Normalized_log2TPM_matrix.txt.gz",
            "sample_title",
            1,
        ),
        (
            "GSE65099",
            RAW_DATA / "GSE65099" / "GSE65099_Lucas-Brosens_Processed_Data_TPMs.txt.gz",
            "sample_title",
            1,
        ),
        (
            "GSE183555",
            RAW_DATA / "GSE183555" / "GSE183555_endometrial_gland_raw_count_data.csv.gz",
            "source_description",
            1,
        ),
    ]
    output = []
    for accession, path, mapping_key, first_sample_column in matrix_specs:
        header_row, delimiter, header = processed_matrix_header(path)
        column_names = [value for value in header[first_sample_column:] if value.strip()]
        lookup: dict[str, list[dict[str, str]]] = defaultdict(list)
        for row in rows_by_dataset[accession]:
            lookup[row[mapping_key]].append(row)

        if len(column_names) != len(set(column_names)):
            raise ValueError(f"duplicate processed matrix column names in {accession}")
        missing = [column for column in column_names if column not in lookup]
        if missing:
            raise ValueError(f"processed matrix columns absent from sample map in {accession}: {missing}")
        if len(lookup) != len(column_names):
            raise ValueError(
                f"sample map and processed matrix column count differ in {accession}: "
                f"{len(lookup)} vs {len(column_names)}"
            )

        for column_index, column_name in enumerate(column_names, start=1):
            matches = lookup[column_name]
            if len(matches) != 1:
                raise ValueError(f"processed matrix column maps to multiple GSMs in {accession}: {column_name}")
            row = matches[0]
            output.append(
                {
                    "dataset_accession": accession,
                    "matrix_file": path.relative_to(PROJECT_ROOT).as_posix(),
                    "header_row": str(header_row),
                    "delimiter": delimiter,
                    "matrix_column_index": str(column_index),
                    "matrix_column_name": column_name,
                    "gsm_id": row["gsm_id"],
                    "source_subject_id": row["source_subject_id"],
                    "tissue": row["tissue"],
                    "analysis_group": row["analysis_group"],
                    "mapping_basis": mapping_key,
                    "validation_status": "pass",
                }
            )
    return output


def build_sample_unit_audit(rows_by_dataset: dict[str, list[dict[str, str]]]) -> list[dict[str, str]]:
    audit = []
    for accession, rows in rows_by_dataset.items():
        config = DATASETS[accession]
        subjects = {row["source_subject_id"] for row in rows}
        subject_groups: dict[str, set[str]] = defaultdict(set)
        subject_tissue: Counter[tuple[str, str]] = Counter()
        tissue_counts: Counter[str] = Counter()
        donor_library_counts: Counter[str] = Counter()
        for row in rows:
            subject_groups[row["source_subject_id"]].add(row["analysis_group"])
            subject_tissue[(row["source_subject_id"], row["tissue"])] += 1
            tissue_counts[row["tissue"]] += 1
            donor_library_counts[row["source_subject_id"]] += 1

        subject_group_counts: Counter[str] = Counter(
            next(iter(groups)) for groups in subject_groups.values() if len(groups) == 1
        )
        gsm_group_counts = Counter(row["analysis_group"] for row in rows)
        replicate_subjects = {
            donor
            for (donor, _tissue), count in subject_tissue.items()
            if count > 1
        }

        if accession == "GSE165004":
            primary_subjects = {
                row["source_subject_id"] for row in rows if row["analysis_group"] in {"Control", "RPL"}
            }
            primary_unit = "one endometrial sample per subject; Control vs RPL"
        elif accession == "GSE203346":
            primary_subjects = {
                row["source_subject_id"] for row in rows if row["tissue"] == "placenta"
            }
            primary_unit = "one donor-level placental value after duplicate-library aggregation"
        else:
            primary_subjects = subjects
            primary_unit = "one sample per subject"

        audit.append(
            {
                "dataset_accession": accession,
                "axis": config["axis"],
                "planned_role": config["planned_role"],
                "metadata_gsm_count": str(len(rows)),
                "mapping_rows": str(len(rows)),
                "mapped_gsm_count": str(sum(row["series_matrix_present"] == "true" for row in rows)),
                "unique_subject_count": str(len(subjects)),
                "tissue_count": str(len(tissue_counts)),
                "subject_tissue_units": str(len(subject_tissue)),
                "technical_library_excess": str(len(rows) - len(subject_tissue)),
                "replicate_subject_count": str(len(replicate_subjects)),
                "subject_groups": ";".join(f"{key}:{value}" for key, value in sorted(subject_group_counts.items())),
                "gsm_groups": ";".join(f"{key}:{value}" for key, value in sorted(gsm_group_counts.items())),
                "gsm_by_tissue": ";".join(f"{key}:{value}" for key, value in sorted(tissue_counts.items())),
                "primary_comparison_subject_count": str(len(primary_subjects)),
                "primary_comparison_unit": primary_unit,
                "group_conflict_subject_count": str(sum(len(groups) > 1 for groups in subject_groups.values())),
                "conclusion": (
                    "GSM count is not the independent-subject count; aggregate duplicate subject-tissue libraries"
                    if len(rows) != len(subject_tissue)
                    else "One mapped library per subject-tissue unit"
                ),
            }
        )
    return audit


def build_mapping_validation(
    rows_by_dataset: dict[str, list[dict[str, str]]],
    series_by_dataset: dict[str, list[str]],
) -> list[dict[str, str]]:
    output = []
    for accession, rows in rows_by_dataset.items():
        metadata_ids = [row["gsm_id"] for row in rows]
        series_ids = series_by_dataset[accession]
        metadata_set = set(metadata_ids)
        series_set = set(series_ids)
        status = (
            "pass"
            if metadata_set == series_set
            and len(metadata_ids) == len(metadata_set)
            and len(series_ids) == len(series_set)
            else "fail"
        )
        output.append(
            {
                "dataset_accession": accession,
                "metadata_gsm_count": str(len(metadata_ids)),
                "series_matrix_gsm_count": str(len(series_ids)),
                "metadata_unique_gsm_count": str(len(metadata_set)),
                "series_matrix_unique_gsm_count": str(len(series_set)),
                "metadata_only_gsm": ";".join(sorted(metadata_set - series_set)),
                "series_only_gsm": ";".join(sorted(series_set - metadata_set)),
                "all_rows_series_present": str(all(row["series_matrix_present"] == "true" for row in rows)).lower(),
                "validation_status": status,
            }
        )
    return output


def build_independence_map() -> list[dict[str, str]]:
    fields = [
        "accession",
        "axis",
        "relationship_to",
        "relationship_type",
        "donor_overlap",
        "count_as_independent_study",
        "may_supply_external_validation",
        "allowed_role",
        "evidence_status",
        "note",
    ]
    rows = [
        [
            "GSE165004",
            "RPL",
            "",
            "standalone",
            "none_known",
            "yes",
            "no",
            "RPL primary discovery",
            "P0 metadata and matrix audited",
            "Only Control vs RPL enters the primary comparison; UIF is excluded.",
        ],
        [
            "GSE183555",
            "RPL",
            "",
            "independent_external",
            "none_known",
            "yes",
            "yes",
            "RPL external directional replication",
            "P0 metadata and matrix audited",
            "Endometrial gland transcriptome is not equivalent to whole endometrium.",
        ],
        [
            "GSE65099",
            "RPL",
            "",
            "independent_external",
            "none_known",
            "yes",
            "yes",
            "RPL conditional external replication",
            "P0 metadata and matrix audited",
            "C8 has a Control label but five prior losses; prespecified sensitivity analyses apply.",
        ],
        [
            "GSE203346",
            "GDM",
            "",
            "standalone",
            "none_known",
            "yes",
            "no",
            "GDM primary discovery using placenta",
            "P0 metadata and matrix audited",
            "84 GSM map to 41 donors and 82 donor-tissue units; two extra placental libraries are technical replicates.",
        ],
        [
            "GSE70493",
            "GDM",
            "",
            "independent_external",
            "none_known",
            "yes",
            "yes",
            "GDM external replication",
            "P0 metadata and matrix audited",
            "63 GSM map to 55 subjects; four subjects have three technical libraries.",
        ],
        [
            "GSE203169",
            "GDM",
            "GSE203346",
            "same_donor_omics",
            "same_41_donors_planned",
            "no",
            "no",
            "same-donor expression-methylation pairing only",
            "manifest only; P1 not opened in week 3",
            "Never count as independent external validation of GSE203346.",
        ],
        [
            "GSE203353",
            "STRUCTURE",
            "GSE203346;GSE203169",
            "parent_superseries",
            "component_series_overlap",
            "no",
            "no",
            "structural mapping only",
            "manifest only; P2 not opened in week 3",
            "Do not count parent and component series as separate studies.",
        ],
        [
            "GSE70494",
            "STRUCTURE",
            "GSE70493",
            "related_superseries",
            "related_series_overlap",
            "no",
            "no",
            "structural mapping only",
            "manifest only; P2 not opened in week 3",
            "Confirm series relation before any metadata parsing in a later P2 task.",
        ],
    ]
    return [dict(zip(fields, row, strict=True)) for row in rows]


def build_covariate_availability(rows_by_dataset: dict[str, list[dict[str, str]]]) -> list[dict[str, str]]:
    variables = [
        "donor_id",
        "tissue",
        "group",
        "age_years",
        "bmi",
        "gestational_week",
        "ogtt_1h",
        "ogtt_2h",
        "cycle_phase",
        "prior_loss_count",
        "live_birth_count",
        "birth_weight",
        "fetal_sex",
        "library_or_array_batch",
    ]
    status = {
        "GSE165004": {
            "donor_id": ("partial", "unique sample-derived subject key; no source donor ID"),
            "tissue": ("available", "one endometrial tissue per GSM"),
            "group": ("available", "Control, RPL or UIF"),
            "age_years": ("missing", "cohort states age under 35; exact age not in GSM"),
            "bmi": ("missing", "not provided"),
            "gestational_week": ("not_applicable", "non-pregnant endometrial sampling"),
            "ogtt_1h": ("not_applicable", "not a GDM dataset"),
            "ogtt_2h": ("not_applicable", "not a GDM dataset"),
            "cycle_phase": ("partial", "series states day 19-21; exact day not in GSM"),
            "prior_loss_count": ("missing", "RPL definition available; exact count not in GSM"),
            "live_birth_count": ("missing", "cohort inclusion summarized; exact count not in GSM"),
            "birth_weight": ("not_applicable", "non-pregnant sampling"),
            "fetal_sex": ("not_applicable", "non-pregnant sampling"),
            "library_or_array_batch": ("partial", "platform GPL16699 identifiable; processing batch absent"),
        },
        "GSE183555": {
            "donor_id": ("available", "C#/RPL# donor-like key in Sample_description"),
            "tissue": ("available", "endometrial gland"),
            "group": ("available", "Control or RPL"),
            "age_years": ("missing", "not in GSM metadata"),
            "bmi": ("missing", "not in GSM metadata"),
            "gestational_week": ("not_applicable", "non-pregnant endometrial sampling"),
            "ogtt_1h": ("not_applicable", "not a GDM dataset"),
            "ogtt_2h": ("not_applicable", "not a GDM dataset"),
            "cycle_phase": ("available", "window of implantation"),
            "prior_loss_count": ("missing", "not in GSM metadata"),
            "live_birth_count": ("missing", "not in GSM metadata"),
            "birth_weight": ("not_applicable", "non-pregnant sampling"),
            "fetal_sex": ("not_applicable", "non-pregnant sampling"),
            "library_or_array_batch": ("partial", "platform GPL21697; processing batch absent"),
        },
        "GSE65099": {
            "donor_id": ("available", "unique C#/M# sample key"),
            "tissue": ("available", "endometrial pipelle biopsy"),
            "group": ("available", "C#/M# source group; C8 is discordant"),
            "age_years": ("available", "GSM characteristic"),
            "bmi": ("partial", "19/20 values; M10 is n/a"),
            "gestational_week": ("not_applicable", "non-pregnant endometrial sampling"),
            "ogtt_1h": ("not_applicable", "not a GDM dataset"),
            "ogtt_2h": ("not_applicable", "not a GDM dataset"),
            "cycle_phase": ("available", "LH+6 to LH+10 window-of-implantation samples"),
            "prior_loss_count": ("available", "GSM first trimester losses"),
            "live_birth_count": ("available", "GSM live births"),
            "birth_weight": ("not_applicable", "non-pregnant sampling"),
            "fetal_sex": ("not_applicable", "non-pregnant sampling"),
            "library_or_array_batch": ("partial", "platform GPL11154 and grouping available; technical batch absent"),
        },
        "GSE203346": {
            "donor_id": ("available", "17A donor ID derived from GSM title"),
            "tissue": ("available", "placenta or umbilical cord blood"),
            "group": ("available", "GDM or Control"),
            "age_years": ("available", "donor-level maternal age"),
            "bmi": ("available", "derived from donor-level maternal weight and height"),
            "gestational_week": ("available", "donor-level gestational week"),
            "ogtt_1h": ("available", "donor-level OGTT value"),
            "ogtt_2h": ("available", "donor-level OGTT value"),
            "cycle_phase": ("not_applicable", "pregnancy samples"),
            "prior_loss_count": ("missing", "not in GSM metadata"),
            "live_birth_count": ("missing", "not in GSM metadata"),
            "birth_weight": ("available", "donor-level infant birth weight"),
            "fetal_sex": ("missing", "not in GSM metadata"),
            "library_or_array_batch": ("available", "platform GPL24676; L001/L004 or L3 derived from title"),
        },
        "GSE70493": {
            "donor_id": ("available", "ID number embedded in GSM title"),
            "tissue": ("available", "placenta maternal surface"),
            "group": ("available", "gestational diabetes Yes or No"),
            "age_years": ("missing", "not in GSM metadata"),
            "bmi": ("missing", "not in GSM metadata"),
            "gestational_week": ("missing", "not in GSM metadata"),
            "ogtt_1h": ("missing", "not in GSM metadata"),
            "ogtt_2h": ("missing", "not in GSM metadata"),
            "cycle_phase": ("not_applicable", "pregnancy samples"),
            "prior_loss_count": ("missing", "not in GSM metadata"),
            "live_birth_count": ("missing", "not in GSM metadata"),
            "birth_weight": ("missing", "not in GSM metadata"),
            "fetal_sex": ("missing", "not in GSM metadata"),
            "library_or_array_batch": ("available", "platform GPL17586; processing batch absent"),
        },
    }
    column_map = {
        "donor_id": "source_subject_id",
        "tissue": "tissue",
        "group": "analysis_group",
        "age_years": "age_years",
        "bmi": "bmi",
        "gestational_week": "gestational_week",
        "ogtt_1h": "ogtt_1h_mmol_l",
        "ogtt_2h": "ogtt_2h_mmol_l",
        "cycle_phase": "cycle_phase",
        "prior_loss_count": "prior_loss_count",
        "live_birth_count": "live_birth_count",
        "birth_weight": "birth_weight_g",
        "fetal_sex": "fetal_sex",
        "library_or_array_batch": "library_or_array_batch",
    }
    output = []
    for accession, rows in rows_by_dataset.items():
        for variable in variables:
            availability, detail = status[accession][variable]
            column = column_map[variable]
            covered_rows = [row for row in rows if clean_value(row[column])]
            covered_subjects = len({row["source_subject_id"] for row in covered_rows})
            output.append(
                {
                    "dataset_accession": accession,
                    "axis": DATASETS[accession]["axis"],
                    "variable": variable,
                    "availability": availability,
                    "coverage_gsm": str(len(covered_rows)),
                    "coverage_subjects": str(covered_subjects),
                    "detail": detail,
                }
            )
    return output


def main() -> None:
    rows_by_dataset: dict[str, list[dict[str, str]]] = {}
    series_by_dataset: dict[str, list[str]] = {}

    for accession, config in DATASETS.items():
        records = parse_geo_brief(config["metadata"])
        series_ids = series_matrix_gsm_ids(config["matrix"])
        series_by_dataset[accession] = series_ids
        series_set = set(series_ids)
        if accession == "GSE165004":
            rows = map_gse165004(records, series_set)
        elif accession == "GSE183555":
            rows = map_gse183555(records, series_set)
        elif accession == "GSE65099":
            rows = map_gse65099(records, series_set)
        elif accession == "GSE203346":
            rows = map_gse203346(records, series_set)
        elif accession == "GSE70493":
            rows = map_gse70493(records, series_set)
        else:
            raise ValueError(accession)
        rows_by_dataset[accession] = rows

    validation = build_mapping_validation(rows_by_dataset, series_by_dataset)
    if any(row["validation_status"] != "pass" for row in validation):
        raise ValueError(f"sample mapping validation failed: {validation}")

    rpl_rows = [
        row for accession in ("GSE165004", "GSE183555", "GSE65099") for row in rows_by_dataset[accession]
    ]
    gdm_rows = [
        row for accession in ("GSE203346", "GSE70493") for row in rows_by_dataset[accession]
    ]
    unit_audit = build_sample_unit_audit(rows_by_dataset)
    independence_map = build_independence_map()
    covariates = build_covariate_availability(rows_by_dataset)
    processed_matrix_map = build_processed_matrix_column_map(rows_by_dataset)

    validation_fields = [
        "dataset_accession",
        "metadata_gsm_count",
        "series_matrix_gsm_count",
        "metadata_unique_gsm_count",
        "series_matrix_unique_gsm_count",
        "metadata_only_gsm",
        "series_only_gsm",
        "all_rows_series_present",
        "validation_status",
    ]
    unit_fields = [
        "dataset_accession",
        "axis",
        "planned_role",
        "metadata_gsm_count",
        "mapping_rows",
        "mapped_gsm_count",
        "unique_subject_count",
        "tissue_count",
        "subject_tissue_units",
        "technical_library_excess",
        "replicate_subject_count",
        "subject_groups",
        "gsm_groups",
        "gsm_by_tissue",
        "primary_comparison_subject_count",
        "primary_comparison_unit",
        "group_conflict_subject_count",
        "conclusion",
    ]
    independence_fields = list(independence_map[0].keys())
    covariate_fields = [
        "dataset_accession",
        "axis",
        "variable",
        "availability",
        "coverage_gsm",
        "coverage_subjects",
        "detail",
    ]
    processed_matrix_fields = [
        "dataset_accession",
        "matrix_file",
        "header_row",
        "delimiter",
        "matrix_column_index",
        "matrix_column_name",
        "gsm_id",
        "source_subject_id",
        "tissue",
        "analysis_group",
        "mapping_basis",
        "validation_status",
    ]

    write_csv(METADATA_OUT / "rpl_sample_map.csv", rpl_rows, SAMPLE_FIELDS)
    write_csv(METADATA_OUT / "gdm_sample_map.csv", gdm_rows, SAMPLE_FIELDS)
    write_csv(METADATA_OUT / "sample_map_validation.csv", validation, validation_fields)
    write_csv(METADATA_OUT / "sample_unit_audit.csv", unit_audit, unit_fields)
    write_csv(METADATA_OUT / "independence_map.csv", independence_map, independence_fields)
    write_csv(METADATA_OUT / "covariate_availability.csv", covariates, covariate_fields)
    write_csv(
        METADATA_OUT / "processed_matrix_column_map.csv",
        processed_matrix_map,
        processed_matrix_fields,
    )

    print(f"RPL mapping rows: {len(rpl_rows)}")
    print(f"GDM mapping rows: {len(gdm_rows)}")
    print(f"Processed matrix columns mapped: {len(processed_matrix_map)}")
    print("Validation:", ", ".join(f"{row['dataset_accession']}={row['validation_status']}" for row in validation))
    print(METADATA_OUT)


if __name__ == "__main__":
    main()
