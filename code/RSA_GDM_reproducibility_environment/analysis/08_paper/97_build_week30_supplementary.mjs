import fs from "node:fs/promises";
import path from "node:path";
import crypto from "node:crypto";
import { SpreadsheetFile, Workbook } from "@oai/artifact-tool";

const projectRoot = path.resolve(process.cwd());
const mapPath = path.join(
  projectRoot,
  "manuscript",
  "week30_supplementary_table_map.csv",
);
const outputDir = path.join(projectRoot, "submission", "week30");
const xlsxPath = path.join(outputDir, "supplementary_tables.xlsx");
const manifestPath = path.join(
  projectRoot,
  "manuscript",
  "week30_supplementary_table_manifest.csv",
);

const identifierNames = new Set([
  "accession",
  "candidate_order",
  "canonical_key",
  "cell_type",
  "chromosomal_location",
  "chr",
  "cis_region",
  "claim_id",
  "collection",
  "comparison",
  "comparison_role",
  "cpg_id",
  "cpg_set",
  "dataset_accession",
  "decision_id",
  "direction",
  "disease_scope",
  "ensembl_gene_id",
  "ensembl_id",
  "eqtl_dataset",
  "eqtl_resource",
  "evidence_id",
  "external_feature_id",
  "feature_id",
  "gene_name",
  "gene_symbol",
  "gsm_groups",
  "gsm_by_tissue",
  "lock_id",
  "manuscript_location",
  "mapping_source",
  "metric",
  "metric_name",
  "model_id",
  "module",
  "module_color",
  "module_numeric_label",
  "outcome",
  "pathway",
  "priority",
  "resource_type",
  "sample_unit",
  "sheet_name",
  "SNP",
  "source_database",
  "source_dataset",
  "source_file",
  "source_path",
  "source_url",
  "strand",
  "subject_groups",
  "tissue",
  "variant_id",
]);

function parseCsv(text) {
  const rows = [];
  let row = [];
  let field = "";
  let quoted = false;

  for (let index = 0; index < text.length; index += 1) {
    const character = text[index];
    if (quoted) {
      if (character === '"' && text[index + 1] === '"') {
        field += '"';
        index += 1;
      } else if (character === '"') {
        quoted = false;
      } else {
        field += character;
      }
      continue;
    }

    if (character === '"') {
      quoted = true;
    } else if (character === ",") {
      row.push(field);
      field = "";
    } else if (character === "\n") {
      row.push(field);
      rows.push(row);
      row = [];
      field = "";
    } else if (character !== "\r") {
      field += character;
    }
  }

  if (quoted) {
    throw new Error("Unterminated quoted CSV field.");
  }
  if (field.length > 0 || row.length > 0) {
    row.push(field);
    rows.push(row);
  }
  return rows;
}

function csvEscape(value) {
  const text = value === null || value === undefined ? "" : String(value);
  return `"${text.replaceAll('"', '""')}"`;
}

function sha256(buffer) {
  return crypto.createHash("sha256").update(buffer).digest("hex").toUpperCase();
}

function numericLiteral(value) {
  if (typeof value !== "string") {
    return null;
  }
  const trimmed = value.trim();
  if (
    !/^-?(?:0|[1-9]\d*)(?:\.\d+)?(?:[eE][+-]?\d+)?$/.test(trimmed)
  ) {
    return null;
  }
  const numeric = Number(trimmed);
  return Number.isFinite(numeric) ? numeric : null;
}

function shouldTreatAsText(header) {
  if (identifierNames.has(header)) {
    return true;
  }
  return (
    /(_id|_name|_label|_status|_class|_description|_reason|_rule|_url|_file|_path)$/.test(
      header,
    ) ||
    /^(chr|chromosome|strand|direction|metric|pathway|gene_symbol|module_color)$/.test(
      header,
    )
  );
}

function convertMatrix(rawValues) {
  const headers = rawValues[0].map((value, index) =>
    String(value ?? `column_${index + 1}`).replace(/^\ufeff/, ""),
  );
  const converted = [headers];
  const textColumns = new Set(
    headers
      .map((header, index) => (shouldTreatAsText(header) ? index : -1))
      .filter((index) => index >= 0),
  );

  for (let rowIndex = 1; rowIndex < rawValues.length; rowIndex += 1) {
    const sourceRow = rawValues[rowIndex];
    const targetRow = [];
    for (let columnIndex = 0; columnIndex < headers.length; columnIndex += 1) {
      const value = sourceRow[columnIndex] ?? "";
      if (value === "") {
        targetRow.push(null);
      } else if (!textColumns.has(columnIndex)) {
        const numeric = numericLiteral(value);
        targetRow.push(numeric === null ? String(value) : numeric);
      } else {
        targetRow.push(String(value));
      }
    }
    converted.push(targetRow);
  }

  return {
    headers,
    values: converted,
    textColumns,
  };
}

function formatSheet(sheet, rowCount, columnCount) {
  sheet.showGridLines = false;
  sheet.freezePanes.freezeRows(1);
  if (columnCount > 1) {
    sheet.freezePanes.freezeColumns(1);
  }

  const header = sheet.getRangeByIndexes(0, 0, 1, columnCount);
  header.format.fill = "#17365D";
  header.format.font = {
    name: "Arial",
    size: 10,
    bold: true,
    color: "#FFFFFF",
  };
  header.format.verticalAlignment = "center";
  header.format.wrapText = true;
  header.format.rowHeight = 30;
  header.format.borders = {
    preset: "outside",
    style: "thin",
    color: "#FFFFFF",
  };

  if (rowCount > 1) {
    const body = sheet.getRangeByIndexes(1, 0, rowCount - 1, columnCount);
    body.format.font = { name: "Arial", size: 9 };
    body.format.verticalAlignment = "center";
  }

  const visibleColumnCount = Math.min(columnCount, 16);
  for (let columnIndex = 0; columnIndex < visibleColumnCount; columnIndex += 1) {
    const headerText = String(
      sheet.getRangeByIndexes(0, columnIndex, 1, 1).values[0][0] ?? "",
    );
    const width = Math.max(12, Math.min(28, headerText.length + 4));
    sheet.getRangeByIndexes(0, columnIndex, 1, 1).format.columnWidth = width;
  }
}

function countNonemptyDataRows(values) {
  let count = 0;
  for (let rowIndex = 1; rowIndex < values.length; rowIndex += 1) {
    if (values[rowIndex].some((value) => value !== null && value !== "")) {
      count += 1;
    }
  }
  return count;
}

await fs.mkdir(outputDir, { recursive: true });

const mapBuffer = await fs.readFile(mapPath);
const mapRows = parseCsv(mapBuffer.toString("utf8"));
const mapHeaders = mapRows.shift().map((value) => value.replace(/^\ufeff/, ""));
const requiredMapHeaders = [
  "sheet_id",
  "table_number",
  "sheet_name",
  "source_file",
  "display_title",
  "observation_unit",
  "interpretation_boundary",
];
for (const required of requiredMapHeaders) {
  if (!mapHeaders.includes(required)) {
    throw new Error(`Supplementary map is missing ${required}.`);
  }
}

const mappings = mapRows
  .filter((row) => row.some((value) => value !== ""))
  .map((row) => {
    const mapping = Object.fromEntries(
      mapHeaders.map((header, index) => [header, row[index] ?? ""]),
    );
    return mapping;
  });

if (mappings.length !== 31) {
  throw new Error(`Expected 31 supplementary sheets, found ${mappings.length}.`);
}
if (new Set(mappings.map((row) => row.sheet_id)).size !== mappings.length) {
  throw new Error("Supplementary map contains duplicate sheet IDs.");
}
if (new Set(mappings.map((row) => row.sheet_name)).size !== mappings.length) {
  throw new Error("Supplementary map contains duplicate sheet names.");
}

const workbook = Workbook.create();
const manifestRows = [];

for (const mapping of mappings) {
  const sourcePath = path.join(projectRoot, mapping.source_file);
  const sourceBuffer = await fs.readFile(sourcePath);
  const csvText = sourceBuffer.toString("utf8");
  const sourceWorkbook = await Workbook.fromCSV(csvText, {
    sheetName: mapping.sheet_name,
  });
  const sourceSheet = sourceWorkbook.worksheets.getItemAt(0);
  const rawValues = sourceSheet.getUsedRange(true).values;
  if (!rawValues || rawValues.length === 0) {
    throw new Error(`Source is empty: ${mapping.source_file}`);
  }

  const converted = convertMatrix(rawValues);
  const rowCount = converted.values.length;
  const columnCount = converted.headers.length;
  const sheet = workbook.worksheets.add(mapping.sheet_name);
  sheet.getRangeByIndexes(0, 0, rowCount, columnCount).values =
    converted.values;
  formatSheet(sheet, rowCount, columnCount);

  const nonemptyDataRows = countNonemptyDataRows(converted.values);
  manifestRows.push({
    sheet_id: mapping.sheet_id,
    table_number: mapping.table_number,
    sheet_name: mapping.sheet_name,
    source_file: mapping.source_file,
    source_bytes: sourceBuffer.length,
    source_sha256: sha256(sourceBuffer),
    display_title: mapping.display_title,
    observation_unit: mapping.observation_unit,
    interpretation_boundary: mapping.interpretation_boundary,
    source_columns: columnCount,
    source_data_rows: rowCount - 1,
    source_nonempty_data_rows: nonemptyDataRows,
    artifact_columns: columnCount,
    artifact_data_rows: rowCount - 1,
    artifact_nonempty_data_rows: nonemptyDataRows,
    status: "pass",
  });

}

workbook.recalculate();

for (const mapping of [mappings[0], mappings[Math.floor(mappings.length / 2)], mappings.at(-1)]) {
  const check = await workbook.inspect({
    kind: "table",
    sheetId: mapping.sheet_name,
    range: "A1:M10",
    include: "values",
    tableMaxRows: 10,
    tableMaxCols: 13,
    maxChars: 3000,
  });
  if (!check.ndjson || check.ndjson.length < 20) {
    throw new Error(`No inspectable table content for ${mapping.sheet_name}.`);
  }
}

const formulaErrors = await workbook.inspect({
  kind: "match",
  searchTerm: "#REF!|#DIV/0!|#VALUE!|#NAME\\?|#N/A|#NUM!|#NULL!|#SPILL!|#CALC!",
  options: { useRegex: true, maxResults: 300 },
  summary: "Week 30 supplementary formula error scan",
});
if (formulaErrors.ndjson && !/no matches|0 results/i.test(formulaErrors.ndjson)) {
  const maybeNoMatches = formulaErrors.ndjson
    .split(/\r?\n/)
    .filter(Boolean)
    .every((line) => !/"(value|cell|address)"\s*:/.test(line));
  if (!maybeNoMatches) {
    throw new Error("Potential formula error found in supplementary workbook.");
  }
}

const exported = await SpreadsheetFile.exportXlsx(workbook);
await exported.save(xlsxPath);

const manifestHeaders = [
  "sheet_id",
  "table_number",
  "sheet_name",
  "source_file",
  "source_bytes",
  "source_sha256",
  "display_title",
  "observation_unit",
  "interpretation_boundary",
  "source_columns",
  "source_data_rows",
  "source_nonempty_data_rows",
  "artifact_columns",
  "artifact_data_rows",
  "artifact_nonempty_data_rows",
  "status",
];
const manifestLines = [
  manifestHeaders.map(csvEscape).join(","),
  ...manifestRows.map((row) =>
    manifestHeaders.map((header) => csvEscape(row[header])).join(","),
  ),
];
await fs.writeFile(manifestPath, `${manifestLines.join("\r\n")}\r\n`, "utf8");

console.log(`Built ${xlsxPath}`);
console.log(`Sheets: ${mappings.length}`);
console.log(`Manifest rows: ${manifestRows.length}`);
console.log(`Heap used MB: ${Math.round(process.memoryUsage().heapUsed / 1024 / 1024)}`);
