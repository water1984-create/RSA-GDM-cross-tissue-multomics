import fs from "node:fs/promises";
import path from "node:path";
import { FileBlob, SpreadsheetFile } from "@oai/artifact-tool";

const projectRoot = path.resolve(process.cwd());
const xlsxPath = path.join(
  projectRoot,
  "submission",
  "week30",
  "supplementary_tables.xlsx",
);
const mapPath = path.join(
  projectRoot,
  "manuscript",
  "week30_supplementary_table_map.csv",
);
const previewDir = path.join(
  projectRoot,
  "results",
  "logs",
  "week30",
  "xlsx_previews",
);
const checkPath = path.join(
  projectRoot,
  "results",
  "tables",
  "week30_xlsx_openxml_render_check.csv",
);
const reusePreviews = process.argv.includes("--reuse-previews");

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

  if (field.length > 0 || row.length > 0) {
    row.push(field);
    rows.push(row);
  }
  return rows;
}

function csvEscape(value) {
  return `"${String(value ?? "").replaceAll('"', '""')}"`;
}

function excelColumnName(columnNumber) {
  let value = columnNumber;
  let result = "";
  while (value > 0) {
    const remainder = (value - 1) % 26;
    result = String.fromCharCode(65 + remainder) + result;
    value = Math.floor((value - 1) / 26);
  }
  return result;
}

await fs.mkdir(previewDir, { recursive: true });
await fs.mkdir(path.dirname(checkPath), { recursive: true });

const mapRows = parseCsv(await fs.readFile(mapPath, "utf8"));
const mapHeaders = mapRows.shift().map((value) => value.replace(/^\ufeff/, ""));
const mappings = mapRows
  .filter((row) => row.some((value) => value !== ""))
  .map((row) =>
    Object.fromEntries(
      mapHeaders.map((header, index) => [header, row[index] ?? ""]),
    ),
  );

const workbook = await SpreadsheetFile.importXlsx(
  await FileBlob.load(xlsxPath),
);
const sheetSummary = await workbook.inspect({
  kind: "sheet",
  include: "id,name",
  maxChars: 12000,
});
const actualSheetNames = mappings.map((mapping) => mapping.sheet_name);
for (const sheetName of actualSheetNames) {
  if (!sheetSummary.ndjson.includes(sheetName)) {
    throw new Error(`Saved workbook is missing sheet: ${sheetName}`);
  }
}

const checks = [];
for (const mapping of mappings) {
  const sheet = workbook.worksheets.getItem(mapping.sheet_name);
  const used = sheet.getUsedRange(false);
  const rowCount = used.rowCount;
  const columnCount = used.columnCount;
  const inspect = await workbook.inspect({
    kind: "table",
    sheetId: mapping.sheet_name,
    range: `A1:${excelColumnName(Math.min(columnCount, 8))}${Math.min(
      rowCount,
      8,
    )}`,
    include: "values",
    tableMaxRows: 8,
    tableMaxCols: 8,
    maxChars: 2200,
  });
  const previewPath = path.join(
    previewDir,
    `${mapping.sheet_id}_${mapping.sheet_name}.png`,
  );
  const previewBytes = reusePreviews
    ? new Uint8Array(await fs.readFile(previewPath))
    : new Uint8Array(
        await (
          await workbook.render({
            sheetName: mapping.sheet_name,
            range: `A1:${excelColumnName(Math.min(columnCount, 10))}${Math.min(
              rowCount,
              12,
            )}`,
            scale: 1,
            format: "png",
          })
        ).arrayBuffer(),
      );
  if (previewBytes.length < 1000) {
    throw new Error(`Rendered preview is unexpectedly small: ${mapping.sheet_name}`);
  }
  if (!reusePreviews) {
    await fs.writeFile(previewPath, previewBytes);
  }
  checks.push({
    sheet_id: mapping.sheet_id,
    sheet_name: mapping.sheet_name,
    used_rows: rowCount,
    used_columns: columnCount,
    inspect_bytes: inspect.ndjson.length,
    preview_bytes: previewBytes.length,
    status:
      rowCount >= 2 &&
      columnCount >= 1 &&
      inspect.ndjson.length > 20 &&
      previewBytes.length >= 1000
        ? "pass"
        : "fail",
  });
}

const header = [
  "sheet_id",
  "sheet_name",
  "used_rows",
  "used_columns",
  "inspect_bytes",
  "preview_bytes",
  "status",
];
const lines = [
  header.map(csvEscape).join(","),
  ...checks.map((row) => header.map((key) => csvEscape(row[key])).join(",")),
];
await fs.writeFile(checkPath, `${lines.join("\r\n")}\r\n`, "utf8");

if (checks.some((row) => row.status !== "pass")) {
  throw new Error("One or more saved worksheet render checks failed.");
}

console.log(`Verified and rendered ${checks.length} worksheets.`);
console.log(`Preview mode: ${reusePreviews ? "reused" : "rendered"}`);
console.log(`Check table: ${checkPath}`);
