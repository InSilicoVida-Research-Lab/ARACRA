#!/usr/bin/env python3
"""Parse a sample metadata table into sample_ids.txt and a normalized CSV.

Accepts .csv / .tsv / .txt, .xlsx (openpyxl) and .xls (pandas + xlrd).
Numeric zeros are preserved; only None / NaN cells become empty strings.
Every sample ID is validated before anything is written.
"""

import argparse
import csv
import io
import math
import os
import re
import sys

SAMPLE_ID_RE = re.compile(r"[A-Za-z0-9._-]+")


def validate_sample_id(sid):
    """Return True if sid is safe to use as a file name and command argument."""
    if not isinstance(sid, str) or not SAMPLE_ID_RE.fullmatch(sid):
        return False
    # '..' would escape a directory, a leading '-' would be read as an option.
    return sid != "." and ".." not in sid and not sid.startswith("-")


def _cell(value):
    """Serialize one cell. Never test truthiness: 0 and 0.0 are real doses."""
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return ""
    return str(value).strip()


def _read_delimited(path):
    with open(path, encoding="utf-8-sig", newline="") as fh:
        text = fh.read()
    first = next((ln for ln in text.splitlines() if ln.strip()), "")
    tabs = len(next(csv.reader([first], delimiter="\t"), []))
    commas = len(next(csv.reader([first], delimiter=","), []))
    delimiter = "\t" if tabs > commas else ","
    return list(csv.reader(io.StringIO(text, newline=""), delimiter=delimiter))


def _read_xlsx(path):
    try:
        import openpyxl
    except ImportError as exc:
        raise ValueError("Reading .xlsx needs openpyxl (pip install openpyxl).") from exc
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    try:
        return [list(row) for row in wb.active.iter_rows(values_only=True)]
    finally:
        wb.close()


def _read_xls(path):
    try:
        import pandas as pd
        frame = pd.read_excel(path, header=None, dtype=object,
                              keep_default_na=False, na_values=[""])
    except ImportError as exc:
        raise ValueError(
            "Reading legacy .xls needs pandas and xlrd (pip install pandas xlrd), "
            "or save the file as .xlsx or .csv."
        ) from exc
    return frame.values.tolist()


def _read_rows(path):
    ext = os.path.splitext(path)[1].lower()
    readers = {".csv": _read_delimited, ".tsv": _read_delimited,
               ".txt": _read_delimited, ".xlsx": _read_xlsx, ".xls": _read_xls}
    if ext not in readers:
        raise ValueError(f"Unsupported metadata format '{ext}'. "
                         "Use .csv, .tsv, .txt, .xlsx or .xls.")
    return readers[ext](path)


def parse_metadata_file(input_path, out_ids, out_csv):
    """Write sample IDs and the normalized CSV. Return the list of sample IDs.

    Raises ValueError on an unreadable table, an invalid sample ID, or a table
    with no samples.
    """
    input_path = os.fspath(input_path)
    rows = _read_rows(input_path)
    if not rows:
        raise ValueError(f"Metadata file is empty: {input_path}")

    header = [_cell(h) for h in rows[0]]
    body = [[_cell(v) for v in row] for row in rows[1:]]

    # Spreadsheets often carry formatted but empty trailing columns.
    width = max([len(header)] + [len(r) for r in body])
    header += [""] * (width - len(header))
    body = [r + [""] * (width - len(r)) for r in body]
    while width and not header[width - 1] and not any(r[width - 1] for r in body):
        width -= 1
    header = header[:width]
    if not header:
        raise ValueError(f"Metadata file has no header row: {input_path}")

    sample_col = next(
        (i for i, h in enumerate(header)
         if "sample" in h.lower() or "srr" in h.lower()), 0)

    ids, records, invalid, duplicates, seen = [], [], [], [], set()
    for number, row in enumerate(body, start=2):
        row = row[:width]
        if not any(row):
            continue
        sid = row[sample_col]
        # xlrd returns every number as float: sample 101 must not become 101.0
        raw = rows[number - 1]
        if sample_col < len(raw) and input_path.lower().endswith(".xls"):
            value = raw[sample_col]
            if isinstance(value, float) and value.is_integer():
                sid = row[sample_col] = str(int(value))
        if not validate_sample_id(sid):
            invalid.append(f"row {number}: {sid!r}")
            continue
        if sid in seen:
            duplicates.append(f"row {number}: {sid!r}")
            continue
        seen.add(sid)
        ids.append(sid)
        records.append(row)

    if invalid:
        raise ValueError(
            f"Invalid sample ID(s) in column '{header[sample_col]}' "
            "(allowed: letters, digits, '.', '_', '-'; no '..', no leading '-'): "
            + "; ".join(invalid))
    if duplicates:
        raise ValueError(
            f"Duplicate sample ID(s) in column '{header[sample_col]}': "
            + "; ".join(duplicates))
    if not ids:
        raise ValueError(f"No valid samples found in {input_path}")

    # Nextflow stages inputs as symlinks. If the input is itself named like an
    # output, remove the link so the user's original file is not overwritten.
    for path in (out_ids, out_csv):
        if os.path.islink(path):
            os.remove(path)

    with open(out_ids, "w", encoding="utf-8", newline="\n") as fh:
        fh.writelines(sid + "\n" for sid in ids)
    with open(out_csv, "w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(header)
        writer.writerows(records)
    return ids


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--input", required=True)
    parser.add_argument("--out_ids", required=True)
    parser.add_argument("--out_csv", required=True)
    args = parser.parse_args(argv)
    try:
        ids = parse_metadata_file(args.input, args.out_ids, args.out_csv)
    except Exception as exc:  # any read/parse failure must be a clear non-zero exit
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    print(f"Parsed {len(ids)} samples")
    return 0


if __name__ == "__main__":
    sys.exit(main())
