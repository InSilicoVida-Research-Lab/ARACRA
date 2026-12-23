"""
Pure-Python helpers for aracra_star_app.py.

No Streamlit imports, so unit tests can import this module directly. DataFrame
arguments are used through their own methods, so pandas is not imported either.
"""

import html
import re
import secrets
from datetime import datetime
from pathlib import Path

_SAMPLE_ID_RE = re.compile(r"[A-Za-z0-9._-]+")
_BAM_SUFFIX_RE = re.compile(
    r"(_Aligned\.sortedByCoord\.out|_Aligned\.out|_sorted)?\.bam$", re.IGNORECASE
)
_ACCESSION_RE = re.compile(r"(?<![A-Za-z])((?:SRR|ERR|DRR)\d+)")
_FC_COLUMNS = {"Geneid", "Chr", "Start", "End", "Strand", "Length"}
_TAIL_BYTES = 32 * 1024
_FAIL_MARKERS = ("FAILED", "ERROR ~", "❌")
_OK_MARKERS = ("SUCCESS", "✅")


def validate_sample_id(sid: str) -> bool:
    """True if sid is safe to use as a sample ID and file-name stem."""
    if not isinstance(sid, str) or not _SAMPLE_ID_RE.fullmatch(sid):
        return False
    return sid != "." and ".." not in sid and not sid.startswith("-")


def _stem(col_name: str) -> str:
    """Column name without its directory or BAM suffix."""
    base = re.split(r"[/\\]", str(col_name).strip())[-1]
    return _BAM_SUFFIX_RE.sub("", base)


def normalize_sample_name(col_name: str) -> str:
    """Reduce a count-matrix column (often a BAM path) to a sample name."""
    stem = _stem(col_name)
    m = _ACCESSION_RE.search(stem)
    return m.group(1) if m else stem


def sanitize_run_name(name: str, add_timestamp: bool = True, now=None) -> str:
    """Make a path-safe run name, optionally unique per launch."""
    clean = re.sub(r"[^A-Za-z0-9_-]+", "_", str(name or ""))
    clean = clean.strip("_-")[:32].rstrip("_-") or "run"
    if add_timestamp:
        stamp = (now or datetime.now()).strftime("%Y%m%d_%H%M%S")
        clean = f"{clean}_{stamp}_{secrets.token_hex(2)}"
    return clean


def is_safe_subpath(child, parent) -> bool:
    """True only if child resolves to somewhere strictly inside parent."""
    try:
        c = Path(child).resolve()
        p = Path(parent).resolve()
    except (OSError, RuntimeError, TypeError, ValueError):
        return False
    return c != p and c.is_relative_to(p)


def detect_featurecounts_and_sep(raw_text: str) -> tuple[bool, str, int]:
    """
    Return (is_featurecounts, separator, lines_to_skip_before_header).

    Leading comment and blank lines are skipped before the separator is chosen,
    because featureCounts puts its whole command line in a '#' comment.
    """
    skip = 0
    header = ""
    for line in raw_text.lstrip("﻿").splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            skip += 1
            continue
        header = line
        break

    if "\t" in header:
        sep = "\t"
    elif "," not in header and ";" in header:
        sep = ";"
    else:
        sep = ","
    fields = {f.strip().strip('"') for f in header.split(sep)}
    return _FC_COLUMNS <= fields, sep, skip


def match_sample_columns(columns, sample_names) -> dict:
    """
    Map each sample name to the count-matrix column that holds it.

    Exact matches win over suffix-stripped matches, which win over accession
    extraction, so custom names containing an accession are not conflated.
    """
    columns = list(columns)
    names = [str(n).strip() for n in sample_names]
    found: dict = {}
    used: set = set()
    for key in (lambda s: str(s).strip(), _stem, normalize_sample_name):
        lookup: dict = {}
        for col in columns:
            if col not in used:
                lookup.setdefault(key(col), col)
        for name in names:
            if name in found:
                continue
            col = lookup.get(key(name))
            if col is not None and col not in used:
                found[name] = col
                used.add(col)
    return found


def subset_for_comparison(counts_df, meta_df, treatment: str, control: str):
    """
    Subset counts and metadata to the treatment and control samples.

    The first column of counts_df is the gene ID. Sample columns are renamed to
    the metadata Sample_Name values so downstream scripts can match them.
    Returns (counts, metadata), or (None, None) if nothing matches.
    """
    if (counts_df is None or meta_df is None
            or "Treatment" not in meta_df.columns
            or "Sample_Name" not in meta_df.columns):
        return None, None

    wanted = {str(treatment), str(control)}
    meta_sub = meta_df[meta_df["Treatment"].astype(str).isin(wanted)].copy()
    if meta_sub.empty:
        return None, None
    meta_sub["Sample_Name"] = meta_sub["Sample_Name"].astype(str).str.strip()

    gene_col = counts_df.columns[0]
    mapping = match_sample_columns(counts_df.columns[1:], meta_sub["Sample_Name"])
    if not mapping:
        return None, None

    by_column = {col: name for name, col in mapping.items()}
    ordered = [c for c in counts_df.columns[1:] if c in by_column]
    counts_sub = counts_df[[gene_col] + ordered].rename(columns=by_column)
    meta_sub = meta_sub[meta_sub["Sample_Name"].isin(mapping)]
    return counts_sub, meta_sub


def detect_completion(log_path, exit_code_path=None, offset_bytes: int = 0) -> str | None:
    """
    Return "completed", "failed" or None for a run.

    The recorded exit code is authoritative. Without one, the log tail written
    after offset_bytes is searched, failures first.
    """
    if exit_code_path:
        try:
            code = int(Path(exit_code_path).read_text().strip())
            return "completed" if code == 0 else "failed"
        except (OSError, ValueError):
            pass
    if not log_path:
        return None
    try:
        with open(log_path, "rb") as f:
            size = f.seek(0, 2)
            start = max(offset_bytes, size - _TAIL_BYTES, 0)
            f.seek(start)
            text = f.read().decode("utf-8", errors="replace")
    except OSError:
        return None
    tail = "\n".join(text.splitlines()[-40:])
    if any(m in tail for m in _FAIL_MARKERS):
        return "failed"
    if any(m in tail for m in _OK_MARKERS):
        return "completed"
    return None


def verify_pid_is_nextflow(pid: int) -> bool:
    """True only if /proc shows pid is our Nextflow run (not a recycled PID)."""
    try:
        if int(pid) <= 1:
            return False
        raw = Path(f"/proc/{int(pid)}/cmdline").read_bytes()
    except (OSError, TypeError, ValueError):
        return False
    cmdline = raw.replace(b"\0", b" ").decode("utf-8", errors="replace").lower()
    return "nextflow" in cmdline or "aracra_run_wrapper" in cmdline


def esc(val) -> str:
    """HTML-escape any value before it goes into unsafe_allow_html markup."""
    return html.escape(str(val), quote=True)
