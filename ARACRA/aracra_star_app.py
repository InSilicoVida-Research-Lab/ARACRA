#!/usr/bin/env python3
"""
ARACRA Pipeline — Streamlit App 
Two-phase design:
  Phase 1: SRA → fastp → STAR/HISAT2 → QC → featureCounts/Salmon → MultiQC
  Phase 2: (after user reviews QC) → DESeq2 → DRomics/BMD

preprocessing and analysis are decoupled.
After Phase 1, the user sees QC outlier results and chooses which samples
to exclude BEFORE analysis runs. 
"""

import streamlit as st
import subprocess, os, signal, json, time, re, shutil
import pandas as pd
from pathlib import Path
from datetime import datetime

# ─────────────────────────────────────────────────────────────────────────────
#  Configuration & Environment
# ─────────────────────────────────────────────────────────────────────────────

PIPELINE_DIR = Path(__file__).parent.absolute()
MAIN_NF      = PIPELINE_DIR / "main.nf"
ENV_FILE     = PIPELINE_DIR / ".env"
STATE_FILE   = PIPELINE_DIR / ".pipeline_state.json"
PID_FILE     = PIPELINE_DIR / ".pipeline.pid"
PARAMS_FILE  = PIPELINE_DIR / ".gui_params.json"


def _load_env() -> dict:
    """Parse the .env file written by setup.sh."""
    env = {}
    if ENV_FILE.exists():
        for line in ENV_FILE.read_text().splitlines():
            line = line.strip()
            if line and "=" in line and not line.startswith("#"):
                k, v = line.split("=", 1)
                env[k.strip()] = v.strip()
    return env


ENV = _load_env()


# ── Analysis-parameter persistence ───────────────────────────────────────────
# st.session_state lives only in the server process's memory: a Streamlit
# hot-reload (file-watcher restart), a server restart, or opening the app in
# a fresh browser tab all wipe it back to hardcoded defaults with no warning.
# A user who tunes e.g. "Min reads / sample" for TempO-Seq data, runs Step 1,
# then has any of those happen before the actual pipeline launch, silently
# gets their tuned value replaced by the 1,000,000-read RNA-seq default.
# Persisting the tunable parameters to disk (and reloading them into the
# session defaults below) makes them survive all three of those cases.
PERSISTED_PARAM_KEYS = [
    "fdr_strict", "fdr_relaxed", "log2fc", "read_thresh", "cpm_thresh", "min_prop",
    "dr_fdr", "dr_criterion", "perform_bmd", "bmd_bootstrap", "dr_select_method",
    "dr_transfo", "dr_bmd_z", "dr_bmd_x", "dr_niter", "bmdu_bmdl_ratio",
    "bmd_max_dose_filter", "bmd_extrap_factor", "bmd_extrap_filter",
    "pathway_min_coverage", "fold_change_min", "use_msigdb",
    "enrich_go_bp", "enrich_go_mf", "enrich_go_cc", "enrich_kegg", "enrich_reactome",
    "enrich_msigdb_h", "enrich_msigdb_c2", "enrich_padj", "enrich_qvalue",
    "qc_iqr_k", "rodaf_dendro", "group_tree_height",
    "epa_qc_enabled", "epa_fence_exclude", "epa_min_mapd_frac", "epa_min_mapd_n",
    "epa_nsig80_auto", "epa_min_nsig80", "epa_ncov5_auto", "epa_min_ncov5",
    "epa_gini_auto", "epa_max_gini", "rna_min_unique_pct",
]


def _load_persisted_params() -> dict:
    if not PARAMS_FILE.exists():
        return {}
    try:
        return json.loads(PARAMS_FILE.read_text())
    except Exception:
        return {}


def _save_persisted_params():
    try:
        current = {k: st.session_state[k] for k in PERSISTED_PARAM_KEYS if k in st.session_state}
        PARAMS_FILE.write_text(json.dumps(current, indent=2))
    except Exception:
        pass  # persistence is a convenience, never worth failing the run over


def _env(key: str, fallback: str = "") -> str:
    return ENV.get(key, fallback)


CONDA_BASE       = _env("CONDA_BASE")
ENV_NAME         = _env("ENV_NAME", "test_ARACRA")
ENV_PATH         = _env("ENV_PATH")
ENV_BIN          = _env("ENV_BIN") or (str(Path(ENV_PATH) / "bin") if ENV_PATH else "")
DEFAULT_WORK     = _env("WORK_DIR",  str(Path.home() / "aracra_star_work/work"))
DEFAULT_OUT      = _env("OUT_DIR",   str(Path.home() / "aracra_star_work/results"))
LOG_FILE         = Path(_env("LOG_FILE", str(Path.home() / "aracra_star_work/pipeline.log")))
STAR_INDEX       = _env("STAR_INDEX",       str(Path.home() / "databases/hg38_reference_v50/star_index"))
HISAT2_INDEX     = _env("HISAT2_INDEX",     str(Path.home() / "databases/hg38_reference_v50/hisat2_index/genome"))
SALMON_INDEX     = _env("SALMON_INDEX",     str(Path.home() / "databases/hg38_reference_v50/salmon_index"))
GTF_PATH         = _env("GTF_PATH",         str(Path.home() / "databases/hg38_reference_v50/gencode.v50.primary_assembly.annotation.gtf"))
BED_PATH         = _env("BED_PATH",         str(Path.home() / "databases/annotations/hg38_RefSeq.bed"))
HK_BED_PATH      = _env("HK_BED_PATH",     str(Path.home() / "databases/annotations/hg38_housekeeping.bed"))
REFFLAT_PATH     = _env("REFFLAT_PATH",     str(Path.home() / "databases/annotations/hg38_refFlat.txt"))
SCREEN_CONF_PATH = _env("SCREEN_CONF_PATH", str(Path.home() / "databases/fastq_screen_genomes/FastQ_Screen_Genomes/fastq_screen.conf"))
RECOMMENDED_ALIGNER = _env("RECOMMENDED_ALIGNER", "star")
SETUP_DONE       = ENV_FILE.exists() and bool(ENV_BIN)


# ── Reference availability ───────────────────────────────────────────────────
# A module whose reference file is missing must never be offered as an enabled
# option: Nextflow will launch, the process will exit non-zero, and the whole
# run dies minutes in. These helpers check the LIVE sidebar path, so they stay
# correct when the user edits a path by hand.

def _file_ok(path) -> bool:
    """True if path is a non-empty regular file."""
    try:
        p = Path(path)
        return p.is_file() and p.stat().st_size > 0
    except (OSError, TypeError, ValueError):
        return False


def _force_off(widget_key: str):
    """
    Force a checkbox off before it renders.

    Streamlit ignores the `value=` argument once a widget key exists in
    session_state, so changing a default alone does not turn off a box the
    user already ticked in this session. The key itself must be overwritten.
    """
    if st.session_state.get(widget_key):
        st.session_state[widget_key] = False


def _get_ram_gb() -> float:
    try:
        text = open("/proc/meminfo").read()
        return int(re.search(r"MemTotal:\s+(\d+)", text).group(1)) / 1_048_576
    except Exception:
        return 0.0


SYSTEM_RAM_GB = _get_ram_gb()

# ─────────────────────────────────────────────────────────────────────────────
#  Process Environment & Launcher
# ─────────────────────────────────────────────────────────────────────────────


def _process_env() -> dict:
    env = os.environ.copy()
    if ENV_BIN:
        env["PATH"] = f"{ENV_BIN}:{env.get('PATH', '')}"
    return env


def launch_pipeline(cmd: list, work_dir: str) -> int:
    """Launch a Nextflow command as a detached background process."""
    LOG_FILE.parent.mkdir(parents=True, exist_ok=True)
    with open(LOG_FILE, "a") as f:
        f.write(f"\n{'=' * 60}\nStarted : {datetime.now()}\nCommand : {' '.join(cmd)}\n{'=' * 60}\n\n")
    log_fd = os.open(str(LOG_FILE), os.O_WRONLY | os.O_APPEND | os.O_CREAT)
    proc = subprocess.Popen(
        cmd, cwd=work_dir,
        stdout=log_fd, stderr=subprocess.STDOUT,
        start_new_session=True,
        env=_process_env(),
    )
    os.close(log_fd)
    return proc.pid


def stop_pipeline():
    pid = _load_pid()
    if not pid:
        return
    try:
        os.killpg(os.getpgid(pid), signal.SIGTERM)
    except Exception:
        try:
            os.kill(pid, signal.SIGTERM)
        except Exception:
            pass
    _clear_pid()


# ─────────────────────────────────────────────────────────────────────────────
#  State & PID Management
# ─────────────────────────────────────────────────────────────────────────────


def _save_state(s: dict):
    STATE_FILE.write_text(json.dumps(s, default=str))


def _load_state() -> dict:
    try:
        return json.loads(STATE_FILE.read_text()) if STATE_FILE.exists() else {}
    except Exception:
        return {}


def _save_pid(pid: int):
    PID_FILE.write_text(str(pid))


def _load_pid() -> int | None:
    try:
        return int(PID_FILE.read_text().strip()) if PID_FILE.exists() else None
    except Exception:
        return None


def _clear_pid():
    if PID_FILE.exists():
        PID_FILE.unlink()


def _is_running() -> bool:
    pid = _load_pid()
    if not pid:
        return False
    try:
        os.kill(pid, 0)  # check if process exists
        try:
            cmd = open(f"/proc/{pid}/cmdline", "rb").read().decode(errors="replace")
            # Check for nextflow OR java (nextflow runs as java process)
            return "nextflow" in cmd.lower() or ("java" in cmd.lower() and "nextflow" in cmd.lower())
        except FileNotFoundError:
            # /proc not available (non-Linux): be conservative, check start time
            start = _load_state().get("start_time")
            if start:
                try:
                    elapsed = (datetime.now() - datetime.fromisoformat(start)).total_seconds()
                    return elapsed < 86400  # assume it's ours if < 24h old
                except Exception:
                    pass
            return False
    except (ProcessLookupError, PermissionError):
        return False


def _elapsed(state: dict) -> str:
    t0 = state.get("start_time")
    if not t0:
        return ""
    try:
        s = int((datetime.now() - datetime.fromisoformat(t0)).total_seconds())
        return f"{s // 3600:02d}:{(s % 3600) // 60:02d}:{s % 60:02d}"
    except Exception:
        return ""


# ─────────────────────────────────────────────────────────────────────────────
#  Log Reading & Progress Parsing
# ─────────────────────────────────────────────────────────────────────────────


def log_tail(n: int = 80) -> str:
    if not LOG_FILE.exists():
        return "Log will appear here when pipeline starts\u2026"
    try:
        # Read from end of file — much faster for large logs
        with open(LOG_FILE, "rb") as f:
            f.seek(0, 2)  # seek to end
            size = f.tell()
            # Read last ~20KB which is plenty for 80 lines
            read_size = min(size, 20480)
            f.seek(max(0, size - read_size))
            chunk = f.read().decode(errors="replace")
        lines = chunk.splitlines()
        return "\n".join(lines[-n:])
    except Exception as e:
        return f"Error reading log: {e}"


def parse_progress() -> dict:
    progress = {}
    if not LOG_FILE.exists():
        return progress
    try:
        for line in LOG_FILE.read_text(errors="replace").splitlines()[-300:]:
            m = re.search(
                r"process\s*>\s*(\w+)[^\[]*\[(\d+)%\]\s+(\d+)\s+of\s+(\d+)", line
            )
            if m:
                progress[m.group(1)] = {
                    "pct": int(m.group(2)),
                    "done": int(m.group(3)),
                    "total": int(m.group(4)),
                }
    except Exception:
        pass
    return progress


PROCESS_LABELS = {
    "PARSE_METADATA":           "0. Parse metadata",
    "DOWNLOAD_SRA":             "1. Download SRA",
    "FASTP":                    "2. Fastp QC / Trim",
    "FASTQ_SCREEN":             "3. FastQ Screen",
    "STAR_LOAD_GENOME":         "4a. Load genome",
    "STAR_ALIGN":               "4b. STAR alignment",
    "STAR_REMOVE_GENOME":       "4c. Unload genome",
    "QC_OUTLIER_CHECK":         "4d. Alignment QC",
    "HISAT2_ALIGN":             "4b. HISAT2 alignment",
    "SAMTOOLS_INDEX":           "5a. Index BAMs",
    "SAMTOOLS_FLAGSTAT":        "5b. flagstat",
    "SAMTOOLS_IDXSTATS":        "5c. idxstats",
    "INFER_STRANDEDNESS":       "6. Strandedness",
    "GENEBODY_COVERAGE_HK":     "7a. Coverage (HK)",
    "GENEBODY_COVERAGE_FULL":   "7b. Coverage (full)",
    "READ_DISTRIBUTION":        "8. Read distribution",
    "PICARD_RNA_METRICS":       "9a. Picard RNA",
    "QUALIMAP_BAMQC":           "9b. Qualimap BAM QC",
    "QUALIMAP_RNASEQ":          "9c. Qualimap RNA-seq",
    "FEATURECOUNTS":            "10. featureCounts",
    "SALMON_QUANT":             "11a. Salmon (aligned)",
    "SALMON_PSEUDO":            "11b. Salmon pseudomap",
    "MERGE_SALMON_PSEUDO":      "11c. Merge pseudo counts",
    "MAKE_COUNT_MATRIX":        "12a. Count matrix",
    "MERGE_SALMON":             "12b. Merge Salmon",
    "MULTIQC":                  "13. MultiQC",
    "DESEQ2_ANALYSIS":          "14. DESeq2",
    "DROMICS_ANALYSIS":         "15. DRomics / BMD",
}


def detect_completion() -> str | None:
    if not LOG_FILE.exists():
        return None
    try:
        tail = "\n".join(LOG_FILE.read_text(errors="replace").splitlines()[-20:])
        if "SUCCESS" in tail or "\u2705" in tail:
            return "completed"
        if "FAILED" in tail or "\u274c" in tail or "ERROR ~" in tail:
            return "failed"
    except Exception:
        pass
    return None


# ─────────────────────────────────────────────────────────────────────────────
#  System & Tool Checks
# ─────────────────────────────────────────────────────────────────────────────

TOOLS = {
    "nextflow":      ["nextflow", "-version"],
    "prefetch":      ["prefetch", "--version"],
    "fasterq-dump":  ["fasterq-dump", "--version"],
    "fastp":         ["fastp", "--version"],
    "STAR":          ["STAR", "--version"],
    "hisat2":        ["hisat2", "--version"],
    "samtools":      ["samtools", "--version"],
    "featureCounts": ["featureCounts", "-v"],
    "salmon":        ["salmon", "--version"],
    "fastq_screen":  ["fastq_screen", "--version"],
    "Rscript":       ["Rscript", "--version"],
    "multiqc":       ["multiqc", "--version"],
}


@st.cache_data(ttl=600)
def _min_versions() -> dict:
    """Minimum versions, read from lib/aracra_common.sh so the GUI and the
    installer cannot drift apart. Missing file just disables the check."""
    try:
        txt = (PIPELINE_DIR / "lib" / "aracra_common.sh").read_text()
        line = next(l for l in txt.splitlines()
                    if l.startswith("ARACRA_MIN_VERSIONS="))
        body = line.split("=", 1)[1].strip().strip('"')
        return dict(kv.split("=", 1) for kv in body.split() if "=" in kv)
    except Exception:
        return {}


def _version_tuple(text: str):
    """First dotted number in a --version banner, as a comparable tuple."""
    m = re.search(r"(\d+(?:\.\d+)+)", text or "")
    return tuple(int(x) for x in m.group(1).split(".")) if m else None


@st.cache_data(ttl=60)
def check_tools() -> dict:
    result = {}
    env = _process_env()
    mins = _min_versions()
    for name, cmd in TOOLS.items():
        try:
            r = subprocess.run(cmd, capture_output=True, text=True, timeout=10, env=env)
            raw = (r.stdout + r.stderr).strip()
            ver = raw.split("\n")[0][:60]
            entry = {"ok": True, "ver": ver or "OK", "old": False}

            want = mins.get(name.lower())
            if want:
                got = _version_tuple(raw)
                need = tuple(int(x) for x in want.split("."))
                # Compare only as far as the minimum specifies, so "1.17"
                # accepts 1.17.3 without claiming 1.17 < 1.17.0.
                if got and got[:len(need)] < need:
                    entry["old"] = True
                    entry["ver"] = f"{ver}  (expected >= {want})"
            result[name] = entry
        except FileNotFoundError:
            result[name] = {"ok": False, "ver": "NOT FOUND", "old": False}
        except Exception as e:
            result[name] = {"ok": False, "ver": str(e)[:60], "old": False}
    return result


@st.cache_data(ttl=300)
def check_r_packages() -> tuple[bool, list]:
    script = """
pkgs <- c("DESeq2","edgeR","sva","org.Hs.eg.db","GO.db","KEGGREST","AnnotationDbi",
          "dplyr","readxl","ggplot2","ggrepel","stringr","jsonlite","DRomics","optparse")
miss <- pkgs[!sapply(pkgs, requireNamespace, quietly=TRUE)]
if (length(miss)) cat("MISSING:", paste(miss, collapse=",")) else cat("OK")
"""
    try:
        r = subprocess.run(
            ["Rscript", "-e", script],
            capture_output=True, text=True, timeout=30, env=_process_env(),
        )
        out = (r.stdout + r.stderr).strip()
        if "MISSING:" in out:
            return False, out.replace("MISSING:", "").strip().split(",")
        return True, []
    except Exception as e:
        return False, [str(e)]


# Pathway-enrichment databases offered in the GUI, and the R package each
# needs beyond clusterProfiler (which all of them need). GO_* and KEGG only
# need clusterProfiler itself (+ org.Hs.eg.db / KEGGREST, already required).
ENRICHMENT_DBS = {
    "GO_BP":     ("GO — Biological Process", None),
    "GO_MF":     ("GO — Molecular Function", None),
    "GO_CC":     ("GO — Cellular Component", None),
    "KEGG":      ("KEGG pathways", None),
    "REACTOME":  ("Reactome pathways", "ReactomePA"),
    "MSIGDB_H":  ("MSigDB Hallmark", "msigdbr"),
    "MSIGDB_C2": ("MSigDB C2 (curated)", "msigdbr"),
}
ENRICHMENT_DEFAULT_ON = {"GO_BP", "KEGG", "REACTOME", "MSIGDB_H"}


@st.cache_data(ttl=300)
def check_enrichment_packages() -> dict:
    """
    Availability of the R packages the pathway-enrichment feature needs,
    beyond what check_r_packages() already covers (org.Hs.eg.db, KEGGREST).
    Opt-in (like check_r_packages/check_tools) rather than run on every
    rerun — it's an Rscript subprocess, not a free filesystem check.
    """
    script = """
pkgs <- c("clusterProfiler", "ReactomePA", "msigdbr")
avail <- sapply(pkgs, requireNamespace, quietly = TRUE)
cat(paste(names(avail), avail, sep = "=", collapse = ","))
"""
    result = {"clusterProfiler": False, "ReactomePA": False, "msigdbr": False}
    try:
        r = subprocess.run(
            ["Rscript", "-e", script],
            capture_output=True, text=True, timeout=30, env=_process_env(),
        )
        out = (r.stdout + r.stderr).strip()
        for pair in out.split(","):
            if "=" in pair:
                k, v = pair.split("=", 1)
                if k in result:
                    result[k] = (v.strip() == "TRUE")
    except Exception:
        pass
    return result


def get_sysinfo() -> dict:
    info = {}
    try:
        mem = open("/proc/meminfo").read()
        total_kb = int(re.search(r"MemTotal:\s+(\d+)", mem).group(1))
        avail_kb = int(re.search(r"MemAvailable:\s+(\d+)", mem).group(1))
        info["ram_total"] = f"{total_kb / 1_048_576:.1f} GB"
        info["ram_avail"] = f"{avail_kb / 1_048_576:.1f} GB"
    except Exception:
        info["ram_total"] = info["ram_avail"] = "?"
    info["cpus"] = str(os.cpu_count() or "?")
    try:
        d = os.statvfs(DEFAULT_OUT if Path(DEFAULT_OUT).exists() else str(Path.home()))
        info["disk"] = f"{(d.f_bavail * d.f_frsize) / 1e9:.0f} GB free"
    except Exception:
        info["disk"] = "?"
    return info


# ─────────────────────────────────────────────────────────────────────────────
#  Helpers
# ─────────────────────────────────────────────────────────────────────────────


_RUN_RESULT_ITEMS = ("qc_results", "deg_results", "dromics_results",
                     "subset_counts.csv", "subset_metadata.csv")


def _existing_run_results(run_dir: Path) -> list[Path]:
    """Result folders/files already present in a run folder."""
    return [run_dir / n for n in _RUN_RESULT_ITEMS if (run_dir / n).exists()]


def _clear_run_results(run_dir: Path) -> None:
    """Remove a run's previous results so a re-run can't mix old and new files."""
    for item in _existing_run_results(run_dir):
        if item.is_dir():
            shutil.rmtree(item, ignore_errors=True)
        else:
            item.unlink(missing_ok=True)


def _make_run_name(treatment: str, control: str) -> str:
    def _short(s):
        s = re.sub(r"[^A-Za-z0-9]+", "_", s.strip())[:20].strip("_")
        return s or "X"
    return f"{_short(treatment)}_vs_{_short(control)}"


# ── Column mapping helpers ───────────────────────────────────────────────────

STANDARD_COLS = ["Sample_Name", "Treatment", "Dose", "Batch", "Type"]

def _guess_column(df_columns: list, standard: str) -> str:
    """Try to auto-detect which user column maps to a standard name."""
    candidates = {
        "Sample_Name": ["sample_name", "sample", "samplename", "sample_id", "sampleid",
                        "srr", "accession", "run", "geo_accession"],
        "Treatment":   ["treatment", "chemical", "compound", "substance", "drug",
                        "exposure", "agent", "chemical_name", "chem"],
        "Dose":        ["dose", "concentration", "conc", "dose_um", "dose_µm",
                        "dose_mg", "level", "amount"],
        "Batch":       ["batch", "plate", "run_batch", "experiment", "replicate_group",
                        "block", "experiment_batch"],
        "Type":        ["type", "sample_type", "group", "condition", "role",
                        "control_treatment", "trt_type"],
    }
    # Exact match first
    for col in df_columns:
        if col == standard:
            return col
    # Case/punctuation-insensitive match ("Sample ID", "sample-id" -> "sample_id")
    lower_map = {re.sub(r"[^a-z0-9µ]+", "_", str(c).lower()).strip("_"): c for c in df_columns}
    for alias in candidates.get(standard, []):
        if alias in lower_map:
            return lower_map[alias]
    return ""


def _show_column_mapper(df: pd.DataFrame, key_prefix: str = "colmap") -> dict:
    """Show column mapping dropdowns. Returns {standard_name: user_column}."""
    cols = list(df.columns)
    none_option = "— not available —"
    col_map = {}

    st.markdown("**Map your columns** (auto-detected where possible)")
    mapping_cols = st.columns(len(STANDARD_COLS))
    for i, std in enumerate(STANDARD_COLS):
        with mapping_cols[i]:
            guessed = _guess_column(cols, std)
            options = [none_option] + cols
            default_idx = options.index(guessed) if guessed in options else 0
            required = std in ("Sample_Name", "Treatment", "Dose", "Type")
            label = f"**{std}**" if required else std
            chosen = st.selectbox(
                label, options, index=default_idx,
                key=f"{key_prefix}_{std}",
                help=f"{'Required' if required else 'Optional'}: select the column for {std}",
            )
            if chosen != none_option:
                col_map[std] = chosen
    return col_map


def _read_metadata_upload(uploaded) -> pd.DataFrame:
    """Read an uploaded metadata CSV/TSV/XLSX; sniffs the delimiter, drops BOM/blank rows."""
    if uploaded.name.lower().endswith((".xlsx", ".xls")):
        df = pd.read_excel(uploaded)
    else:
        uploaded.seek(0)
        df = pd.read_csv(uploaded, sep=None, engine="python", encoding="utf-8-sig")
    df.columns = [str(c).strip() for c in df.columns]
    df = df.dropna(how="all")
    return df.loc[:, [c for c in df.columns if not c.startswith("Unnamed:")]
                  or list(df.columns)]


def _metadata_sample_ids(df: pd.DataFrame) -> tuple[str, list[str]]:
    """Sample IDs exactly as main.nf PARSE_METADATA picks them: the first column whose
    name contains 'sample' or 'srr', else the first column."""
    cols = [str(c).strip() for c in df.columns]
    col = next((c for c in cols if "sample" in c.lower() or "srr" in c.lower()), cols[0])
    ids = df[df.columns[cols.index(col)]].dropna().astype(str).str.strip()
    return col, [i for i in ids if i]


def _find_local_fastqs(fq_dir: str, sid: str, layout: str, trimmed: bool) -> list[Path] | None:
    """Mirror of localFastqs() in main.nf — keep the two in sync."""
    exts = (".fastq.gz", ".fq.gz")
    pre = ("_trimmed", "") if trimmed else ("",)

    def pick(tags):
        for p in pre:
            for t in tags:
                for e in exts:
                    f = Path(fq_dir) / f"{sid}{p}{t}{e}"
                    if f.exists():
                        return f
        return None

    if layout == "PE":
        r1, r2 = pick(("_1", "_R1", "_R1_001")), pick(("_2", "_R2", "_R2_001"))
        return [r1, r2] if r1 and r2 else None
    r = pick(("", "_1", "_R1", "_R1_001"))
    return [r] if r else None


def _apply_column_mapping(df: pd.DataFrame, col_map: dict) -> pd.DataFrame:
    """Rename user columns to standard names. Returns a new DataFrame."""
    df_out = df.copy()
    rename_map = {user_col: std_name for std_name, user_col in col_map.items()
                  if user_col in df_out.columns and user_col != std_name}
    if rename_map:
        df_out = df_out.rename(columns=rename_map)
    # Add missing optional columns with defaults
    if "Batch" not in df_out.columns:
        df_out["Batch"] = 1
    if "Type" not in df_out.columns and "Treatment" in df_out.columns:
        # Try to infer: if a value contains "control" (case-insensitive), mark as control
        df_out["Type"] = df_out["Treatment"].apply(
            lambda x: "control" if "control" in str(x).lower() else "treatment"
        )
    return df_out


def _qc_reference_files(outdir: str) -> tuple[str, str]:
    """Full-study counts + metadata used for study-wide sample-QC fences.

    The metadata is written from the in-app (column-mapped) table so the R
    side sees Sample_Name / Treatment / Dose. Returns ("", "") if unavailable.
    """
    counts = st.session_state.get("count_matrix_path") or ""
    meta_df = st.session_state.get("meta_df")
    if not counts or meta_df is None or not Path(counts).exists():
        return "", ""
    ref_meta = Path(outdir) / "qc_reference_metadata.csv"
    # Treatments left out of fence fitting (e.g. a viability control) are dropped from
    # the reference, so every data-derived fence in the app is fitted the same way
    excl = st.session_state.get("epa_fence_exclude") or []
    if is_temposeq and excl and "Treatment" in meta_df.columns:
        meta_df = meta_df[~meta_df["Treatment"].astype(str).isin(excl)]
    try:
        ref_meta.parent.mkdir(parents=True, exist_ok=True)
        meta_df.to_csv(ref_meta, index=False)
    except OSError:
        return "", ""
    return str(counts), str(ref_meta)


def _tempo_library_qc_on() -> bool:
    """TempO-Seq library QC is active: TempO-Seq data, exclusion on, and a successful run.

    Until library QC has produced a result, the R-side filters stay on, so a sample is
    never left without a read filter.
    """
    caches = st.session_state.get("_epa_qc_caches") or {}
    entry = caches.get("analysis") or caches.get("full") or {}
    res = entry.get("result")
    return bool(is_temposeq and st.session_state.epa_qc_enabled
                and res and "error" not in res)


def _effective_read_thresh() -> int:
    """Min reads per sample for the R analysis scripts.

    With TempO-Seq library QC on, its "Min mapped reads" is the only read filter, so
    every removal is shown in the QC review; R's own filter is switched off (0).
    """
    return 0 if _tempo_library_qc_on() else int(st.session_state.read_thresh)


def _qc_cli_settings() -> dict:
    """Sample-QC settings shared by the QC check and the Nextflow params."""
    return {
        "gini_cutoff":       0.95 if is_temposeq else 0.99,
        "qc_iqr_k":          float(st.session_state.qc_iqr_k),
        "group_tree_height": (float(st.session_state.group_tree_height)
                              if st.session_state.rodaf_dendro else 0.0),
        # EPA library QC owns Ncov5/Nsig80/Gini when it is on, so the R expression
        # QC stops flagging them and each metric is judged in one place only.
        "qc_library_flags":  not _tempo_library_qc_on(),
    }


# ── EPA library QC (TempO-Seq) ───────────────────────────────────────────────
# scripts/epa_qc_flag.py reproduces EPA's count-based sample QC. After Phase 1 it
# reads the probe-level idxstats + STAR logs (all five flags); for an uploaded
# count matrix it has no pre-alignment read total, so the mapped-fraction flag is
# unavailable. These flags catch failed libraries, not cytotoxicity.

EPA_FLAG_LABEL = {
    "LOW_MAPD_FRAC": "low mapped fraction",
    "LOW_READS":     "low mapped reads",
    "LOW_NSIG80":    "low Nsig80",
    "LOW_NCOV5":     "low Ncov5",
    "HIGH_GINI":     "high Gini",
}


def _epa_qc_args() -> list[str]:
    ss = st.session_state
    args = ["--min_mapd_frac", str(ss.epa_min_mapd_frac),
            "--min_mapd_n",    str(ss.epa_min_mapd_n),
            "--iqr_factor",    str(ss.qc_iqr_k)]
    if not ss.epa_nsig80_auto:
        args += ["--min_nsig80", str(ss.epa_min_nsig80)]
    if not ss.epa_ncov5_auto:
        args += ["--min_ncov5", str(ss.epa_min_ncov5)]
    if not ss.epa_gini_auto:
        args += ["--max_gini", str(ss.epa_max_gini)]
    if ss.epa_fence_exclude:
        args += ["--fence_exclude", ",".join(ss.epa_fence_exclude)]
    return args


def _epa_qc_source(context: str):
    """(mode, source, out_dir) for EPA QC, or None when it doesn't apply.

    Phase-1 output is used when it belongs to the data being analysed: always in the
    Full Pipeline tab, and in the analysis tab only after a Phase 1 transfer. An
    uploaded count matrix is scored on its own.
    """
    if not is_temposeq:
        return None
    aligned = Path(outdir) / "temposeq_aligned"
    has_phase1 = aligned.is_dir() and any(aligned.glob("*_Log.final.out"))
    if has_phase1 and (context == "full" or st.session_state.get("_phase1_transferred")):
        return "outdir", str(outdir), Path(outdir) / "qc" / "epa"
    cm = st.session_state.get("count_matrix_path")
    if context == "analysis" and cm and Path(cm).exists():
        return "counts", str(cm), Path(outdir) / "qc" / "epa_counts"
    return None


def get_epa_qc(context: str) -> dict | None:
    """Run EPA library QC (cached on its inputs and settings) and return the summary.

    Returns None when it doesn't apply, {"error": ...} on failure, otherwise the
    summary JSON plus a "metrics" DataFrame.
    """
    src = _epa_qc_source(context)
    if src is None:
        return None
    mode, source, out_dir = src
    meta_df = st.session_state.get("meta_df")
    if meta_df is None and mode == "outdir":
        # Batch and Treatment are needed for per-batch fences and fence exclusion
        _p1 = Path(source) / "metadata" / "metadata.csv"
        if _p1.exists():
            try:
                meta_df = pd.read_csv(_p1)
            except Exception:
                meta_df = None
    args = _epa_qc_args()
    if mode == "counts":
        stamp = Path(source).stat().st_mtime
    else:
        stamp = max((f.stat().st_mtime for f in
                     (Path(source) / "temposeq_aligned").glob("*_idxstats.tsv")), default=0)
    meta_sig = None
    if meta_df is not None:
        meta_sig = (len(meta_df), tuple(meta_df.columns),
                    int(pd.util.hash_pandas_object(meta_df, index=False).sum()))
    sig = (mode, source, stamp, tuple(args), meta_sig)
    caches = st.session_state.get("_epa_qc_caches") or {}
    if (caches.get(context) or {}).get("sig") == sig:
        st.session_state["_epa_qc_cache"] = caches[context]      # most recent, for the Parameters tab
        return caches[context]["result"]

    out_dir.mkdir(parents=True, exist_ok=True)
    py = Path(ENV_BIN) / "python" if ENV_BIN else None
    cmd = [str(py) if py and py.exists() else "python3",
           str(PIPELINE_DIR / "scripts" / "epa_qc_flag.py"),
           "--outdir" if mode == "outdir" else "--counts", source,
           "--out", str(out_dir)] + args
    if meta_df is not None and "Sample_Name" in meta_df.columns:
        meta_csv = out_dir / "qc_epa_metadata.csv"
        meta_df.to_csv(meta_csv, index=False)
        cmd += ["--metadata", str(meta_csv)]
    with st.spinner("Running TempO-Seq library QC..."):
        try:
            r = subprocess.run(cmd, capture_output=True, text=True, timeout=1800,
                               env=_process_env())
        except Exception as e:
            result = {"error": str(e)}
        else:
            if r.returncode != 0:
                result = {"error": (r.stderr or r.stdout or "no output")[-1500:]}
            else:
                result = json.loads((out_dir / "qc_epa_summary.json").read_text())
                result["metrics"] = pd.read_csv(out_dir / "qc_epa_metrics.csv",
                                                dtype={"sample": str})
                result["out_dir"] = str(out_dir)
    entry = {"sig": sig, "result": result, "context": context}
    caches[context] = entry
    st.session_state["_epa_qc_caches"] = caches
    st.session_state["_epa_qc_cache"] = entry
    return result


def _epa_threshold_text(epa: dict) -> str:
    """One line describing the thresholds actually applied."""
    thr, fence = epa.get("thresholds", {}), epa.get("fence", {})

    def show(key, metric, fmt):
        if thr.get(key) is not None:
            return fmt.format(thr[key])
        vals = (fence.get("values") or {}).get(metric)
        if isinstance(vals, dict):
            return " / ".join(fmt.format(v) for v in vals.values() if v is not None) + " (per batch)"
        return "?"

    parts = []
    if epa.get("mapd_frac_available"):
        parts.append(f"mapped fraction < {thr.get('min_mapd_frac')}")
    parts.append(f"mapped reads < {int(thr.get('min_mapd_n') or 0):,}")
    parts.append("Nsig80 < " + show("min_nsig80", "n_sig80", "{:,.0f}"))
    parts.append("Ncov5 < " + show("min_ncov5", "n_cov5", "{:,.0f}"))
    parts.append("Gini > " + show("max_gini", "gini_coef", "{:.4f}"))
    tail = ""
    if fence.get("basis"):
        tail = (f" · fences {fence['basis']}, k = {fence.get('k')}, fitted on "
                f"{fence.get('n_fence_samples')} samples")
        if fence.get("excluded_treatments"):
            tail += f" (excluding {', '.join(fence['excluded_treatments'])})"
    return " · ".join(parts) + tail


def _subset_for_comparison(
    count_matrix_path: str,
    meta_df: pd.DataFrame,
    treatment: str,
    control: str,
    outdir: str,
    run_name: str,
) -> tuple:
    """
    Subset count matrix and metadata to only samples matching treatment/control.
    Returns (subsetted_counts_path, subsetted_metadata_path, n_samples) or (None, None, 0) on error.
    """
    if meta_df is None or "Treatment" not in meta_df.columns or "Sample_Name" not in meta_df.columns:
        return None, None, 0

    # Filter metadata to selected treatment + control
    meta_sub = meta_df[meta_df["Treatment"].isin([treatment, control])].copy()
    if meta_sub.empty:
        return None, None, 0

    sample_names = set(meta_sub["Sample_Name"].astype(str).tolist())

    # Read count matrix and subset columns
    cm_path = Path(count_matrix_path)
    first_line = cm_path.read_text().split("\n", 1)[0]
    sep = "\t" if "\t" in first_line else ","
    df_counts = pd.read_csv(cm_path, sep=sep)

    # Find the gene ID column (first column or named gene_id/Geneid)
    gene_col = df_counts.columns[0]
    sample_cols = [c for c in df_counts.columns if c in sample_names]

    if not sample_cols:
        return None, None, 0

    df_counts_sub = df_counts[[gene_col] + sample_cols]

    # Save subsetted files
    run_dir = Path(outdir) / "runs" / run_name
    run_dir.mkdir(parents=True, exist_ok=True)
    sub_counts_path = run_dir / "subset_counts.csv"
    sub_meta_path = run_dir / "subset_metadata.csv"

    df_counts_sub.to_csv(sub_counts_path, index=False)
    # Only keep samples that are in both metadata and count matrix
    meta_sub = meta_sub[meta_sub["Sample_Name"].astype(str).isin(sample_cols)]
    meta_sub.to_csv(sub_meta_path, index=False)

    return str(sub_counts_path), str(sub_meta_path), len(meta_sub)


def list_runs(outdir: str) -> list[dict]:
    runs_dir = Path(outdir) / "runs"
    if not runs_dir.exists():
        return []
    runs = []
    # Newest first, so the most recent results are selected by default
    for d in sorted(runs_dir.iterdir(), key=lambda d: d.stat().st_mtime, reverse=True):
        if d.is_dir():
            runs.append({
                "name":        d.name,
                "path":        d,
                "has_deg":     (d / "deg_results" / "analysis_summary.json").exists(),
                "has_dromics": (d / "dromics_results" / "dromics_summary.json").exists(),
                "mtime":       datetime.fromtimestamp(d.stat().st_mtime).strftime("%Y-%m-%d %H:%M"),
            })
    return runs


# ─────────────────────────────────────────────────────────────────────────────
#  Outlier QC — load & display
# ─────────────────────────────────────────────────────────────────────────────


_SCI_COL_RE = re.compile(
    r"(^p$|pval|p[._ ]?value|padj|p[._]adj|adj[._ ]?p|qval|q[._ ]?value|fdr|"
    r"bmd|tpod|dose|conc|threshold|\(\u00b5m\)|\(um\))",
    re.IGNORECASE,
)


def _sci(v, digits: int = 3) -> str:
    """Scientific notation for display: 0.0000128 -> '1.28e-05'."""
    try:
        f = float(_unbox(v, None))
    except (TypeError, ValueError):
        return "\u2014"
    if f != f:  # NaN
        return "\u2014"
    return f"{f:.{digits - 1}e}"


def _sci_df(df: pd.DataFrame):
    """Show p-value / q-value / BMD / tPOD / dose columns in scientific notation.

    Values stay numeric underneath (sorting still works); only display changes.
    """
    cols = [c for c in df.columns
            if _SCI_COL_RE.search(str(c)) and pd.api.types.is_float_dtype(df[c])]
    if not cols:
        return df
    return df.style.format({c: (lambda x: _sci(x)) for c in cols}, na_rep="\u2014")


def _unbox(v, default=None):
    """Unwrap R jsonlite list-wrapped scalars: [1.23] → 1.23."""
    if isinstance(v, list):
        return v[0] if v else default
    return v if v is not None else default


def _flatten_qc_json(d: dict) -> dict:
    """Normalise R jsonlite quirks (scalars wrapped in arrays) to plain Python."""
    if "flagged" in d:
        flat = []
        for x in d["flagged"]:
            if isinstance(x, list):
                flat.extend(str(i) for i in x if i)
            elif x:
                flat.append(str(x))
        d["flagged"] = flat

    for s in d.get("samples", []):
        for k in ("sample", "condition", "dose", "p"):
            if k in s:
                s[k] = str(_unbox(s[k], ""))
        for k in ("flagged", "confirmed_outlier", "iqr_flag", "grubbs_flag"):
            if k in s:
                s[k] = bool(_unbox(s[k], False))
        for k in ("pc1", "pc2", "pct_unique", "total_reads_M",
                   "pct_multi", "pct_too_short", "G", "G_crit", "fence", "q1", "q3", "value"):
            if k in s:
                try:
                    s[k] = float(_unbox(s[k], 0))
                except (ValueError, TypeError):
                    s[k] = 0.0
        for dk in ("iqr_details", "grubbs_details"):
            if dk in s and isinstance(s[dk], dict):
                for k2, v2 in s[dk].items():
                    if isinstance(v2, list) and len(v2) == 1:
                        s[dk][k2] = v2[0]
    return d


def load_outlier_flags(outdir: str, run_path=None) -> dict:
    """Load Layer 1 (alignment) and Layer 2 (PCA) outlier JSONs."""
    flags = {}
    align_path = Path(outdir) / "qc" / "outlier" / "outlier_flag.json"
    if align_path.exists():
        try:
            flags["alignment"] = _flatten_qc_json(json.loads(align_path.read_text()))
        except Exception:
            pass
    if run_path:
        for sub in ("deg_results", "dromics_results"):
            pca_path = Path(run_path) / sub / "pca_outlier_flag.json"
            if pca_path.exists():
                try:
                    flags["pca"] = _flatten_qc_json(json.loads(pca_path.read_text()))
                    break
                except Exception:
                    pass
    return flags


def _show_qc_review(flags: dict, all_samples: list[str], key_prefix: str = "full", run_name: str = "",
                    epa: dict | None = None) -> list[str]:
    """
    Display QC tables and sample-exclusion checkboxes.
    Returns list of samples the user chose to exclude.
    key_prefix differentiates widgets when called from multiple tabs.
    run_name is used to locate PCA plots on disk.
    """
    align = flags.get("alignment", {})
    pca   = flags.get("pca", {})
    epa_ok = bool(epa) and "error" not in epa and "metrics" in epa

    # Layer 1: fixed floor on % uniquely mapped. Evaluated here from the logged values,
    # so editing the floor in Parameters applies without re-running Phase 1.
    unique_floor = (float(st.session_state.epa_min_mapd_frac) * 100 if is_temposeq
                    else float(st.session_state.rna_min_unique_pct))
    align_outliers = [
        s["sample"] for s in align.get("samples", [])
        if s.get("pct_unique") not in (None, "") and float(s["pct_unique"]) < unique_floor
    ]
    pca_outliers = [
        s["sample"] for s in pca.get("samples", []) if s.get("flagged")
    ]
    # EPA library QC: failed libraries, keyed by sample, restricted to this comparison
    epa_failed = {}
    if epa_ok:
        _m = epa["metrics"]
        _m = _m[_m["sample"].isin(all_samples) & (_m["qc_flag"] != "OK")]
        epa_failed = dict(zip(_m["sample"], _m["qc_flag"]))
    use_epa = epa_ok and st.session_state.epa_qc_enabled
    # With library QC available, its mapped fraction replaces Layer 1's STAR-% outlier test
    auto_exclude = set(pca_outliers) | (set(epa_failed) if use_epa else set()) | \
        (set() if epa_ok else set(align_outliers))
    any_flagged  = bool(auto_exclude)
    # Decisions made in the Phase 1 review travel with the data into the analysis tab
    carried = set()
    if key_prefix == "analysis" and st.session_state.get("_phase1_transferred"):
        carried = set(st.session_state.get("_phase1_exclusions") or []) & set(all_samples)
    preselect = auto_exclude | carried

    if any_flagged:
        st.warning(
            "**QC Warning** — outlier samples detected (pre-ticked below). "
            "Review the tables and adjust before continuing.",
            icon="\u26a0\ufe0f",
        )
    else:
        st.success(
            "**Sample QC** — no outliers detected. "
            "You can still manually exclude samples if needed.",
            icon="\u2714\ufe0f",
        )

    # EPA library QC table
    if epa and "error" in epa:
        st.error("TempO-Seq library QC could not run. Samples are not being checked for failed libraries.")
        with st.expander("Error details"):
            st.code(epa["error"])
    elif epa_ok:
        st.markdown("##### TempO-Seq library QC — failed libraries")
        st.checkbox(
            "Exclude failed libraries (TempO-Seq library QC)",
            value=st.session_state.epa_qc_enabled,
            key=f"epa_excl_{key_prefix}",
            on_change=lambda k=f"epa_excl_{key_prefix}": st.session_state.update(
                epa_qc_enabled=st.session_state[k]),
            help="Pre-ticks every sample that fails TempO-Seq library QC (EPA's count-based "
                 "sample QC). These flags catch "
                 "broken libraries (low reads, low complexity). They do not detect cytotoxicity.",
        )
        _m = epa["metrics"]
        _m = _m[_m["sample"].isin(all_samples)].copy()
        _cols = {"sample": "Sample", "qc_flag": "Flag", "n_reads_mapd": "Mapped reads",
                 "mapd_frac": "Mapped fraction", "n_cov5": "Ncov5", "n_sig80": "Nsig80",
                 "gini_coef": "Gini", "top10_prop": "Top-10 share"}
        if not epa.get("mapd_frac_available"):
            _cols.pop("mapd_frac")
        _m["qc_flag"] = _m["qc_flag"].map(lambda f: "✔ OK" if f == "OK"
                                          else "✘ " + EPA_FLAG_LABEL.get(f, f))
        _m = _m.sort_values("qc_flag", ascending=False)
        st.dataframe(_m[list(_cols)].rename(columns=_cols).round(4),
                     use_container_width=True, hide_index=True)
        st.caption(
            f"{len(epa_failed)} of {len(_m)} samples fail · " + _epa_threshold_text(epa)
            + ". Thresholds are set in the **Parameters** tab."
        )
        if not epa.get("mapd_frac_available"):
            st.caption("Mapped fraction is not available: it needs the raw sequencing files "
                       "(Phase 1). Only an uploaded count matrix was checked.")
        _small = (epa.get("fence") or {}).get("n_fence_samples") or 0
        if (epa.get("fence") or {}).get("basis") and _small < 30:
            st.warning(f"The data-derived fences rest on only {_small} samples, so they are "
                       "imprecise. Consider fixed thresholds in the Parameters tab.")

    # Layer 1 table
    if align.get("samples"):
        st.markdown("##### Layer 1 — Alignment QC (uniquely mapped reads)"
                    + (" — for information" if epa_ok else ""))
        _rates = [float(s["pct_unique"]) for s in align["samples"]
                  if s.get("pct_unique") not in (None, "")]
        _low_fence = None
        if len(_rates) >= 4:
            _q1, _q3 = pd.Series(_rates).quantile([0.25, 0.75])
            _low_fence = _q1 - float(st.session_state.qc_iqr_k) * (_q3 - _q1)
        rows = []
        for s in align["samples"]:
            _r = s.get("pct_unique", "")
            _below = s.get("sample") in align_outliers
            rows.append({
                "Sample":            s.get("sample", ""),
                "% Uniquely mapped": _r,
                "Reads (M)":         s.get("total_reads_M", ""),
                "% Multi":           s.get("pct_multi", ""),
                "% Too short":       s.get("pct_too_short", ""),
                "Low vs study":      ("\u2193" if _low_fence is not None and _r not in (None, "")
                                      and float(_r) < _low_fence else ""),
                "Status":            (f"\u2718 below {unique_floor:g}%" if _below else "\u2714 OK"),
            })
        st.dataframe(pd.DataFrame(rows), use_container_width=True, hide_index=True)
        st.caption(
            f"Fails below {unique_floor:g}% uniquely mapped (fixed floor, R-ODAF). "
            f"Mean {align.get('mean_mapping', '?')}% \u00b1 {align.get('std_mapping', '?')}%, "
            f"n = {align.get('n_samples', '?')}. "
            + (f"\u2193 = below the study's Q1 \u2212 {st.session_state.qc_iqr_k:g}\u00b7IQR "
               f"({_low_fence:.1f}%), shown for information only. " if _low_fence is not None else "")
            + ("Not pre-ticked: TempO-Seq library QC's mapped fraction is used instead."
               if epa_ok else "")
        )

    # Layer 2 table
    if pca.get("samples"):
        st.markdown("##### Layer 2 — Expression PCA")

        # ── Display PCA scatter plot if available ──
        # Search comprehensively — the plot could be in qc_results, deg_results, or dromics_results
        _pca_plot_found = False
        _run_name = run_name or _load_state().get("run_name", "")
        _pca_search_paths = [
            # QC-only run output
            Path(outdir) / "runs" / _run_name / "qc_results" / "pca_qc_plot.png",
            # DESeq2 run output (detect_pca_outliers runs inside DESeq2)
            Path(outdir) / "runs" / _run_name / "deg_results" / "pca_qc_plot.png",
            # DRomics run output
            Path(outdir) / "runs" / _run_name / "dromics_results" / "pca_qc_plot.png",
            # Alignment-level QC directory
            Path(outdir) / "qc" / "outlier" / "pca_qc_plot.png",
        ]
        for _pca_candidate in _pca_search_paths:
            if _pca_candidate.exists():
                st.image(str(_pca_candidate),
                         caption="PCA \u2014 Expression QC (outliers marked with \u00d7 and red ring)",
                         use_container_width=True)
                _pca_plot_found = True
                break

        # Fallback: only look in the current run's subdirectories, not across all runs
        if not _pca_plot_found and _run_name:
            for _subdir in ("qc_results", "deg_results", "dromics_results"):
                _fb = Path(outdir) / "runs" / _run_name / _subdir / "pca_qc_plot.png"
                if _fb.exists():
                    st.image(str(_fb),
                             caption="PCA \u2014 Expression QC (outliers marked with \u00d7 and red ring)",
                             use_container_width=True)
                    _pca_plot_found = True
                    break

        if not _pca_plot_found:
            st.caption(
                "\u2139 PCA plot not found. Run **Step 1: QC Check** in the "
                "DESeq2/DRomics tab to generate it."
            )

        # PCA data table
        rows2 = []
        for s in pca["samples"]:
            rows2.append({
                "Sample": s.get("sample", ""),
                "PC1":    round(float(s.get("pc1", 0)), 2),
                "PC2":    round(float(s.get("pc2", 0)), 2),
                "Group":  s.get("condition", s.get("dose", "")),
                "Replicate r": s.get("rep_cor"),
                "Ncov5":  s.get("ncov5"),
                "Nsig80": s.get("nsig80"),
                "Gini":   s.get("gini"),
                "Reasons": ", ".join(s.get("reasons") or []),
                "Status": "\u26a0 OUTLIER" if s.get("flagged") else "\u2714 OK",
            })
        _thr = pca.get("thresholds") or {}
        if _thr:
            st.caption(
                f"Fences ({_thr.get('fence_basis', 'run')}-wide, "
                f"n = {_thr.get('fence_n_samples', '?')}, k = {_thr.get('iqr_k')}): "
                f"Replicate r < {_thr.get('rep_cor_fence')} \u00b7 "
                f"Ncov5 < {_thr.get('ncov5_fence')} \u00b7 "
                f"Nsig80 < {_thr.get('nsig80_fence')} \u00b7 "
                f"Gini > {_thr.get('gini_cutoff')}"
                + (f" \u00b7 dendrogram h = {_thr['group_tree_height']}"
                   if _thr.get("group_tree_height") else "")
                + ". At most one replicate per dose is flagged."
            )
        for _ng in pca.get("noisy_groups") or []:
            st.warning(
                f"Noisy dose group **{_ng.get('group')}**: "
                f"{', '.join(_ng.get('samples') or [])} are all below the "
                f"{_ng.get('check')} limit, so none is flagged automatically. "
                "Review before excluding."
            )
        with st.expander(f"PCA coordinates ({len(rows2)} samples)", expanded=True):
            st.dataframe(pd.DataFrame(rows2), use_container_width=True, hide_index=True)

    # Exclusion checkboxes
    st.markdown("---")
    st.markdown(
        "**Select samples to exclude** "
        "*(outliers are pre-ticked \u2014 untick to keep)*"
    )
    # Only use previously-selected exclusions if they came from the CURRENT QC context.
    # This prevents stale exclusions from a previous run from persisting.
    prev = set(st.session_state.get("exclude_samples", []))
    _qc_fresh = st.session_state.get("_qc_exclusions_set_for", "") == key_prefix
    defaults = prev if (prev and _qc_fresh) else preselect

    # When the automatic set changes (EPA checkbox toggled, thresholds edited), re-tick
    # the boxes to match it. A keyed checkbox ignores value= after its first render.
    _auto_key = f"_auto_excl_{key_prefix}"
    if st.session_state.get(_auto_key) is not None and \
            set(st.session_state[_auto_key]) != preselect:
        for samp in all_samples:
            st.session_state[f"excl_{key_prefix}_{samp}"] = samp in preselect
        defaults = preselect
    st.session_state[_auto_key] = sorted(preselect)

    to_exclude = []
    n_cols = min(4, max(1, len(all_samples)))
    cols = st.columns(n_cols)
    for i, samp in enumerate(all_samples):
        is_outlier = samp in auto_exclude
        label = f"{'⚠ ' if is_outlier else ''}{samp}"
        if use_epa and samp in epa_failed:
            label += f" ({EPA_FLAG_LABEL.get(epa_failed[samp], epa_failed[samp])})"
        elif samp in align_outliers and not epa_ok:
            label += f" (< {unique_floor:g}% uniquely mapped)"
        elif samp in carried and not is_outlier:
            label += " (Phase 1 review)"
        with cols[i % n_cols]:
            if st.checkbox(label, value=(samp in defaults), key=f"excl_{key_prefix}_{samp}"):
                to_exclude.append(samp)

    # A dose group left with fewer than 2 replicates can't be fitted
    meta_df = st.session_state.get("meta_df")
    if to_exclude and meta_df is not None and \
            {"Sample_Name", "Treatment"} <= set(meta_df.columns):
        _md = meta_df[meta_df["Sample_Name"].astype(str).isin(all_samples)].copy()
        # build labels in plain Python: pandas string dtype keeps NaN through astype(str)
        _doses = _md["Dose"] if "Dose" in _md.columns else [None] * len(_md)
        _md["_grp"] = [str(t) if pd.isna(d) else f"{t} {d}" for t, d in zip(_md["Treatment"], _doses)]
        _kept = _md[~_md["Sample_Name"].astype(str).isin(to_exclude)].groupby("_grp").size()
        _thin = [g for g in _md["_grp"].unique() if _kept.get(g, 0) < 2]
        if _thin:
            st.warning("These groups would keep fewer than 2 replicates and drop out of the "
                       "analysis: " + ", ".join(sorted(_thin)))

    # Reasons for each exclusion, written next to the results when the run launches
    st.session_state["_qc_exclusion_record"] = {
        "excluded": {s: ([f"EPA: {epa_failed[s]}"] if use_epa and s in epa_failed else [])
                        + ([f"low uniquely mapped (< {unique_floor:g}%)"]
                           if s in align_outliers and not epa_ok else [])
                        + (["PCA/replicate QC"] if s in pca_outliers else [])
                        + (["Phase 1 review"] if s in carried and s not in auto_exclude else [])
                        + ([] if s in preselect else ["manual"])
                     for s in to_exclude},
        "epa_library_qc": None if not epa_ok else {
            "enabled": bool(use_epa),
            "mode": epa.get("mode"),
            "thresholds": epa.get("thresholds"),
            "threshold_source": epa.get("threshold_source"),
            "fence": epa.get("fence"),
        },
    }
    st.session_state["exclude_samples"] = to_exclude
    st.session_state["_qc_exclusions_set_for"] = key_prefix
    return to_exclude


# ─────────────────────────────────────────────────────────────────────────────
#  Results Display
# ─────────────────────────────────────────────────────────────────────────────

def _jv(d: dict, k: str, default=0):
    """Extract a value, unwrapping R jsonlite list wrappers."""
    v = d.get(k, default)
    return v[0] if isinstance(v, list) and v else v


def display_results(run_dir: Path):
    deg_dir = run_dir / "deg_results"
    dr_dir  = run_dir / "dromics_results"

    # --- DESeq2 ---
    st.markdown("#### DESeq2")
    summary_path = deg_dir / "analysis_summary.json"
    if summary_path.exists():
        s = json.loads(summary_path.read_text())
        n_samples = _jv(s, "samples_analyzed")
        n_genes = _jv(s, "total_genes")
        n_degs = _jv(s, "sig_relaxed")
        n_up = _jv(s, "upregulated")
        n_down = _jv(s, "downregulated")

        # Custom metric cards
        mc = st.columns(5)
        for col, val, label in zip(mc,
            [n_samples, f"{n_genes:,}", f"{n_degs:,}", f"{n_up:,}", f"{n_down:,}"],
            ["Samples", "Genes Tested", "DEGs (FDR<0.05)", "\u2b06 Upregulated", "\u2b07 Downregulated"]):
            col.markdown(
                f'<div class="metric-card"><div class="val">{val}</div>'
                f'<div class="lab">{label}</div></div>',
                unsafe_allow_html=True)

        # Info line
        pca_out = _jv(s, "pca_outliers_flagged", 0)
        batch_cov = "Yes (design covariate)" if _jv(s, "batch_as_covariate") else "No"
        batch_pca = "Yes" if _jv(s, "batch_corrected_pca") else "No"
        st.caption(
            f"Batch in design: {batch_cov} \u00b7 "
            f"Batch-corrected PCA: {batch_pca} \u00b7 "
            f"PCA outliers flagged: {pca_out} \u00b7 "
            f"Doses analyzed: {_jv(s, 'doses_analyzed', 'N/A')}"
        )

        pc, vc = st.columns(2)
        pca_img = deg_dir / "Final_PCA_Plot.png"
        vol_img = deg_dir / "Volcano_Plot.png"
        if pca_img.exists():
            pca_cap = "PCA \u2014 batch-corrected VST" if _jv(s, "batch_corrected_pca") else "PCA \u2014 VST counts"
            pc.image(str(pca_img), caption=pca_cap, use_container_width=True)
        if vol_img.exists():
            vc.image(str(vol_img), caption="Volcano Plot", use_container_width=True)

        sig_csv = deg_dir / "Custom_Filtered_DEGs.csv"
        if sig_csv.exists():
            with st.expander(f"\U0001f4ca Top DEGs ({min(30, n_degs)} shown)", expanded=True):
                st.dataframe(_sci_df(pd.read_csv(sig_csv).head(30)), use_container_width=True, hide_index=True)
            dl_cols = st.columns(4)
            for col, fname in zip(dl_cols, ["All_Results.csv", "Custom_Filtered_DEGs.csv",
                                             "Upregulated_Genes.csv", "Downregulated_Genes.csv"]):
                fp = deg_dir / fname
                if fp.exists():
                    col.download_button(
                        f"\u2b07 {fname.replace('_', ' ').replace('.csv', '')}",
                        fp.read_bytes(), file_name=fname, mime="text/csv",
                        key=f"dl_{run_dir.name}_{fname}",
                    )
    else:
        st.info("No DESeq2 results in this run.")

    st.divider()

    # --- Pathway Enrichment (ORA) ---
    st.markdown("#### Pathway Enrichment")
    enrich_dir = deg_dir / "enrichment"
    enrich_summary_path = enrich_dir / "enrichment_summary.json"
    if enrich_summary_path.exists():
        es = json.loads(enrich_summary_path.read_text())
        if es.get("status") == "skipped":
            _reason = {
                "no_degs": "No DEG file was produced by DESeq2.",
                "zero_degs": "Zero significant DEGs at the configured FDR/log2FC threshold — nothing to test for enrichment.",
                "clusterProfiler_missing": "The clusterProfiler R package is not installed. Re-run setup.sh, or install it "
                                            "manually with BiocManager::install(\"clusterProfiler\").",
            }.get(es.get("reason"), es.get("reason", "Unknown reason."))
            st.info(f"ℹ Pathway enrichment skipped — {_reason}")
        else:
            st.caption(
                f"{_jv(es, 'n_degs')} DEGs tested "
                f"({_jv(es, 'n_degs_entrez')} Entrez-mapped) against a background of "
                f"{_jv(es, 'n_background')} genes · "
                f"padj < {_jv(es, 'padj_cutoff')} · qvalue < {_jv(es, 'qvalue_cutoff')}"
            )
            results = es.get("results") or {}
            if not results:
                st.info("ℹ No databases were run.")
            for tag, r in results.items():
                label = r.get("label", tag)
                if not r.get("ran"):
                    _why = {
                        "package_missing": "required R package not installed",
                        "no_entrez_ids": "no DEGs could be mapped to Entrez IDs",
                        "load_failed": "gene sets failed to load",
                    }.get(r.get("reason"), r.get("reason", "not run"))
                    st.caption(f"⚠ **{label}**: skipped — {_why}")
                    continue
                n_terms = r.get("n_terms", 0)
                with st.expander(f"{label} — {n_terms} significant term{'s' if n_terms != 1 else ''}",
                                  expanded=(n_terms > 0)):
                    if n_terms == 0:
                        st.caption("No significantly enriched terms at the configured cutoffs.")
                        continue
                    dot_img = enrich_dir / f"enrichment_{tag}_dotplot.png"
                    bar_img = enrich_dir / f"enrichment_{tag}_barplot.png"
                    if dot_img.exists() or bar_img.exists():
                        ec1, ec2 = st.columns(2)
                        if dot_img.exists():
                            ec1.image(str(dot_img), use_container_width=True)
                        if bar_img.exists():
                            ec2.image(str(bar_img), use_container_width=True)
                    csv_path = enrich_dir / f"enrichment_{tag}.csv"
                    if csv_path.exists():
                        st.dataframe(_sci_df(pd.read_csv(csv_path).head(30)), use_container_width=True, hide_index=True)
                        st.download_button(
                            f"⬇ {label} results (CSV)",
                            csv_path.read_bytes(), file_name=csv_path.name, mime="text/csv",
                            key=f"dl_{run_dir.name}_{tag}",
                        )
    else:
        st.info("No pathway enrichment results in this run "
                "(enable it in the sidebar before running DESeq2).")

    st.divider()

    # --- DRomics ---
    st.markdown("#### DRomics / BMD")
    dp = dr_dir / "dromics_summary.json"
    if dp.exists():
        ds = json.loads(dp.read_text())
        n_genes_dr   = _jv(ds, "total_genes_final")
        n_responsive = _jv(ds, "genes_selected")
        n_models     = _jv(ds, "models_fitted")

        # ── Top metric cards ──────────────────────────────────────────────────
        metrics = [
            (f"{n_genes_dr:,}",   "Genes Analyzed"),
            (f"{n_responsive:,}", "Responsive Genes"),
            (f"{n_models:,}",     "Models Fitted"),
        ]
        if ds.get("bmd_performed") and ds.get("bmd_summary"):
            bms = ds["bmd_summary"]
            median_bmd = _sci(_jv(bms, "median_bmd", 0))
            metrics.append((f"{median_bmd} \u03bcM", "Median Gene BMD"))
        if ds.get("tpod_performed") and ds.get("tpod_summary"):
            tpod_val = _sci(_jv(ds["tpod_summary"], "tpod_value", 0))
            metrics.append((f"{tpod_val} \u03bcM", "tPOD (NTP 2018)"))

        mc = st.columns(len(metrics))
        for col, (val, label) in zip(mc, metrics):
            col.markdown(
                f'<div class="metric-card"><div class="val">{val}</div>'
                f'<div class="lab">{label}</div></div>',
                unsafe_allow_html=True)

        # ── Batch / PCA info line ─────────────────────────────────────────────
        st.caption(
            f"Samples: {_jv(ds, 'total_samples_final')} \u00b7 "
            f"Dose levels: {_jv(ds, 'dose_levels')} \u00b7 "
            f"PCA outliers: {_jv(ds, 'pca_outliers_flagged', 0)}"
        )

        # ── Model quality panel ───────────────────────────────────────────────
        mq = ds.get("model_quality")
        if mq:
            with st.expander("\U0001f4cf Model Quality Metrics", expanded=True):
                q1, q2, q3, q4 = st.columns(4)
                q1.metric("Median pseudo-R²",  f"{_jv(mq, 'median_pseudo_R2', '?')}")
                q2.metric("Median SNR",         f"{_jv(mq, 'median_SNR', '?')}")
                q3.metric("R² ≥ 0.5",           f"{_jv(mq, 'pct_R2_above_0.5', '?')}%")
                q4.metric("SNR ≥ 2",            f"{_jv(mq, 'pct_SNR_above_2', '?')}%")

                qa, qb = st.columns(2)
                with qa:
                    st.caption(
                        f"Mean pseudo-R²: {_jv(mq, 'mean_pseudo_R2', '?')} \u00b7 "
                        f"R² ≥ 0.3: {_jv(mq, 'pct_R2_above_0.3', '?')}% \u00b7 "
                        f"SNR ≥ 1: {_jv(mq, 'pct_SNR_above_1', '?')}% \u00b7 "
                        f"Median SDres: {_jv(mq, 'median_SDres', '?')}"
                    )
                with qb:
                    model_dist = mq.get("model_distribution") or {}
                    trend_dist = mq.get("trend_distribution") or {}
                    if model_dist:
                        model_str = " \u00b7 ".join(f"{k}: {v}" for k, v in model_dist.items())
                        st.caption(f"Models: {model_str}")
                    if trend_dist:
                        trend_str = " \u00b7 ".join(f"{k}: {v}" for k, v in trend_dist.items())
                        st.caption(f"Trends: {trend_str}")

        # ── NTP quality filter summary ────────────────────────────────────────
        if ds.get("bmd_performed") and ds.get("bmd_summary"):
            bms = ds["bmd_summary"]
            ntp = bms.get("ntp_quality_filters") or {}
            if ntp:
                with st.expander("\U0001f6e1\ufe0f NTP 2018 / EFSA Quality Filters Applied", expanded=False):
                    f1, f2, f3, f4 = st.columns(4)
                    f1.metric("Removed: BMD > max dose",
                               _jv(ntp, "n_removed_maxdose", 0),
                               help=f"max dose = {_sci(_jv(ntp, 'max_dose', 0))} µM")
                    f2.metric("Flagged: BMD extrapolated",
                               _jv(ntp, "n_extrapolated", 0),
                               help=f"threshold = lowest_dose / {_jv(ntp, 'extrap_factor', 10)} "
                                    f"= {_sci(_jv(ntp, 'extrap_threshold', 0))} µM")
                    f3.metric("Removed: BMDU/BMDL ratio",
                               _jv(ntp, "n_removed_ratio", 0),
                               help=f"ratio threshold = {_jv(ntp, 'ratio_threshold', 40)}")
                    f4.metric("Removed: fold-change filter",
                               _jv(ntp, "n_fold_change_removed", 0),
                               help=f"min |log2FC| = {_jv(ntp, 'fold_change_min', 0)}")
                    st.caption(
                        f"Bootstrap CI available: {'Yes' if ntp.get('has_bootstrap_ci') else 'No'} \u00b7 "
                        f"Gene selection method: {_jv(ntp, 'select_method', '?')} \u00b7 "
                        f"Total BMDs before filters: {_jv(bms, 'total_bmds', '?')} \u00b7 "
                        f"After filters: {_jv(bms, 'total_bmds_filtered', '?')}"
                    )

        # ── tPOD highlight box ────────────────────────────────────────────────
        if ds.get("tpod_performed") and ds.get("tpod_summary"):
            tpod = ds["tpod_summary"]
            # NTP 2018: a median BMD <10-fold below the lowest positive dose is
            # reported only as such, without BMDL/BMDU.
            if _jv(tpod, "tpod_below_extrap", False):
                _tpod_txt = (f'{_sci(_jv(tpod, "tpod_value", 0))} \u03bcM '
                             f'(&lt;10-fold below lowest dose, &lt;{_sci(_jv(tpod, "extrap_threshold", 0))} \u03bcM)')
            elif all(isinstance(_jv(tpod, k, None), (int, float)) for k in ("tpod_bmdl", "tpod_bmdu")):
                # jsonlite writes a missing value as null or "NA"; show the
                # interval only when both bounds are real numbers.
                _tpod_txt = (f'{_sci(_jv(tpod, "tpod_value", 0))} \u03bcM '
                             f'(BMDL {_sci(_jv(tpod, "tpod_bmdl", 0))} \u2013 BMDU {_sci(_jv(tpod, "tpod_bmdu", 0))})')
            else:
                _tpod_txt = f'{_sci(_jv(tpod, "tpod_value", 0))} \u03bcM'
            st.markdown(
                f'<div class="box-info" style="border-color:rgba(255,87,34,.4);background:rgba(255,87,34,.04)">'
                f'\U0001f3af <b>Transcriptomic Point of Departure (tPOD): '
                f'{_tpod_txt}</b><br>'
                f'Pathway: <b>{_jv(tpod, "tpod_pathway", "?")}</b> '
                f'({_jv(tpod, "tpod_pathway_id", "")}) &nbsp;\u00b7&nbsp; '
                f'Category: {_jv(tpod, "tpod_category", "?")} &nbsp;\u00b7&nbsp; '
                f'{_jv(tpod, "tpod_n_genes", "?")} genes &nbsp;\u00b7&nbsp; '
                f'{_jv(tpod, "tpod_coverage", "?")}% coverage &nbsp;\u00b7&nbsp; '
                f'Method: NTP 2018 gene set &nbsp;\u00b7&nbsp; '
                f'{_jv(tpod, "n_pathways_tested", "?")} pathways tested<br>'
                f'<span style="color:#7a90a4;font-size:.75rem">'
                f'Gene-level median BMD: {_sci(_jv(tpod, "gene_level_median", 0))} \u03bcM '
                f'&nbsp;\u00b7&nbsp; Gene-level Q25: {_sci(_jv(tpod, "gene_level_q25", 0))} \u03bcM'
                f'</span></div>',
                unsafe_allow_html=True)

            # ── All tPOD methods comparison table ─────────────────────────────
            tpod_methods = tpod.get("tpod_methods") or {}
            if tpod_methods:
                with st.expander("\U0001f4cb All tPOD Methods Comparison", expanded=True):
                    rows = []
                    for key, m in tpod_methods.items():
                        if isinstance(m, dict):
                            _val = m.get("value")
                            rows.append({
                                "Method":       m.get("label", key),
                                # None when no gene set qualified (e.g. nothing
                                # cleared the coverage-gated method's threshold)
                                "tPOD (µM)":    float(_unbox(_val)) if _val is not None else None,
                                "Reference":    m.get("ref", ""),
                                "Genes Used":   m.get("n_genes_used", ""),
                                "Pathway":      m.get("pathway_name", ""),
                                "Coverage (%)": m.get("coverage_pct", ""),
                            })
                    if rows:
                        st.dataframe(
                            _sci_df(pd.DataFrame(rows).sort_values("tPOD (µM)")),
                            use_container_width=True, hide_index=True
                        )

            # ── Per-collection tPOD breakdown ──────────────────────────────────
            coll_tpod = tpod.get("collection_tpod") or {}
            if coll_tpod:
                with st.expander("\U0001f5c2\ufe0f tPOD by Gene Set Collection", expanded=False):
                    crows = []
                    for cat, info in coll_tpod.items():
                        if isinstance(info, dict):
                            crows.append({
                                "Collection":   cat,
                                "tPOD (µM)":    float(_unbox(info.get("tpod_value", 0))),
                                "Pathway":      info.get("pathway_name", ""),
                                "Pathway ID":   info.get("pathway_id", ""),
                                "Genes":        info.get("n_genes", ""),
                                "Coverage (%)": info.get("coverage_pct", ""),
                                "Pathways Tested": info.get("n_pathways", ""),
                            })
                    if crows:
                        st.dataframe(
                            _sci_df(pd.DataFrame(crows).sort_values("tPOD (µM)")),
                            use_container_width=True, hide_index=True
                        )

            # ── Top 5 pathways ─────────────────────────────────────────────────
            top5 = tpod.get("top5_pathways") or []
            if top5:
                with st.expander("\U0001f3c6 Top 5 Most Sensitive Pathways", expanded=False):
                    t5rows = []
                    for pw in top5:
                        if isinstance(pw, dict):
                            t5rows.append({
                                "Pathway":      pw.get("name", ""),
                                "ID":           pw.get("id", ""),
                                "Category":     pw.get("category", ""),
                                "Median BMD (µM)": float(_unbox(pw.get("median_bmd", 0))),
                                "Genes":        pw.get("n_genes", ""),
                                "Coverage (%)": pw.get("coverage", ""),
                            })
                    if t5rows:
                        st.dataframe(_sci_df(pd.DataFrame(t5rows)), use_container_width=True, hide_index=True)

            # ── Per-pathway dose-response curves ─────────────────────────────────
            # Each gene's already-fitted curve overlaid, for the top sensitive
            # pathways — makes coverage/evidence-strength visible at a glance:
            # a pathway with few, noisy member curves looks visibly thinner than
            # one with many genes agreeing tightly, even when both cleared the
            # same NTP filter and either could technically "win" the headline
            # tPOD (NTP 2018's method doesn't distinguish between them either).
            curve_files = tpod.get("pathway_curve_files") or []
            if curve_files:
                with st.expander(
                    f"\U0001f4c8 Dose-Response Curves — Top {len(curve_files)} Sensitive Pathways",
                    expanded=True,
                ):
                    st.caption(
                        "Grey lines: each member gene's own fitted curve. Dots: each "
                        "gene's own BMD. Dashed line: the pathway's reported median BMD. "
                        "A pathway with only a handful of thin, sparse curves is weaker "
                        "evidence than one with many genes agreeing — even if its "
                        "number is lower."
                    )
                    cc = st.columns(2)
                    for i, cf in enumerate(curve_files):
                        if not isinstance(cf, dict):
                            continue
                        fp = dr_dir / cf.get("file", "")
                        if fp.exists():
                            cc[i % 2].image(str(fp), use_container_width=True)

        # ── Plots row 1: dose-response + BMD distribution ─────────────────────
        c1, c2 = st.columns(2)
        for ci, fname, cap in [(c1, "dose_response_curves.png", "Dose-Response Curves"),
                                (c2, "bmd_distribution.png",    "BMD Distribution")]:
            fp = dr_dir / fname
            if fp.exists():
                ci.image(str(fp), caption=cap, use_container_width=True)

        # ── Plots row 2: pathway sensitivity + top 25 genes ───────────────────
        pw_plot = dr_dir / "pathway_sensitivity.png"
        top25_img = dr_dir / "top25_sensitive_genes.png"
        if pw_plot.exists() or top25_img.exists():
            pc1, pc2 = st.columns(2)
            if pw_plot.exists():
                pc1.image(str(pw_plot), caption="Pathway Sensitivity (NTP 2018 tPOD)",
                          use_container_width=True)
            if top25_img.exists():
                pc2.image(str(top25_img), caption="Top 25 Most Sensitive Genes (by BMD)",
                          use_container_width=True)

        # ── Pathway table ─────────────────────────────────────────────────────
        pw_csv = dr_dir / "pathway_bmd_summary.csv"
        if pw_csv.exists():
            with st.expander("\U0001f4ca Pathway BMD Summary (NTP 2018)", expanded=False):
                st.dataframe(_sci_df(pd.read_csv(pw_csv).head(50)), use_container_width=True, hide_index=True)

        # ── Model quality table ───────────────────────────────────────────────
        mq_csv = dr_dir / "model_quality_metrics.csv"
        if mq_csv.exists():
            with st.expander("\U0001f4c8 Model Fit Quality (pseudo-R² / SNR per gene)", expanded=False):
                st.dataframe(pd.read_csv(mq_csv).head(50), use_container_width=True, hide_index=True)

        # ── Downloads ─────────────────────────────────────────────────────────
        dl_files = [
            "bmd_results.csv",
            "top50_sensitive_genes.csv",
            "dose_response_models.csv",
            "model_quality_metrics.csv",
            "model_fit_summary.csv",
            "pathway_bmd_summary.csv",
            "selected_responding_genes.csv",
        ]
        available = [f for f in dl_files if (dr_dir / f).exists()]
        if available:
            dl_cols = st.columns(min(len(available), 4))
            for i, fname in enumerate(available):
                fp = dr_dir / fname
                dl_cols[i % 4].download_button(
                    f"\u2b07 {fname.replace('_', ' ').replace('.csv', '')}",
                    fp.read_bytes(), file_name=fname, mime="text/csv",
                    key=f"dl_{run_dir.name}_{fname}",
                )
    else:
        st.info("No DRomics results in this run.")


# ═════════════════════════════════════════════════════════════════════════════
#  PAGE CONFIG + CSS
# ═════════════════════════════════════════════════════════════════════════════

st.set_page_config(
    page_title="ARACRA Pipeline",
    page_icon="\U0001f9ec",
    layout="wide",
    initial_sidebar_state="expanded",
)

st.markdown("""
<style>
@import url('https://fonts.googleapis.com/css2?family=JetBrains+Mono:wght@400;500;600&family=DM+Sans:wght@300;400;500;600;700&display=swap');
html,body,[class*="css"]{font-family:'DM Sans',sans-serif;-webkit-font-smoothing:antialiased}
/* ── Header ── */
.header{background:linear-gradient(135deg,#0a1118 0%,#0f1d2b 60%,#0d2234 100%);border-left:3px solid #00d4aa;border-radius:0 10px 10px 0;padding:1.3rem 2rem;margin-bottom:1.6rem;box-shadow:0 4px 20px rgba(0,0,0,.25)}
.header h1{font-family:'JetBrains Mono',monospace;color:#00d4aa;font-size:1.5rem;margin:0;letter-spacing:-.3px;font-weight:600}
.header p{color:#7a90a4;font-size:.82rem;margin:5px 0 0 0;letter-spacing:.2px}
/* ── Section labels ── */
.sec{font-family:'JetBrains Mono',monospace;font-size:.65rem;color:#00b894;text-transform:uppercase;letter-spacing:2.5px;margin:1.2rem 0 .4rem 0;border-bottom:1px solid rgba(0,212,170,.15);padding-bottom:4px}
/* ── Token chips ── */
.tok{display:inline-block;background:rgba(0,212,170,.06);border:1px solid rgba(0,212,170,.2);color:#00d4aa;font-family:'JetBrains Mono',monospace;font-size:.65rem;padding:2px 8px;border-radius:4px;margin:2px;transition:background .15s}
.tok:hover{background:rgba(0,212,170,.12)}
/* ── Status indicators ── */
.s-idle{font-family:'JetBrains Mono',monospace;color:#6c7a89;font-size:.95rem;font-weight:600}
.s-run{font-family:'JetBrains Mono',monospace;color:#4da6ff;font-size:.95rem;font-weight:600;animation:pulse 2s ease-in-out infinite}
.s-ok{font-family:'JetBrains Mono',monospace;color:#00d4aa;font-size:.95rem;font-weight:600}
.s-err{font-family:'JetBrains Mono',monospace;color:#ff6b6b;font-size:.95rem;font-weight:600}
.s-stp{font-family:'JetBrains Mono',monospace;color:#ffa726;font-size:.95rem;font-weight:600}
.s-review{font-family:'JetBrains Mono',monospace;color:#b388ff;font-size:.95rem;font-weight:600}
@keyframes pulse{0%,100%{opacity:1}50%{opacity:.6}}
/* ── Tool check ── */
.tok-warn{color:#ffb020;font-family:'JetBrains Mono',monospace;font-size:.75rem;display:block;padding:1px 0}
.tok-ok{color:#00d4aa;font-family:'JetBrains Mono',monospace;font-size:.75rem;display:block;padding:1px 0}
.tok-err{color:#ff6b6b;font-family:'JetBrains Mono',monospace;font-size:.75rem;display:block;padding:1px 0}
/* ── Info/warn boxes ── */
.box-info{background:rgba(0,212,170,.04);border:1px solid rgba(0,212,170,.18);border-radius:8px;padding:.55rem .9rem;color:#00d4aa;font-size:.8rem;margin:4px 0;backdrop-filter:blur(4px)}
.box-warn{background:rgba(255,167,38,.04);border:1px solid rgba(255,167,38,.2);border-radius:8px;padding:.55rem .9rem;color:#ffa726;font-size:.8rem;margin:4px 0;backdrop-filter:blur(4px)}
.box-err{background:rgba(255,107,107,.04);border:1px solid rgba(255,107,107,.2);border-radius:8px;padding:.55rem .9rem;color:#ff6b6b;font-size:.8rem;margin:4px 0}
.box-sys{background:rgba(15,25,35,.6);border:1px solid rgba(30,45,61,.6);border-radius:8px;padding:.6rem .9rem;font-family:'JetBrains Mono',monospace;font-size:.7rem;color:#7a90a4;margin:4px 0}
.tool-group{background:rgba(15,25,35,.5);border:1px solid rgba(30,45,61,.5);border-radius:8px;padding:.7rem .9rem;margin:4px 0}
/* ── Metric cards ── */
.metric-card{background:rgba(0,212,170,.03);border:1px solid rgba(0,212,170,.12);border-radius:10px;padding:.8rem 1rem;text-align:center;margin:2px 0}
.metric-card .val{font-family:'JetBrains Mono',monospace;font-size:1.4rem;font-weight:600;color:#00d4aa}
.metric-card .lab{font-size:.72rem;color:#7a90a4;margin-top:2px;text-transform:uppercase;letter-spacing:1px}
/* ── Phase indicator ── */
.phase-badge{display:inline-block;font-family:'JetBrains Mono',monospace;font-size:.65rem;padding:3px 10px;border-radius:12px;letter-spacing:1px;font-weight:500}
.phase-1{background:rgba(77,166,255,.12);color:#4da6ff;border:1px solid rgba(77,166,255,.25)}
.phase-2{background:rgba(179,136,255,.12);color:#b388ff;border:1px solid rgba(179,136,255,.25)}
.phase-qc{background:rgba(255,167,38,.12);color:#ffa726;border:1px solid rgba(255,167,38,.25)}
/* ── Better scrollbar ── */
::-webkit-scrollbar{width:6px}
::-webkit-scrollbar-track{background:transparent}
::-webkit-scrollbar-thumb{background:rgba(0,212,170,.2);border-radius:3px}
::-webkit-scrollbar-thumb:hover{background:rgba(0,212,170,.35)}
/* ── Tab styling ── */
.stTabs [data-baseweb="tab-list"]{gap:8px}
.stTabs [data-baseweb="tab"]{font-family:'DM Sans',sans-serif;font-weight:500;font-size:.85rem}
</style>
""", unsafe_allow_html=True)


# ═════════════════════════════════════════════════════════════════════════════
#  SESSION STATE
# ═════════════════════════════════════════════════════════════════════════════

_defaults = {
    "accessions":       [],
    "meta_df":          None,
    "meta_path":        None,
    "show_results":     False,
    "chemicals":        [],
    "tools":            None,
    "fdr_strict":       0.01,
    "fdr_relaxed":      0.05,
    "log2fc":           1.0,
    "read_thresh":      1_000_000,
    "qc_iqr_k":         3.0,
    "rodaf_dendro":     False,
    "group_tree_height": 0.2,
    "dr_fdr":           0.05,
    "dr_criterion":     "AICc",
    "perform_bmd":      True,
    "bmd_bootstrap":    False,
    "dr_select_method": "quadratic",
    "dr_transfo":       "auto",
    "dr_bmd_z":         1.0,
    "dr_bmd_x":         10.0,
    "dr_niter":         1000,
    "bmdu_bmdl_ratio":  40.0,
    "bmd_max_dose_filter": True,
    "bmd_extrap_factor": 10.0,
    "bmd_extrap_filter": False,
    "pathway_min_coverage": 20.0,
    "fold_change_min":  0.0,
    "use_msigdb":       True,
    # Pathway enrichment (ORA). Pre-registered here — not just set by their
    # own widgets in tab_params — because _build_params() (called from
    # tab_full/tab_analysis, which render *before* tab_params in script
    # order) reads them on every run, including the very first one.
    "enrich_go_bp":     True,
    "enrich_go_mf":     False,
    "enrich_go_cc":     False,
    "enrich_kegg":      True,
    "enrich_reactome":  True,
    "enrich_msigdb_h":  True,
    "enrich_msigdb_c2": False,
    "enrich_padj":      0.05,
    "enrich_qvalue":    0.2,
    # EPA library QC (TempO-Seq). "auto" thresholds are fitted on the data each time.
    "epa_qc_enabled":    True,
    "epa_fence_exclude": [],
    "epa_min_mapd_frac": 0.50,
    "epa_min_mapd_n":    300000,
    "epa_nsig80_auto":   True,
    "epa_min_nsig80":    1000.0,
    "epa_ncov5_auto":    True,
    "epa_min_ncov5":     5000.0,
    "epa_gini_auto":     True,
    "epa_max_gini":      0.95,
    # Bulk RNA-seq alignment QC: fixed floor on STAR % uniquely mapped (R-ODAF FMR)
    "rna_min_unique_pct": 50.0,
    "count_matrix_path": None,
    "count_matrix_df":  None,
    "exclude_samples":  [],
    "col_map":          {},     # user column name → standard name mapping
    "_phase1_transferred": False,
    "_current_run_id":  None,   # tracks which run the current session state belongs to
    "_analysis_qc_run_id": None,  # tracks which run_name the QC was run for
}
# Restore tunable analysis parameters from the last session that touched them,
# so a hot-reload / server restart / fresh tab doesn't silently fall back to
# hardcoded defaults (see PERSISTED_PARAM_KEYS above for why this matters).
_defaults.update(_load_persisted_params())
for k, v in _defaults.items():
    if k not in st.session_state:
        st.session_state[k] = v

# Auto-populate chemicals list from metadata if available
if not st.session_state.chemicals and st.session_state.meta_df is not None:
    _df = st.session_state.meta_df
    if hasattr(_df, 'columns') and "Treatment" in _df.columns:
        st.session_state.chemicals = sorted(_df["Treatment"].unique().tolist())

# Reconcile running state
state   = _load_state()
running = _is_running()

# If state says running but process is dead → detect final status
if state.get("status") == "running" and not running:
    final = detect_completion()
    state["status"] = final or "failed"
    _save_state(state)
    _clear_pid()
    # Force a clean rerun so the full page re-evaluates with updated state.
    # Without this, the QC gate and inline results don't see the new output files
    # because they rendered in the same pass that discovered completion.
    st.rerun()

# On fresh page load (no prior interaction), don't auto-show old results
# Reset UI flags on genuine fresh page load only (not hot-reload)
if "_app_initialized" not in st.session_state:
    st.session_state._app_initialized = True
    st.session_state.show_results = False
    st.session_state._show_prev_qc = False
    # Clear stale analysis state from previous session to prevent
    # old QC/results from bleeding into the DESeq2/DRomics tab
    st.session_state.exclude_samples = []
    st.session_state._qc_valid = False
    st.session_state._analysis_qc_run_id = None
    st.session_state._current_run_id = None
    st.session_state._phase1_transferred = False
    # Results are only shown automatically for a pipeline run started in this
    # browser session. A run still in progress (e.g. after a page refresh) is adopted.
    st.session_state._session_run_start = state.get("start_time") if running else None

# Also reset stale state when pipeline isn't running and status is from a previous session
if not running and state.get("status") in ("completed", "failed", "stopped"):
    # Check if the state is stale (older than current session)
    state_time = state.get("start_time", "")
    if state_time:
        try:
            from datetime import timedelta
            elapsed = datetime.now() - datetime.fromisoformat(state_time)
            # If the last run finished more than 1 hour ago, consider it stale
            if elapsed > timedelta(hours=1):
                state["_stale"] = True
        except Exception:
            pass

STATUS_MAP = {
    "idle":      ("\u25cb  IDLE",      "s-idle"),
    "running":   ("\u25cf  RUNNING",   "s-run"),
    "completed": ("\u2714  COMPLETED", "s-ok"),
    "failed":    ("\u2718  FAILED",    "s-err"),
    "stopped":   ("\u23f9  STOPPED",   "s-stp"),
    "review":    ("\u2714  REVIEW QC", "s-review"),
}

# ═════════════════════════════════════════════════════════════════════════════
#  HEADER
# ═════════════════════════════════════════════════════════════════════════════

st.markdown("""
<div class="header">
  <h1>\U0001f9ec ARACRA Pipeline</h1>
  <p>RNA-seq &amp; TempO-Seq Analysis &nbsp;\u2502&nbsp;
     SRA \u2192 fastp \u2192 STAR/HISAT2 \u2192 QC \u2192 featureCounts/Salmon \u2192 DESeq2 \u2192 DRomics/BMD
     &nbsp;\u2502&nbsp; <span style="opacity:.6">v2.0</span></p>
</div>""", unsafe_allow_html=True)


# ═════════════════════════════════════════════════════════════════════════════
#  SIDEBAR
# ═════════════════════════════════════════════════════════════════════════════

with st.sidebar:
    sysinfo = get_sysinfo()
    st.markdown(
        f'<div class="box-sys">'
        f'\U0001f5a5 <b>System</b><br>'
        f'&nbsp;&nbsp;RAM: {sysinfo["ram_total"]} ({sysinfo["ram_avail"]} free)<br>'
        f'&nbsp;&nbsp;CPUs: {sysinfo["cpus"]}<br>'
        f'&nbsp;&nbsp;Disk: {sysinfo["disk"]}<br>'
        f'&nbsp;&nbsp;Aligner: {RECOMMENDED_ALIGNER.upper()}'
        f'</div>',
        unsafe_allow_html=True,
    )

    if not SETUP_DONE:
        st.markdown(
            '<div class="box-warn">\u26a0 .env not found \u2014 run setup.sh first.</div>',
            unsafe_allow_html=True,
        )

    st.markdown('<p class="sec">\U0001f4c2 Reference Files</p>', unsafe_allow_html=True)
    star_index   = st.text_input("STAR index",       value=STAR_INDEX,       key="star_idx")
    hisat2_index = st.text_input("HISAT2 index",     value=HISAT2_INDEX,     key="h2_idx")
    salmon_index = st.text_input("Salmon index",     value=SALMON_INDEX,     key="sal_idx")
    gtf          = st.text_input("GTF annotation",   value=GTF_PATH,         key="gtf_in")
    bed          = st.text_input("RefSeq BED",       value=BED_PATH,         key="bed_in")
    hk_bed       = st.text_input("Housekeeping BED", value=HK_BED_PATH,     key="hk_bed_in")
    refflat      = st.text_input("refFlat",          value=REFFLAT_PATH,     key="refflat_in")
    screen_conf  = st.text_input("FastQ Screen conf", value=SCREEN_CONF_PATH, key="screen_in")

    # Show which optional references are actually present, so a missing file is
    # visible here rather than discovered when a pipeline process crashes.
    _ref_status = [
        ("RefSeq BED",       _file_ok(bed)),
        ("Housekeeping BED", _file_ok(hk_bed)),
        ("refFlat",          _file_ok(refflat)),
        ("FastQ Screen",     _file_ok(screen_conf)),
    ]
    _missing_refs = [n for n, okv in _ref_status if not okv]
    if _missing_refs:
        st.markdown(
            f'<div class="box-warn">\u26a0 Missing: {", ".join(_missing_refs)}'
            f'<br><span style="font-size:.7rem">Related modules are disabled. '
            f'Re-run setup.sh to fetch them.</span></div>',
            unsafe_allow_html=True,
        )

    st.markdown('<p class="sec">\U0001f4c1 Directories</p>', unsafe_allow_html=True)
    outdir  = st.text_input("Output directory", value=DEFAULT_OUT,  key="out_in")
    workdir = st.text_input("Work directory",   value=DEFAULT_WORK, key="wk_in")

    st.markdown('<p class="sec">\U0001f5a5 Executor</p>', unsafe_allow_html=True)
    profile = st.selectbox("Profile", ["standard", "slurm"])
    layout  = st.selectbox("Library layout", ["SE", "PE"])
    resume  = st.checkbox("Resume previous run", value=True)

    st.markdown('<p class="sec">\U0001f3af Platform</p>', unsafe_allow_html=True)
    platform = st.selectbox(
        "Sequencing platform",
        ["RNA-seq (whole transcriptome)", "TempO-Seq (targeted)"],
        help="RNA-seq: align to whole genome with STAR/HISAT2 + featureCounts.\n"
             "TempO-Seq: align to BioSpyder probe reference + probe-level counting."
    )
    is_temposeq = platform.startswith("TempO")
    temposeq_manifest_path = None
    if is_temposeq:
        st.info("🎯 TempO-Seq mode: aligns to probe reference, not whole genome. "
                "Upload BioSpyder manifest CSV below.")
        temposeq_manifest = st.file_uploader(
            "BioSpyder manifest CSV", type=["csv"], key="temposeq_manifest"
        )
        if temposeq_manifest:
            mp = Path(outdir) / "temposeq_manifest.csv"
            mp.parent.mkdir(parents=True, exist_ok=True)
            mp.write_bytes(temposeq_manifest.getvalue())
            temposeq_manifest_path = str(mp)
            st.success(f"✔ Manifest saved: {mp.name}")

    st.markdown('<p class="sec">\U0001f52c Downstream</p>', unsafe_allow_html=True)
    run_deg     = st.checkbox("DESeq2", value=True)
    run_dromics = st.checkbox("DRomics / BMD",    value=True)
    run_enrichment = st.checkbox(
        "Pathway Enrichment (GO/KEGG/Reactome/MSigDB)",
        value=False, key="run_enrichment",
        help="Over-representation analysis (ORA) on significant DESeq2 DEGs "
             "against GO, KEGG, Reactome and MSigDB. Runs only when DESeq2 "
             "is also enabled — configure databases and thresholds in "
             "the Parameters tab.",
    )

    st.markdown('<p class="sec">\U0001f527 System Check</p>', unsafe_allow_html=True)
    if st.button("\u25b6 Check Tools", use_container_width=True):
        st.cache_data.clear()
        st.session_state.tools = check_tools()
    if st.session_state.tools:
        for name, info in st.session_state.tools.items():
            if not info["ok"]:
                cls, icon = "tok-err", "\u2718"
            elif info.get("old"):
                cls, icon = "tok-warn", "\u26a0"
            else:
                cls, icon = "tok-ok", "\u2714"
            st.markdown(
                f'<span class="{cls}">{icon} {name}: {info["ver"][:48]}</span>',
                unsafe_allow_html=True,
            )
        if any(i.get("old") for i in st.session_state.tools.values()):
            st.caption(
                "\u26a0 Older than expected \u2014 usually fine, but worth noting if "
                "results look wrong. Re-run `bash setup.sh` to update."
            )
        r_ok, r_miss = check_r_packages()
        if r_ok:
            st.markdown('<span class="tok-ok">\u2714 R packages (12/12)</span>', unsafe_allow_html=True)
        else:
            st.markdown(
                f'<span class="tok-err">\u2718 R missing: {", ".join(r_miss)}</span>',
                unsafe_allow_html=True,
            )

    if running:
        st.divider()
        st.markdown(f'<span class="tok-ok">\u2699 PID: {_load_pid()}</span>', unsafe_allow_html=True)
        st.caption("Detached \u2014 safe to close browser")


# ═════════════════════════════════════════════════════════════════════════════
#  TABS
# ═════════════════════════════════════════════════════════════════════════════

tab_full, tab_analysis, tab_params, tab_results = st.tabs([
    "\U0001f680 Full Pipeline", "\U0001f52c DESeq2 / DRomics", "\u2699 Parameters", "\U0001f4ca Results",
])


# ─────────────────────────────────────────────────────────────────────────────
#  Shared: build Nextflow params dict
# ─────────────────────────────────────────────────────────────────────────────


def _build_params(
    mode: str,
    *,
    aligner: str = "star",
    fastq_source: str = "Download from SRA",
    fastq_dir_val=None,
    trimmed_dir_val=None,
    treatment: str = "Treatment",
    control: str = "Control",
    run_name: str = "",
    run_screen: bool = True,
    run_read_dist: bool = False,
    run_qualimap: bool = False,
    use_fc: bool = True,
    use_salmon: bool = False,
    use_pseudo: bool = False,
    use_strand: bool = True,
    use_picard: bool = False,
    use_cov_hk: bool = True,
    use_cov_full: bool = False,
    no_aligner: bool = False,
    phase: str = "full",
    count_matrix: str = None,
    exclude_samples: list = None,
    platform_temposeq: bool = False,
    temposeq_manifest_path: str = None,
) -> dict:
    """
    Build params dict for Nextflow -params-file.

    Every optional module is gated on its reference file existing on disk.
    This is the last line of defence: even if a checkbox is stale or wrong,
    no module is enabled without the file it needs, so a missing reference
    degrades to a skipped step instead of killing the run mid-flight.
    """
    is_phase1 = (phase == "preprocess")
    is_phase2 = (phase == "analysis")

    params = {
        "metadata":           st.session_state.meta_path or "",
        "layout":             layout,
        "outdir":             outdir,
        "aligner":            "none" if no_aligner else aligner.lower(),
        "star_index":         star_index,
        "hisat2_index":       hisat2_index,
        "salmon_index":       salmon_index,
        "gtf":                gtf,
        "bed":                bed,
        "housekeeping_bed":   hk_bed,
        "refflat":            refflat,
        "fastq_screen_conf":  screen_conf,
        "fastq_dir":          fastq_dir_val,
        "trimmed_dir":        trimmed_dir_val,
        "run_name":           run_name,
        "treatment":          treatment,
        "control":            control,
        # Phase 1: preprocess only
        "run_download":       (fastq_source == "Download from SRA") and not is_phase2,
        "run_fastp":          (fastq_source != "Local FASTQs (already trimmed)") and not is_phase2,
        "run_fastq_screen":   run_screen and _file_ok(screen_conf) and not is_phase2,
        "run_star":           (aligner.lower() == "star") and not is_phase2,
        "run_hisat2":         (aligner.lower() == "hisat2") and not is_phase2,
        "run_samtools_stats": (not no_aligner) and not is_phase2,
        "run_strandedness":   use_strand and _file_ok(bed) and not is_phase2 and not platform_temposeq,
        "run_coverage_hk":    use_cov_hk and _file_ok(hk_bed) and not is_phase2 and not platform_temposeq,
        "run_coverage_full":  use_cov_full and _file_ok(bed) and not is_phase2 and not platform_temposeq,
        "run_read_distribution": run_read_dist and (not no_aligner) and _file_ok(bed) and not is_phase2 and not platform_temposeq,
        "run_picard":         use_picard and _file_ok(refflat) and not is_phase2 and not platform_temposeq,
        "run_qualimap":       run_qualimap and (not no_aligner) and not is_phase2 and not platform_temposeq,
        "run_featurecounts":  use_fc and not is_phase2 and not platform_temposeq,
        "run_salmon":         use_salmon and not is_phase2 and not platform_temposeq,
        "run_salmon_pseudo":  use_pseudo and not is_phase2 and not platform_temposeq,
        "run_merge_counts":   not is_phase2,
        "run_multiqc":        not is_phase2,
        # Phase 2: analysis only (disabled during Phase 1)
        "run_deg":            run_deg and not is_phase1,
        "run_dromics":        run_dromics and not is_phase1,
        # Enrichment needs DESeq2's DEG output, so it's additionally gated on
        # run_deg here — the "last line of defence" pattern used throughout
        # this function, same as the reference-file gates above.
        "run_enrichment":     run_enrichment and run_deg and not is_phase1,
        "enrich_databases":   ",".join(
            db for db in ENRICHMENT_DBS if st.session_state.get(f"enrich_{db.lower()}")
        ),
        "enrich_padj":        st.session_state.enrich_padj,
        "enrich_qvalue":      st.session_state.enrich_qvalue,
        "fdr_strict":         st.session_state.fdr_strict,
        "fdr_relaxed":        st.session_state.fdr_relaxed,
        "log2fc_threshold":   st.session_state.log2fc,
        "read_threshold":     _effective_read_thresh(),
        "dr_fdr":             st.session_state.dr_fdr,
        "dr_criterion":       st.session_state.dr_criterion,
        "perform_bmd":        st.session_state.perform_bmd,
        "bmd_bootstrap":      st.session_state.bmd_bootstrap,
        "dr_select_method":   st.session_state.dr_select_method,
        "dr_transfo_method":  st.session_state.dr_transfo,
        "dr_bmd_z":           st.session_state.dr_bmd_z,
        "dr_bmd_x":           st.session_state.dr_bmd_x,
        "dr_niter":           st.session_state.dr_niter,
        "bmdu_bmdl_ratio":    st.session_state.bmdu_bmdl_ratio,
        "bmd_max_dose_filter": st.session_state.bmd_max_dose_filter,
        "bmd_extrap_factor":  st.session_state.bmd_extrap_factor,
        "bmd_extrap_filter":  st.session_state.bmd_extrap_filter,
        "pathway_min_coverage": st.session_state.pathway_min_coverage,
        "fold_change_min":    st.session_state.fold_change_min,
        "exclude_samples":    ",".join(exclude_samples or []),
        **_qc_cli_settings(),
        "qc_ref_counts":      _qc_reference_files(outdir)[0],
        "qc_ref_metadata":    _qc_reference_files(outdir)[1],
        # TempO-Seq platform
        "platform":           "temposeq" if platform_temposeq else "rnaseq",
        "temposeq_manifest":  temposeq_manifest_path or "",
    }

    # Direct / Phase 2: pass count matrix
    if count_matrix:
        params["count_matrix"] = count_matrix

    return params


def _launch_with_params(params_dict: dict, run_name: str, mode: str = "full", phase: str = "full"):
    """Write params JSON and launch Nextflow."""
    Path(outdir).mkdir(parents=True, exist_ok=True)
    params_file = Path(outdir) / "nextflow_params.json"
    params_file.write_text(json.dumps(params_dict, indent=2))

    # Keep the sample-QC decisions with the results, so a tPOD can be traced back to
    # the exact sample set and the thresholds that produced it
    if phase != "preprocess" and run_name:
        record = dict(st.session_state.get("_qc_exclusion_record") or {})
        record["exclude_samples"] = [x for x in str(params_dict.get("exclude_samples", "")).split(",") if x]
        record["written"] = datetime.now().isoformat(timespec="seconds")
        try:
            run_dir = Path(outdir) / "runs" / run_name
            run_dir.mkdir(parents=True, exist_ok=True)
            (run_dir / "sample_qc_exclusions.json").write_text(json.dumps(record, indent=2, default=str))
        except OSError:
            pass

    cmd = [
        "nextflow", "run", str(MAIN_NF),
        "-profile", profile,
        "-w", workdir,
        "-ansi-log", "false",
        "-params-file", str(params_file),
    ]
    if resume:
        cmd.append("-resume")

    pid = launch_pipeline(cmd, str(PIPELINE_DIR))
    _save_pid(pid)
    _start_time = datetime.now().isoformat()
    st.session_state._session_run_start = _start_time
    _save_state({
        "status":     "running",
        "start_time": _start_time,
        "pid":        pid,
        "mode":       mode,
        "phase":      phase,
        "run_name":   run_name,
    })
    # Track the active run in session state so other tabs can detect staleness
    st.session_state._current_run_id = f"{run_name}_{datetime.now().isoformat()}"


# ─────────────────────────────────────────────────────────────────────────────
#  Shared: status panel + log viewer
# ─────────────────────────────────────────────────────────────────────────────


def _show_status_panel(key_prefix: str):
    """Show status, progress bars, controls, and log."""
    cur_running = _is_running()  # re-check live, don't use stale global
    cur_state = _load_state()    # re-read from disk for latest
    status = "running" if cur_running else cur_state.get("status", "idle")

    # If process just finished, update state
    if cur_state.get("status") == "running" and not cur_running:
        final = detect_completion()
        status = final or "failed"
        cur_state["status"] = status
        _save_state(cur_state)
        _clear_pid()
        # Force a clean rerun so QC gate / inline results see the new output files.
        # This is safe because on the next pass, status is no longer "running",
        # so this block won't fire again.
        st.rerun()

    # For display: if not running, show idle (clean slate) unless just completed
    is_fresh_completion = False
    if status in ("completed", "failed", "stopped") and not cur_running:
        start_time = cur_state.get("start_time", "")
        if start_time:
            try:
                elapsed = datetime.now() - datetime.fromisoformat(start_time)
                # Show completion status for 10 minutes, then revert to idle
                is_fresh_completion = elapsed.total_seconds() < 600
            except Exception:
                pass

    display_status = status if (cur_running or is_fresh_completion) else "idle"
    lbl, css = STATUS_MAP.get(display_status, ("\u25cb  IDLE", "s-idle"))
    st.markdown(f'<p class="{css}">{lbl}</p>', unsafe_allow_html=True)

    if cur_running:
        elapsed_str = _elapsed(cur_state)
        if cur_state.get("run_name"):
            st.caption(f"Run: **{cur_state['run_name']}** \u00b7 Elapsed: {elapsed_str}")
        else:
            st.caption(f"Elapsed: {elapsed_str}")
        phase = cur_state.get("phase", "full")
        phase_badges = {
            "preprocess": ('<span class="phase-badge phase-1">PHASE 1 \u2014 PREPROCESSING</span>', "Alignment + QC + Counts"),
            "analysis":   ('<span class="phase-badge phase-2">PHASE 2 \u2014 ANALYSIS</span>', "DESeq2 / DRomics"),
            "qc_check":   ('<span class="phase-badge phase-qc">QC CHECK</span>', "PCA outlier detection"),
        }
        badge, desc = phase_badges.get(phase, ("", ""))
        if badge:
            st.markdown(f'{badge} &nbsp;<span style="color:#7a90a4;font-size:.78rem">{desc}</span>',
                        unsafe_allow_html=True)
    elif is_fresh_completion and cur_state.get("run_name"):
        elapsed_str = _elapsed(cur_state)
        st.caption(f"Run: **{cur_state['run_name']}** \u00b7 Duration: {elapsed_str}")
    elif not cur_running and status in ("completed", "failed") and cur_state.get("run_name"):
        # Stale result — show as subtle info
        with st.expander(f"Last run: {cur_state['run_name']}", expanded=False):
            elapsed_str = _elapsed(cur_state)
            st.caption(f"Status: {status} \u00b7 Duration: {elapsed_str}")
            if st.button("Clear old status", key=f"clear_status_{key_prefix}"):
                _save_state({"status": "idle"})
                st.rerun()

    # Progress bars
    prog = parse_progress()
    if prog:
        st.markdown('<p class="sec">\u26a1 Progress</p>', unsafe_allow_html=True)
        for proc, info in prog.items():
            pct = min(info["pct"], 100) / 100
            label = PROCESS_LABELS.get(proc, proc)
            st.progress(pct, text=f"{label} \u2014 {info['done']}/{info['total']}")

    # Controls
    st.markdown('<p class="sec">\U0001f3ae Controls</p>', unsafe_allow_html=True)
    c1, c2 = st.columns(2)
    with c1:
        if st.button("\u23f9 Stop", disabled=not cur_running, use_container_width=True, key=f"stop_{key_prefix}"):
            stop_pipeline()
            _save_state({**cur_state, "status": "stopped"})
            st.rerun()
    with c2:
        if st.button("\u21ba Reset", disabled=cur_running, use_container_width=True, key=f"reset_{key_prefix}"):
            _save_state({"status": "idle"})
            _clear_pid()
            # Clear all session state to prevent stale data from previous runs
            for k in list(st.session_state.keys()):
                if k not in ("tools", "_app_initialized"):  # keep tool check cache + init flag
                    del st.session_state[k]
            st.rerun()

    # Log — only show when running or freshly completed
    if cur_running or is_fresh_completion:
        with st.expander("\U0001f4dc Pipeline Log" + (" (live)" if cur_running else ""), expanded=cur_running):
            st.text_area("", value=log_tail(80), height=250, disabled=True,
                         key=f"log_{key_prefix}", label_visibility="collapsed")
            log_c1, log_c2 = st.columns([1, 3])
            if LOG_FILE.exists():
                log_c1.download_button(
                    "\u2b07 Full log", LOG_FILE.read_bytes(),
                    file_name="pipeline.log", key=f"dl_log_{key_prefix}",
                )

        if is_fresh_completion and status == "completed":
            _completed_phase = cur_state.get("phase", "")
            if _completed_phase == "qc_check":
                st.markdown(
                    '<div class="box-info">\u2714 QC check complete. '
                    'Review the outlier results below.</div>',
                    unsafe_allow_html=True)
            elif _completed_phase == "analysis":
                st.markdown(
                    '<div class="box-info">\u2714 Analysis complete. '
                    'Results are shown below.</div>',
                    unsafe_allow_html=True)
            else:
                st.markdown(
                    '<div class="box-info">\u2714 Pipeline finished successfully. '
                    'Check the <b>Results</b> tab or proceed to <b>Phase 2</b>.</div>',
                    unsafe_allow_html=True)
        elif is_fresh_completion and status == "failed":
            st.markdown(
                '<div class="box-err">\u2718 Pipeline failed. '
                'Check the log for errors. You can <b>Resume</b> after fixing the issue.</div>',
                unsafe_allow_html=True)

        if cur_running:
            refresh_sec = st.select_slider(
                "Auto-refresh interval",
                options=[2, 3, 5, 10, 30],
                value=5, key=f"refresh_{key_prefix}",
            )
            time.sleep(refresh_sec)
            st.rerun()


# ─────────────────────────────────────────────────────────────────────────────
#  Shared: validation
# ─────────────────────────────────────────────────────────────────────────────


def _validate_full(
    aligner, no_aligner, pseudo_only, use_fc, use_salmon, use_pseudo,
    use_strand, use_picard, run_qualimap, use_cov_hk, use_cov_full,
    run_read_dist, treatment, control,
    fastq_source, fastq_dir_val, trimmed_dir_val,
    is_temposeq=False, temposeq_manifest_path=None,
    run_screen=False,
    wants_strand=False, wants_cov_hk=False, wants_cov_full=False, wants_picard=False,
) -> tuple[list, list]:
    """Return (issues, warnings) for the full pipeline."""
    issues, warnings = [], []

    qc_needs_bam = (
        use_strand or use_picard or (run_qualimap and not no_aligner)
        or use_cov_hk or use_cov_full or (run_read_dist and not no_aligner)
    )

    if not MAIN_NF.exists():
        issues.append("main.nf not found")
    if fastq_source == "Download from SRA" and not st.session_state.accessions:
        issues.append("No SRR accessions loaded")
    if not st.session_state.meta_path:
        issues.append("No metadata uploaded")

    # Local reads: every metadata sample needs its FASTQ file(s) in the chosen folder
    local_dir = fastq_dir_val if fastq_source == "Local FASTQs (raw)" else (
        trimmed_dir_val if fastq_source == "Local FASTQs (already trimmed)" else None)
    meta_df = st.session_state.get("meta_df")
    if local_dir and Path(local_dir).is_dir() and meta_df is not None and len(meta_df.columns):
        trimmed = fastq_source == "Local FASTQs (already trimmed)"
        id_col, sids = _metadata_sample_ids(meta_df)
        missing = [sid for sid in sids if not _find_local_fastqs(local_dir, sid, layout, trimmed)]
        if missing:
            want = "<sample>_1 and _2 (or _R1/_R2)" if layout == "PE" else "<sample> or <sample>_1"
            issues.append(
                f"{len(missing)}/{len(sids)} samples (column '{id_col}') have no FASTQ in "
                f"{local_dir} — expected {want} .fastq.gz/.fq.gz. Missing: "
                + ", ".join(missing[:5]) + (" …" if len(missing) > 5 else ""))
        if layout == "SE" and sids and _find_local_fastqs(local_dir, sids[0], "PE", trimmed):
            issues.append("FASTQs look paired-end (_1/_2 files) — set Library layout to PE in the sidebar")
    if no_aligner and not use_pseudo:
        issues.append("No aligner \u2014 enable Salmon pseudomapping")

    # TempO-Seq: needs manifest, does NOT need genome index/GTF
    if is_temposeq:
        if not temposeq_manifest_path or not Path(temposeq_manifest_path).exists():
            issues.append("TempO-Seq mode requires a BioSpyder manifest CSV \u2014 upload in sidebar")
    else:
        if not _file_ok(gtf):
            issues.append(f"GTF not found: {gtf}")
        if not pseudo_only or qc_needs_bam:
            # Content check, not a directory check: an interrupted STAR build
            # leaves a directory behind that a bare is_dir() would accept.
            if aligner == "STAR" and not _file_ok(Path(star_index) / "SA"):
                issues.append(f"STAR index missing or incomplete: {star_index}")
            if aligner == "HISAT2" and not _file_ok(hisat2_index + ".1.ht2"):
                issues.append(f"HISAT2 index not found: {hisat2_index}")
            if aligner == "STAR" and 0 < SYSTEM_RAM_GB < 32:
                issues.append(f"STAR needs \u226532 GB RAM (you have {SYSTEM_RAM_GB:.0f} GB)")
    if use_salmon and not _file_ok(Path(salmon_index) / "info.json"):
        issues.append(f"Salmon index missing or incomplete: {salmon_index}")
    if use_pseudo and not _file_ok(Path(salmon_index) / "info.json"):
        issues.append(f"Salmon index missing or incomplete (pseudomapping): {salmon_index}")
    if treatment and control and treatment == control:
        issues.append("Treatment = Control")
    if fastq_source == "Local FASTQs (raw)" and fastq_dir_val and not Path(fastq_dir_val).is_dir():
        issues.append(f"FASTQ dir not found: {fastq_dir_val}")
    if fastq_source == "Local FASTQs (already trimmed)" and trimmed_dir_val and not Path(trimmed_dir_val).is_dir():
        issues.append(f"Trimmed FASTQ dir not found: {trimmed_dir_val}")

    # Free disk space: alignment writes trimmed reads, BAMs and STAR sort files for
    # many samples at once. A full disk truncates BAMs silently.
    _checked = set()
    for _label, _p in (("output", outdir), ("work", workdir)):
        _probe = Path(_p)
        while not _probe.exists() and _probe != _probe.parent:
            _probe = _probe.parent
        try:
            _dev = _probe.stat().st_dev
            if _dev in _checked:
                continue
            _checked.add(_dev)
            _free_gb = shutil.disk_usage(_probe).free / 1e9
        except OSError:
            continue
        if _free_gb < 20:
            issues.append(f"Only {_free_gb:.0f} GB free on the {_label} disk ({_probe}) "
                          "— free space before running (alignment needs ~100 GB+)")
        elif _free_gb < 100:
            warnings.append(f"{_free_gb:.0f} GB free on the {_label} disk ({_probe}) "
                            "— may be too little for alignment of many samples")

    # Optional-module references: absent means the module is skipped, not that
    # the run is invalid — so these are warnings, not issues.
    #
    # run_screen/run_read_dist are checkboxes that are force-disabled the
    # moment their reference file goes missing (see tab_full), so by the time
    # they reach here they can never be True with a missing file — checking
    # them again would be dead code. rna_metrics/coverage_mode are radios
    # (Streamlit can't disable a single option), so a selection can still
    # name an unavailable module; wants_* (the raw selection, before the
    # file-availability gate) is what lets that case be detected here.
    if not is_temposeq:
        if wants_strand and not use_strand:
            warnings.append(f"RefSeq BED not found \u2014 strandedness skipped: {bed}")
        if wants_cov_hk and not use_cov_hk:
            warnings.append(f"Housekeeping BED not found \u2014 coverage skipped: {hk_bed}")
        if wants_cov_full and not use_cov_full:
            warnings.append(f"RefSeq BED not found \u2014 full coverage skipped: {bed}")
        if wants_picard and not use_picard:
            warnings.append(f"refFlat not found \u2014 Picard RNA metrics skipped: {refflat}")

    if no_aligner:
        warnings.append("\u26a1 No-alignment mode \u2014 post-alignment QC disabled.")

    if is_temposeq:
        warnings.append("\U0001f3af TempO-Seq mode \u2014 aligning to probe reference. "
                        "Strandedness, gene body coverage, Picard, Qualimap, and featureCounts are skipped.")

    return issues, warnings


# ═════════════════════════════════════════════════════════════════════════════
#  TAB 1 — FULL PIPELINE (two-phase)
# ═════════════════════════════════════════════════════════════════════════════

with tab_full:
    L, R = st.columns([3, 2], gap="large")

    with L:
        # ── Input section ──
        st.markdown('<p class="sec">\U0001f4e5 SRA Accessions / Metadata</p>', unsafe_allow_html=True)
        method = st.radio(
            "Input method",
            ["Paste accessions", "Upload metadata (csv/xlsx)"],
            horizontal=True, label_visibility="collapsed",
        )

        if method == "Paste accessions":
            raw = st.text_area("", height=120, placeholder="SRR29684827\nSRR29684828\n...")
            if raw.strip():
                valid = [a.strip() for a in raw.splitlines()
                         if a.strip() and re.match(r"^[SED]RR\d+$", a.strip())]
                invalid = [a.strip() for a in raw.splitlines()
                           if a.strip() and not re.match(r"^[SED]RR\d+$", a.strip())]
                st.session_state.accessions = valid
                if invalid:
                    st.warning(f"Ignored: {', '.join(invalid)}")
                if valid and not st.session_state.meta_path:
                    Path(outdir).mkdir(parents=True, exist_ok=True)
                    mp = Path(outdir) / "metadata_input.csv"
                    stub = pd.DataFrame({
                        "Sample_Name": valid,
                        "Treatment":   ["Treatment"] * len(valid),
                        "Dose":        [1.0] * len(valid),
                        "Batch":       [1] * len(valid),
                        "Type":        ["treatment"] * len(valid),
                    })
                    stub.to_csv(mp, index=False)
                    st.session_state.meta_path = str(mp)
                    st.info("Stub metadata created \u2014 upload a proper metadata file before running.")
        else:
            mf = st.file_uploader("Upload metadata", type=["xlsx", "xls", "csv", "tsv", "txt"], key="meta_full")
            if mf:
                try:
                    df = _read_metadata_upload(mf)
                    srr_col = None
                    for c in df.columns:
                        if df[c].astype(str).str.match(r"^[SED]RR\d+$").any():
                            srr_col = c
                            break
                    st.session_state.accessions = (
                        df[srr_col].dropna().astype(str).str.strip().tolist() if srr_col else [])
                    Path(outdir).mkdir(parents=True, exist_ok=True)
                    # Save as-is — column mapping happens in DESeq2/DRomics tab
                    if mf.name.endswith(".csv"):
                        mp = Path(outdir) / "metadata_input.csv"
                        df.to_csv(str(mp), index=False)
                    else:
                        mp = Path(outdir) / "metadata_input.xlsx"
                        mf.seek(0)
                        mp.write_bytes(mf.read())
                    st.session_state.meta_path = str(mp)
                    st.session_state.meta_df = df
                    if srr_col:
                        st.success(f"\u2714 {len(df)} rows, {len(st.session_state.accessions)} SRR IDs found")
                    else:
                        _id_col, _sids = _metadata_sample_ids(df)
                        st.success(
                            f"\u2714 {len(df)} rows \u2014 {len(_sids)} sample IDs from column "
                            f"'{_id_col}' (e.g. {', '.join(_sids[:3])}). Select a local FASTQ "
                            "source below; files are matched by these IDs.")
                    with st.expander("Preview"):
                        st.dataframe(df.head(10), use_container_width=True, hide_index=True)
                except Exception as e:
                    st.error(f"Error: {e}")

        if st.session_state.accessions:
            n = len(st.session_state.accessions)
            tags = "".join(f'<span class="tok">{a}</span>' for a in st.session_state.accessions[:20])
            if n > 20:
                tags += f'<span class="tok">+{n - 20} more</span>'
            st.markdown(tags, unsafe_allow_html=True)

        # ── FASTQ source ──
        st.markdown('<p class="sec">\U0001f4c1 FASTQ Source</p>', unsafe_allow_html=True)
        fastq_source = st.radio(
            "Where are your reads?",
            ["Download from SRA", "Local FASTQs (raw)", "Local FASTQs (already trimmed)"],
            horizontal=True, key="fastq_source",
        )
        fastq_dir_val = trimmed_dir_val = None
        if fastq_source == "Local FASTQs (raw)":
            fastq_dir_val = st.text_input(
                "Path to raw FASTQ directory",
                value=str(Path(outdir) / "data"), key="fastq_dir_input",
            )
        elif fastq_source == "Local FASTQs (already trimmed)":
            trimmed_dir_val = st.text_input(
                "Path to trimmed FASTQ directory",
                value=str(Path(outdir) / "trimmed"), key="trimmed_dir_input",
            )

        # ── Tool choices ──
        st.markdown('<p class="sec">\U0001f527 Pipeline Tool Choices</p>', unsafe_allow_html=True)
        al1, al2 = st.columns([2, 3])
        with al1:
            default_idx = 1 if RECOMMENDED_ALIGNER == "hisat2" else 0
            aligner = st.radio(
                "Aligner", ["STAR", "HISAT2", "None (pseudo only)"],
                index=default_idx, horizontal=True, key="aligner_choice",
            )
        with al2:
            if aligner == "STAR" and 0 < SYSTEM_RAM_GB < 32:
                st.markdown(
                    f'<div class="box-warn">\u26a0 Low RAM: {SYSTEM_RAM_GB:.0f} GB \u2014 '
                    "STAR needs ~32 GB. <b>HISAT2 recommended.</b></div>",
                    unsafe_allow_html=True,
                )

        tc1, tc2 = st.columns(2)
        with tc1:
            quant_tool = st.radio(
                "Quantification",
                ["featureCounts", "Salmon (aligned)", "Salmon pseudomap", "Both (fC + pseudo)"],
                horizontal=True, key="quant_tool",
            )
        with tc2:
            coverage_mode = st.radio(
                "Coverage",
                ["Housekeeping genes", "Full genome", "Both", "None"],
                horizontal=True, key="coverage_mode",
            )
            # st.radio can't disable individual options, so — unlike the
            # checkboxes below — a selection here can still name an
            # unavailable module. Surface that immediately, at the point of
            # selection, the same way the checkboxes do.
            _cov_missing = []
            if coverage_mode in ("Housekeeping genes", "Both") and not _file_ok(hk_bed):
                _cov_missing.append("housekeeping BED")
            if coverage_mode in ("Full genome", "Both") and not _file_ok(bed):
                _cov_missing.append("RefSeq BED")
            if _cov_missing:
                st.caption(f"⚠ {', '.join(_cov_missing)} missing — coverage will be skipped")

        tc3, tc4 = st.columns(2)
        with tc3:
            rna_metrics = st.radio(
                "RNA metrics",
                ["RSeQC (strandedness)", "Picard", "Both", "None"],
                horizontal=True, key="rna_metrics",
            )
            _rna_missing = []
            if rna_metrics in ("RSeQC (strandedness)", "Both") and not _file_ok(bed):
                _rna_missing.append("RefSeq BED")
            if rna_metrics in ("Picard", "Both") and not _file_ok(refflat):
                _rna_missing.append("refFlat")
            if _rna_missing:
                st.caption(f"⚠ {', '.join(_rna_missing)} missing — that metric will be skipped")
        with tc4:
            # A module with no reference file must not be offered as enabled.
            # _force_off is required because Streamlit ignores `value=` once a
            # widget key already exists in session_state.
            _screen_ok = _file_ok(screen_conf)
            if not _screen_ok:
                _force_off("run_screen")
            run_screen = st.checkbox(
                "FastQ Screen",
                value=_screen_ok,
                disabled=not _screen_ok,
                key="run_screen",
                help=None if _screen_ok else
                     "Genome config not found. Re-run setup.sh to download "
                     "the FastQ Screen genomes.",
            ) and _screen_ok
            if not _screen_ok:
                st.caption("\u26a0 conf missing \u2014 module unavailable")

            _bed_ok = _file_ok(bed)
            if not _bed_ok:
                _force_off("run_read_dist")
            run_read_dist = st.checkbox(
                "Read distribution",
                value=False,
                disabled=not _bed_ok,
                key="run_read_dist",
                help=None if _bed_ok else "RefSeq BED not found. Re-run setup.sh.",
            ) and _bed_ok

            run_qualimap  = st.checkbox("Qualimap", value=False, key="run_qualimap")

        # ── Comparison ──
        if run_deg or run_dromics:
            st.markdown('<p class="sec">\U0001f52c Comparison</p>', unsafe_allow_html=True)
            c1, c2 = st.columns(2)
            chems = st.session_state.chemicals
            with c1:
                treatment = (st.selectbox("Treatment", chems, key="treat_full") if chems
                             else st.text_input("Treatment", value="Bisphenol A", key="treat_full_txt"))
            with c2:
                control = (st.selectbox("Control", chems, index=min(1, len(chems) - 1), key="ctrl_full") if chems
                           else st.text_input("Control", value="Control", key="ctrl_full_txt"))
        else:
            treatment = "Treatment"
            control   = "Control"

        st.markdown('<p class="sec">\U0001f3f7 Run Name</p>', unsafe_allow_html=True)
        run_name_full = st.text_input("Run name", value=_make_run_name(treatment, control), key="run_name_full")

    # ── Derived flags ──
    # Each optional module is additionally gated on its reference file, so a
    # missing file disables the module everywhere rather than only in the params.
    no_aligner   = aligner == "None (pseudo only)"
    use_fc       = quant_tool in ("featureCounts", "Both (fC + pseudo)") and not no_aligner
    use_salmon   = quant_tool == "Salmon (aligned)" and not no_aligner
    use_pseudo   = quant_tool in ("Salmon pseudomap", "Both (fC + pseudo)") or no_aligner
    # "wants_*": the raw selection, independent of reference-file availability.
    # Kept separate from use_* so _validate_full can tell "selected but
    # unavailable" (worth a warning) apart from "never selected" (nothing to say).
    wants_cov_hk   = coverage_mode in ("Housekeeping genes", "Both") and not no_aligner
    wants_cov_full = coverage_mode in ("Full genome", "Both") and not no_aligner
    wants_strand   = rna_metrics in ("RSeQC (strandedness)", "Both") and not no_aligner
    wants_picard   = rna_metrics in ("Picard", "Both") and not no_aligner
    use_cov_hk   = wants_cov_hk and _file_ok(hk_bed)
    use_cov_full = wants_cov_full and _file_ok(bed)
    use_strand   = wants_strand and _file_ok(bed)
    use_picard   = wants_picard and _file_ok(refflat)
    pseudo_only  = no_aligner or (quant_tool == "Salmon pseudomap" and not use_fc and not use_salmon)

    with R:
        st.markdown('<p class="sec">\U0001f4e1 Status</p>', unsafe_allow_html=True)
        _show_status_panel("full")

        # ── Validation ──
        st.markdown('<p class="sec">\u2705 Validation</p>', unsafe_allow_html=True)
        issues, warnings = _validate_full(
            aligner, no_aligner, pseudo_only, use_fc, use_salmon, use_pseudo,
            use_strand, use_picard, run_qualimap, use_cov_hk, use_cov_full,
            run_read_dist, treatment, control, fastq_source, fastq_dir_val, trimmed_dir_val,
            is_temposeq=is_temposeq, temposeq_manifest_path=temposeq_manifest_path,
            run_screen=run_screen,
            wants_strand=wants_strand, wants_cov_hk=wants_cov_hk,
            wants_cov_full=wants_cov_full, wants_picard=wants_picard,
        )
        if not issues:
            st.markdown('<div class="box-info">\u2714 All checks passed</div>', unsafe_allow_html=True)
        for i in issues:
            st.markdown(f'<div class="box-warn">\u26a0 {i}</div>', unsafe_allow_html=True)
        for w in warnings:
            st.markdown(f'<div class="box-info">\u2139 {w}</div>', unsafe_allow_html=True)

        # ── Phase 1 Launch Button ──
        st.markdown("---")
        if st.button(
            "\U0001f680 Phase 1: Preprocess (align + QC + counts)",
            disabled=(bool(issues) or running),
            use_container_width=True,
            type="primary",
            key="launch_phase1",
        ):
            Path(outdir).mkdir(parents=True, exist_ok=True)
            acc_file = Path(outdir) / "accessions.txt"
            acc_file.write_text("\n".join(st.session_state.accessions) + "\n")

            params = _build_params(
                "full",
                aligner=aligner, fastq_source=fastq_source,
                fastq_dir_val=fastq_dir_val, trimmed_dir_val=trimmed_dir_val,
                treatment=treatment, control=control, run_name=run_name_full,
                run_screen=run_screen, run_read_dist=run_read_dist,
                run_qualimap=run_qualimap, use_fc=use_fc, use_salmon=use_salmon,
                use_pseudo=use_pseudo, use_strand=use_strand, use_picard=use_picard,
                use_cov_hk=use_cov_hk, use_cov_full=use_cov_full,
                no_aligner=no_aligner, phase="preprocess",
                platform_temposeq=is_temposeq,
                temposeq_manifest_path=temposeq_manifest_path,
            )
            _launch_with_params(params, run_name_full, mode="full", phase="preprocess")
            st.success("\u2714 Phase 1 launched \u2014 preprocessing only (no DESeq2/DRomics yet)")
            time.sleep(1)
            st.rerun()

    # ═══════════════════════════════════════════════════════════════════════
    #  QC REVIEW GATE — full width, between Phase 1 and Phase 2
    # ═══════════════════════════════════════════════════════════════════════

    current_phase  = state.get("phase", "")
    current_status = "running" if running else state.get("status", "idle")

    # Detect count matrix. Several can coexist in counts/ (featureCounts, Salmon,
    # TempO-Seq, or left over from an older study in the same outdir), so take the
    # one written most recently — that is the one the last Phase 1 run produced.
    _count_candidates = [
        c for c in (
            Path(outdir) / "counts" / "gene_count_matrix.csv",
            Path(outdir) / "counts" / "gene_counts.csv",
            Path(outdir) / "counts" / "salmon_pseudo_gene_counts.csv",
            Path(outdir) / "counts" / "salmon_counts_matrix.csv",
        ) if c.exists()
    ]
    _count_matrix_path = (max(_count_candidates, key=lambda c: c.stat().st_mtime)
                          if _count_candidates else None)

    phase1_done = (
        current_status in ("completed", "review")
        and current_phase == "preprocess"
        # only a preprocessing run started in this session — not one left on disk
        and state.get("start_time") == st.session_state.get("_session_run_start")
    )
    phase1_outputs_exist = _count_matrix_path is not None

    # Also detect metadata from Phase 1 output
    _phase1_metadata = Path(outdir) / "metadata" / "metadata.csv"
    if not _phase1_metadata.exists():
        _phase1_metadata = None

    # Show QC review only when Phase 1 actually completed in this session,
    # OR if user explicitly opted in by clicking "Show QC from previous run"
    _show_qc_gate = phase1_done  # strict: only current pipeline run

    if not _show_qc_gate and phase1_outputs_exist and not running:
        # Previous outputs exist but pipeline wasn't just run — offer to load
        if st.button("\U0001f50d Load QC from previous preprocessing run",
                     key="load_prev_qc", use_container_width=False):
            st.session_state._show_prev_qc = True
            st.rerun()
        if st.session_state.get("_show_prev_qc"):
            _show_qc_gate = True

    if _show_qc_gate and not running:
        st.markdown("---")
        st.markdown("### \U0001f50d QC Review \u2014 Review samples before analysis")
        st.info(
            "Preprocessing complete. Review the QC results below and choose which samples "
            "to **exclude**. Then click **Phase 2** to run DESeq2 / DRomics with your choices."
        )

        # Load outlier flags
        outlier_flags = load_outlier_flags(outdir)

        # Collect all sample names — try alignment QC first, then count matrix columns
        all_samples = []
        for s in outlier_flags.get("alignment", {}).get("samples", []):
            name = s.get("sample", "")
            if name and name not in all_samples:
                all_samples.append(name)

        if not all_samples and _count_matrix_path:
            try:
                # Auto-detect separator
                first_line = _count_matrix_path.read_text().split("\n", 1)[0]
                sep = "\t" if "\t" in first_line else ","
                df_cm = pd.read_csv(_count_matrix_path, nrows=0, sep=sep)
                all_samples = [
                    c for c in df_cm.columns
                    if c.lower() not in ("gene_id", "geneid", "transcript_id")
                ]
            except Exception:
                pass

        if all_samples:
            exclude_list = _show_qc_review(outlier_flags, all_samples, key_prefix="full", run_name=run_name_full,
                                           epa=get_epa_qc("full"))
            if exclude_list:
                st.warning(f"Will exclude: **{', '.join(exclude_list)}**")
        else:
            exclude_list = []
            st.caption("No per-sample QC data available \u2014 proceeding with all samples.")

        # MultiQC download
        mqc_report = Path(outdir) / "multiqc" / "multiqc_report.html"
        col_mqc, col_cm, _ = st.columns([1, 1, 2])
        if mqc_report.exists():
            col_mqc.download_button(
                "\u2b07 MultiQC Report", mqc_report.read_bytes(),
                file_name="multiqc_report.html", mime="text/html",
                key="dl_mqc_gate",
            )
        if _count_matrix_path:
            col_cm.download_button(
                "\u2b07 Count Matrix", _count_matrix_path.read_bytes(),
                file_name=_count_matrix_path.name, mime="text/csv",
                key="dl_cm_gate",
            )

        st.markdown("---")

        # ── Transfer to Analysis tab instead of launching Phase 2 here ──
        phase2_issues = []
        if not _count_matrix_path:
            phase2_issues.append(
                "Count matrix not found \u2014 Phase 1 may not have completed successfully."
            )
        meta_for_phase2 = str(_phase1_metadata) if _phase1_metadata else st.session_state.meta_path
        if not meta_for_phase2:
            phase2_issues.append("No metadata file found")

        for i2 in phase2_issues:
            st.markdown(f'<div class="box-warn">\u26a0 {i2}</div>', unsafe_allow_html=True)

        if st.button(
            "\u27a1 Continue to Analysis (DESeq2 / DRomics)",
            disabled=(bool(phase2_issues) or running),
            use_container_width=True,
            type="primary",
            key="transfer_to_analysis",
        ):
            # Auto-populate the analysis tab with Phase 1 outputs
            st.session_state.count_matrix_path = str(_count_matrix_path)
            st.session_state.meta_path = meta_for_phase2
            st.session_state.exclude_samples = exclude_list
            # Step 1 in the analysis tab rebuilds the exclusion list; keep the Phase 1
            # review decisions (including manual ticks) so they are pre-ticked again there
            st.session_state._phase1_exclusions = list(exclude_list)
            # Clear stale QC state from any previous analysis run
            st.session_state._analysis_qc_run_id = None
            st.session_state._qc_valid = False
            st.session_state._qc_exclusions_set_for = ""
            # Load metadata for chemical selection
            try:
                _meta_df = pd.read_csv(meta_for_phase2)
                st.session_state.meta_df = _meta_df
                if "Treatment" in _meta_df.columns:
                    st.session_state.chemicals = sorted(_meta_df["Treatment"].unique().tolist())
            except Exception:
                pass
            st.session_state._phase1_transferred = True
            st.success(
                "\u2714 Count matrix and metadata transferred to **DESeq2 / DRomics** tab. "
                "Switch to that tab to run Layer 2 QC and analysis."
            )


# ═════════════════════════════════════════════════════════════════════════════
#  TAB 2 — DESeq2 / DRomics ANALYSIS
#  Three-step flow: (1) Load data → (2) QC check + review → (3) Run analysis
#  Supports both uploaded count matrices AND Phase 1 transfers.
#  User can run DESeq2 only, DRomics only, or both independently.
# ═════════════════════════════════════════════════════════════════════════════

with tab_analysis:
    # Show transfer notice if coming from Phase 1
    if st.session_state.get("_phase1_transferred"):
        st.success(
            "\u2714 **Data loaded from Full Pipeline.** Count matrix and metadata from Phase 1 "
            "are ready below. Run QC check, review outliers, then launch analysis."
        )

    st.info(
        "\U0001f52c **DESeq2 / DRomics Analysis** \u2014 "
        "Provide a count matrix (uploaded or from Phase 1). "
        "Step 1: QC check \u2192 Step 2: Review & exclude \u2192 Step 3: Run DESeq2 and/or DRomics."
    )

    dL, dR = st.columns([3, 2], gap="large")

    with dL:
        st.markdown('<p class="sec">\U0001f4ca Count Matrix</p>', unsafe_allow_html=True)

        # Show current source if already loaded
        if st.session_state.count_matrix_path:
            _src = "Phase 1 pipeline" if st.session_state.get("_phase1_transferred") else "uploaded file"
            st.markdown(
                f'<div class="box-info">\u2714 Count matrix loaded from {_src}: '
                f'<code>{Path(st.session_state.count_matrix_path).name}</code></div>',
                unsafe_allow_html=True)
            if st.button("\u21ba Load different count matrix", key="reset_counts"):
                st.session_state.count_matrix_path = None
                st.session_state.count_matrix_df = None
                st.session_state._phase1_transferred = False
                # Clear stale QC state so old results don't appear for new data
                st.session_state._analysis_qc_run_id = None
                st.session_state._qc_valid = False
                st.session_state.exclude_samples = []
                st.session_state._qc_exclusions_set_for = ""
                st.rerun()
        else:
            st.caption("Accepts: featureCounts output, gene_count_matrix.csv, .tsv, .xlsx")
            count_file = st.file_uploader(
                "Upload count matrix",
                type=["out", "csv", "tsv", "txt", "xlsx", "xls"],
                label_visibility="collapsed", key="count_upload",
            )

            if count_file:
                try:
                    fname = count_file.name
                    if fname.endswith((".xlsx", ".xls")):
                        df_counts = pd.read_excel(count_file)
                    elif fname.endswith((".out", ".tsv")):
                        raw_text = count_file.read().decode(errors="replace")
                        count_file.seek(0)
                        lines = raw_text.splitlines()
                        skip = sum(1 for l in lines if l.startswith("#"))
                        from io import StringIO
                        df_counts = pd.read_csv(StringIO("\n".join(lines[skip:])), sep="\t")
                    elif fname.endswith(".csv"):
                        df_counts = pd.read_csv(count_file)
                    else:
                        raw_text = count_file.read().decode(errors="replace")
                        count_file.seek(0)
                        from io import StringIO
                        sep = "\t" if "\t" in raw_text[:500] else ","
                        df_counts = pd.read_csv(StringIO(raw_text), sep=sep, comment="#")

                    st.session_state.count_matrix_df = df_counts
                    Path(outdir).mkdir(parents=True, exist_ok=True)
                    saved_path = Path(outdir) / "uploaded_counts.csv"
                    df_counts.to_csv(saved_path, index=False)
                    st.session_state.count_matrix_path = str(saved_path)
                    # New data: any run folder from before is no longer "ours"
                    _upload_id = (count_file.name, count_file.size)
                    if st.session_state.get("_last_count_upload") != _upload_id:
                        st.session_state["_last_count_upload"] = _upload_id
                        st.session_state.pop("_fresh_run_analysis", None)
                    st.success(f"\u2714 {df_counts.shape[0]} genes \u00d7 {df_counts.shape[1]} columns")
                    with st.expander("Preview"):
                        st.dataframe(df_counts.head(20), use_container_width=True, hide_index=True)
                except Exception as e:
                    st.error(f"Error: {e}")

        st.markdown('<p class="sec">\U0001f4cb Metadata</p>', unsafe_allow_html=True)
        if st.session_state.meta_path and st.session_state.meta_df is not None:
            _meta_mapped = bool(st.session_state.chemicals) and all(
                c in st.session_state.meta_df.columns for c in ("Sample_Name", "Treatment", "Dose"))
            st.markdown(
                f'<div class="box-info">\u2714 Metadata loaded: '
                f'{len(st.session_state.meta_df)} samples'
                f'{" (columns mapped)" if _meta_mapped else " — map columns below"}</div>',
                unsafe_allow_html=True)

            # If metadata loaded but not yet mapped (e.g. from Full Pipeline), show mapper
            if not _meta_mapped:
                st.markdown("**Map your metadata columns before selecting treatment/control:**")
                col_map = _show_column_mapper(st.session_state.meta_df, key_prefix="colmap_remap")
                req_mapped = ["Sample_Name", "Treatment", "Dose"]
                missing = [r for r in req_mapped if r not in col_map]
                if missing:
                    st.warning(f"Please map required columns: {', '.join(missing)}")
                elif st.button("\u2714 Apply mapping", key="apply_colmap_remap"):
                    df_mapped = _apply_column_mapping(st.session_state.meta_df, col_map)
                    Path(outdir).mkdir(parents=True, exist_ok=True)
                    mp = Path(outdir) / "analysis_metadata.csv"
                    df_mapped.to_csv(mp, index=False)
                    st.session_state.meta_df = df_mapped
                    st.session_state.meta_path = str(mp)
                    st.session_state.col_map = col_map
                    st.session_state.chemicals = sorted(df_mapped["Treatment"].unique().tolist())
                    st.success(f"\u2714 Mapped! {df_mapped['Treatment'].nunique()} treatments found")
                    st.rerun()

            if st.button("\u21ba Load different metadata", key="reset_meta_analysis"):
                st.session_state.meta_path = None
                st.session_state.meta_df = None
                st.session_state.chemicals = []
                st.session_state.col_map = {}
                # Clear stale QC — new metadata means old QC is invalid
                st.session_state._analysis_qc_run_id = None
                st.session_state._qc_valid = False
                st.session_state.exclude_samples = []
                st.session_state._qc_exclusions_set_for = ""
                st.rerun()
        else:
            st.caption("Upload your metadata file — you'll map columns in the next step")
            meta_upload = st.file_uploader(
                "Metadata CSV or XLSX",
                type=["csv", "tsv", "txt", "xlsx", "xls"], label_visibility="collapsed", key="meta_analysis",
            )

            if meta_upload:
                try:
                    df_m_raw = _read_metadata_upload(meta_upload)
                    st.session_state._meta_raw = df_m_raw

                    with st.expander("Raw preview", expanded=False):
                        st.dataframe(df_m_raw.head(10), use_container_width=True, hide_index=True)

                    # Column mapping UI
                    col_map = _show_column_mapper(df_m_raw, key_prefix="colmap_analysis")

                    # Validate required columns are mapped
                    req_mapped = ["Sample_Name", "Treatment", "Dose"]
                    missing = [r for r in req_mapped if r not in col_map]

                    if missing:
                        st.warning(f"Please map required columns: {', '.join(missing)}")
                    else:
                        if st.button("\u2714 Apply mapping & load", key="apply_colmap_analysis"):
                            df_m = _apply_column_mapping(df_m_raw, col_map)
                            Path(outdir).mkdir(parents=True, exist_ok=True)
                            mp = Path(outdir) / "analysis_metadata.csv"
                            df_m.to_csv(mp, index=False)
                            st.session_state.meta_df = df_m
                            st.session_state.meta_path = str(mp)
                            st.session_state.col_map = col_map
                            st.session_state.chemicals = sorted(df_m["Treatment"].unique().tolist())
                            st.success(f"\u2714 {len(df_m)} samples | {df_m['Treatment'].nunique()} treatments")
                            st.rerun()
                except Exception as e:
                    st.error(f"Error: {e}")

        # ── Comparison settings ──
        st.markdown('<p class="sec">\U0001f52c Comparison</p>', unsafe_allow_html=True)
        dc1, dc2 = st.columns(2)
        chems_a = st.session_state.chemicals

        # Auto-populate chemicals from metadata if empty but metadata is loaded
        if not chems_a and st.session_state.meta_df is not None and "Treatment" in st.session_state.meta_df.columns:
            chems_a = sorted(st.session_state.meta_df["Treatment"].unique().tolist())
            st.session_state.chemicals = chems_a

        # Detect if chemicals changed and reset stale selectbox values
        if chems_a:
            # If the currently selected treatment isn't in the new chemicals list, reset
            if st.session_state.get("treat_analysis") and \
               st.session_state.get("treat_analysis") not in chems_a:
                del st.session_state["treat_analysis"]
            if st.session_state.get("ctrl_analysis") and \
               st.session_state.get("ctrl_analysis") not in chems_a:
                del st.session_state["ctrl_analysis"]

        with dc1:
            if chems_a:
                treatment_a = st.selectbox("Treatment", chems_a, key="treat_analysis")
            else:
                treatment_a = st.text_input("Treatment", value="Bisphenol A", key="treat_analysis_txt")
        with dc2:
            if chems_a:
                # Default to second item (often "Control") if available
                ctrl_idx = min(1, len(chems_a) - 1)
                control_a = st.selectbox("Control", chems_a, index=ctrl_idx, key="ctrl_analysis")
            else:
                control_a = st.text_input("Control", value="Control", key="ctrl_analysis_txt")

        # ── Analysis selection — user chooses which to run ──
        st.markdown('<p class="sec">\U0001f527 Analysis Selection</p>', unsafe_allow_html=True)
        ac1, ac2, ac3 = st.columns(3)
        with ac1:
            run_deseq2_here = st.checkbox("Run DESeq2", value=run_deg, key="run_deseq2_analysis")
        with ac2:
            run_dromics_here = st.checkbox("Run DRomics / BMD", value=run_dromics, key="run_dromics_analysis")
        with ac3:
            # Enrichment runs on DESeq2's DEG output, so it can't be selected
            # without DESeq2 also being selected — same disable+force-off
            # pattern used for the reference-gated checkboxes in tab_full.
            if not run_deseq2_here:
                _force_off("run_enrichment_analysis")
            run_enrichment_here = st.checkbox(
                "Run Pathway Enrichment", value=run_enrichment,
                disabled=not run_deseq2_here, key="run_enrichment_analysis",
                help=None if run_deseq2_here else
                     "Requires DESeq2 — enrichment runs on its DEG output.",
            ) and run_deseq2_here

        st.markdown('<p class="sec">\U0001f3f7 Run Name</p>', unsafe_allow_html=True)
        run_name_analysis = _make_run_name(treatment_a, control_a)
        _run_suffix = st.text_input(
            "Run name suffix (optional)", key="run_suffix_analysis",
            placeholder="e.g. Exp2",
            help="Keeps separate result folders for the same comparison "
                 "(e.g. different experiments or settings).",
        )
        _run_suffix = re.sub(r"[^A-Za-z0-9]+", "_", _run_suffix.strip()).strip("_")
        if _run_suffix:
            run_name_analysis = f"{run_name_analysis}_{_run_suffix}"
        st.code(run_name_analysis, language=None)

        # Guard against silently overwriting (and mixing with) an earlier run.
        # A run whose QC was started in this session is "ours" and not warned on.
        _run_dir_a = Path(outdir) / "runs" / run_name_analysis
        _old_results = _existing_run_results(_run_dir_a)
        _run_is_fresh = st.session_state.get("_fresh_run_analysis") == run_name_analysis
        overwrite_ok_a = True
        if _old_results and not _run_is_fresh:
            _mtime = max(p.stat().st_mtime for p in _old_results)
            st.warning(
                f"A run named **{run_name_analysis}** already exists "
                f"(last modified {datetime.fromtimestamp(_mtime):%Y-%m-%d %H:%M}). "
                "Running again deletes its previous results. "
                "Add a suffix above to keep both."
            )
            overwrite_ok_a = st.checkbox(
                "Overwrite existing results", key=f"overwrite_{run_name_analysis}")

    with dR:
        st.markdown('<p class="sec">\U0001f4e1 Status</p>', unsafe_allow_html=True)
        _show_status_panel("analysis")

        st.markdown('<p class="sec">\u2705 Validation</p>', unsafe_allow_html=True)
        a_issues = []
        if not MAIN_NF.exists():
            a_issues.append("main.nf not found")
        if not st.session_state.count_matrix_path:
            a_issues.append("No count matrix loaded")
        if not st.session_state.meta_path:
            a_issues.append("No metadata loaded")
        if not run_deseq2_here and not run_dromics_here:
            a_issues.append("Select at least one analysis (DESeq2 or DRomics)")
        if treatment_a and control_a and treatment_a == control_a:
            a_issues.append("Treatment = Control")
        if not overwrite_ok_a:
            a_issues.append("Run folder already has results — add a suffix or tick 'Overwrite'")

        if not a_issues:
            st.markdown('<div class="box-info">\u2714 Ready</div>', unsafe_allow_html=True)
        for i in a_issues:
            st.markdown(f'<div class="box-warn">\u26a0 {i}</div>', unsafe_allow_html=True)

        # ── Step 1: QC Check (Layer 2 — PCA) ──
        st.markdown("---")
        if st.button(
            "\U0001f50d Step 1: Run QC Check (PCA outlier detection)",
            disabled=(bool(a_issues) or running),
            use_container_width=True, type="primary",
            key="analysis_qc",
        ):
            # Start from a clean run folder so old and new results never mix
            if not _run_is_fresh:
                _clear_run_results(_run_dir_a)
            st.session_state["_fresh_run_analysis"] = run_name_analysis
            # Subset count matrix and metadata to selected treatment/control
            sub_counts, sub_meta, n_sub = _subset_for_comparison(
                st.session_state.count_matrix_path,
                st.session_state.meta_df,
                treatment_a, control_a,
                outdir, run_name_analysis,
            )
            if not sub_counts or n_sub == 0:
                st.error("Could not subset data for the selected comparison. "
                         "Check that metadata Sample_Name values match count matrix column names.")
            else:
                # Run QC SYNCHRONOUSLY — this is a single Rscript call (seconds, not hours).
                # Running it synchronously means results appear immediately after completion
                # without any async polling / tab-switching nonsense.
                _qc_outdir = Path(outdir) / "runs" / run_name_analysis / "qc_results"
                _qc_outdir.mkdir(parents=True, exist_ok=True)

                _qc_cmd = [
                    "Rscript", str(PIPELINE_DIR / "scripts" / "run_qc_check.R"),
                    "--counts",    sub_counts,
                    "--metadata",  sub_meta,
                    "--treatment", treatment_a,
                    "--control",   control_a,
                    "--outdir",    str(_qc_outdir),
                    "--read_thresh", str(_effective_read_thresh()),
                    "--mode",      "deseq2",
                ]
                _qc_set = _qc_cli_settings()
                _ref_counts, _ref_meta = _qc_reference_files(outdir)
                _qc_cmd += [
                    "--gini_cutoff",       str(_qc_set["gini_cutoff"]),
                    "--qc_iqr_k",          str(_qc_set["qc_iqr_k"]),
                    "--group_tree_height", str(_qc_set["group_tree_height"]),
                    "--ref_counts",        _ref_counts,
                    "--ref_metadata",      _ref_meta,
                    "--qc_library_flags",  str(_qc_set["qc_library_flags"]).upper(),
                ]

                with st.spinner(f"Running PCA outlier detection on {n_sub} samples..."):
                    try:
                        _qc_result = subprocess.run(
                            _qc_cmd,
                            capture_output=True, text=True,
                            timeout=300,  # 5 min max — QC should be <30s
                            env=_process_env(),
                            cwd=str(_qc_outdir),
                        )
                        if _qc_result.returncode != 0:
                            st.error(f"QC check failed (exit code {_qc_result.returncode})")
                            with st.expander("Error details"):
                                st.code(_qc_result.stderr[-2000:] if _qc_result.stderr else "No error output")
                                if _qc_result.stdout:
                                    st.code(_qc_result.stdout[-2000:])
                        else:
                            # Mark QC as done in session state
                            st.session_state._qc_ran_for_treatment = treatment_a
                            st.session_state._qc_ran_for_control = control_a
                            st.session_state._qc_valid = True
                            st.session_state._analysis_qc_run_id = run_name_analysis
                            # Clear stale exclusions from a previous QC run
                            st.session_state.exclude_samples = []
                            st.session_state._qc_exclusions_set_for = ""
                            st.success(f"\u2714 QC check complete for {n_sub} samples")
                            st.rerun()
                    except subprocess.TimeoutExpired:
                        st.error("QC check timed out after 5 minutes. Try running via the Full Pipeline tab.")
                    except FileNotFoundError:
                        st.error("Rscript not found. Check that R is installed and in PATH.")
                    except Exception as e:
                        st.error(f"QC check error: {e}")

    # ── QC Review Gate (full width, below the two columns) ──
    # Since QC runs synchronously, the output file exists immediately after Step 1 completes.
    # We just check: file exists + session state says QC was run for this comparison.

    _analysis_qc_flag = None
    _qc_dir = Path(outdir) / "runs" / run_name_analysis / "qc_results"
    for _fname in ["pca_outlier_flag.json", "qc_summary.json"]:
        _qc_cand = _qc_dir / _fname
        if _qc_cand.exists():
            _analysis_qc_flag = _qc_cand
            break
    if not _analysis_qc_flag and _qc_dir.exists():
        for _f in _qc_dir.glob("*.json"):
            _analysis_qc_flag = _f
            break

    analysis_qc_done = (
        _analysis_qc_flag is not None
        and st.session_state.get("_analysis_qc_run_id") == run_name_analysis
    )

    # Detect stale QC from a previous run/session
    _stale_qc_exists = (
        not analysis_qc_done
        and _analysis_qc_flag is not None
    )

    if _stale_qc_exists and st.session_state.count_matrix_path:
        st.warning(
            "\u26a0 QC results found from a **previous run**. Click **Step 1: Run QC Check** "
            "to generate fresh QC for the current comparison, or click below to load the old results."
        )
        if st.button(
            "\U0001f50d Load previous QC results for review",
            key="load_stale_qc_analysis",
        ):
            st.session_state._analysis_qc_run_id = run_name_analysis
            st.session_state.exclude_samples = []
            st.session_state._qc_exclusions_set_for = ""
            st.rerun()
    elif not analysis_qc_done and st.session_state.count_matrix_path:
        st.caption("Click **Step 1: Run QC Check** to detect PCA outliers before analysis.")

    if analysis_qc_done:
        st.markdown("---")
        st.markdown("### \U0001f50d Step 2: QC Review \u2014 Review PCA outliers before analysis")
        st.info(
            "PCA outlier detection complete. Review the results below, select samples to exclude, "
            "then choose which analysis to run."
        )

        # Load PCA outlier flags
        analysis_flags = {}
        if _analysis_qc_flag and _analysis_qc_flag.exists():
            try:
                raw_qc = json.loads(_analysis_qc_flag.read_text())
                # Handle qc_summary.json format (has all_samples + flagged_samples)
                if "all_samples" in raw_qc and "samples" not in raw_qc:
                    flagged = set(raw_qc.get("flagged_samples", []))
                    raw_qc["samples"] = [
                        {"sample": s, "flagged": s in flagged}
                        for s in raw_qc["all_samples"]
                    ]
                    raw_qc["flagged"] = list(flagged)
                analysis_flags["pca"] = _flatten_qc_json(raw_qc)
            except Exception:
                pass
        # Also try loading the other QC file if first one didn't have sample data
        if not analysis_flags.get("pca", {}).get("samples"):
            for _alt in ["pca_outlier_flag.json", "qc_summary.json"]:
                _alt_path = _qc_dir / _alt
                if _alt_path.exists() and _alt_path != _analysis_qc_flag:
                    try:
                        raw2 = json.loads(_alt_path.read_text())
                        if "all_samples" in raw2 and "samples" not in raw2:
                            flagged2 = set(raw2.get("flagged_samples", []))
                            raw2["samples"] = [
                                {"sample": s, "flagged": s in flagged2}
                                for s in raw2["all_samples"]
                            ]
                            raw2["flagged"] = list(flagged2)
                        analysis_flags["pca"] = _flatten_qc_json(raw2)
                        break
                    except Exception:
                        pass

        # Also load alignment-level flags if available (from Phase 1)
        # But ONLY if the samples match the current count matrix — prevents cross-study contamination
        align_path = Path(outdir) / "qc" / "outlier" / "outlier_flag.json"
        if align_path.exists() and st.session_state.count_matrix_path:
            try:
                _align_data = _flatten_qc_json(json.loads(align_path.read_text()))
                _align_samples = {s.get("sample", "") for s in _align_data.get("samples", [])}
                # Check overlap with count matrix columns
                _cm_path = Path(st.session_state.count_matrix_path)
                _first_line = _cm_path.read_text().split("\n", 1)[0]
                _sep = "\t" if "\t" in _first_line else ","
                _cm_cols = set(pd.read_csv(_cm_path, nrows=0, sep=_sep).columns)
                # Only use alignment flags if >50% of alignment samples are in the count matrix
                _overlap = _align_samples & _cm_cols
                if len(_overlap) > len(_align_samples) * 0.5:
                    analysis_flags["alignment"] = _align_data
                else:
                    pass  # alignment flags are from a different study — skip
            except Exception:
                pass

        # Get sample names — FILTERED to selected treatment/control only
        analysis_all_samples = []

        # First, get the relevant samples from metadata for the selected comparison
        _relevant_samples = set()
        if st.session_state.meta_df is not None and "Treatment" in st.session_state.meta_df.columns:
            _meta = st.session_state.meta_df
            _relevant = _meta[_meta["Treatment"].isin([treatment_a, control_a])]
            if "Sample_Name" in _relevant.columns:
                _relevant_samples = set(_relevant["Sample_Name"].astype(str).tolist())

        # Build sample list from QC flags, filtered to relevant samples
        for layer_key in ("alignment", "pca"):
            for s in analysis_flags.get(layer_key, {}).get("samples", []):
                name = s.get("sample", "")
                if name and name not in analysis_all_samples:
                    if not _relevant_samples or name in _relevant_samples:
                        analysis_all_samples.append(name)

        # Fallback: from count matrix columns, filtered to relevant samples
        if not analysis_all_samples and st.session_state.count_matrix_path:
            try:
                _cm_path = Path(st.session_state.count_matrix_path)
                first_line = _cm_path.read_text().split("\n", 1)[0]
                sep = "\t" if "\t" in first_line else ","
                df_cm = pd.read_csv(_cm_path, nrows=0, sep=sep)
                all_cols = [
                    c for c in df_cm.columns
                    if c.lower() not in ("gene_id", "geneid", "transcript_id", "")
                ]
                if _relevant_samples:
                    analysis_all_samples = [c for c in all_cols if c in _relevant_samples]
                else:
                    analysis_all_samples = all_cols
            except Exception:
                pass

        if _relevant_samples and analysis_all_samples:
            st.caption(f"Showing {len(analysis_all_samples)} samples for "
                       f"**{treatment_a}** vs **{control_a}**")

        # Also filter the QC flags to only show relevant samples
        for layer_key in ("alignment", "pca"):
            if layer_key in analysis_flags and "samples" in analysis_flags[layer_key]:
                if _relevant_samples:
                    analysis_flags[layer_key]["samples"] = [
                        s for s in analysis_flags[layer_key]["samples"]
                        if s.get("sample", "") in _relevant_samples
                    ]

        if analysis_all_samples:
            analysis_exclude = _show_qc_review(analysis_flags, analysis_all_samples, key_prefix="analysis",
                                              run_name=run_name_analysis, epa=get_epa_qc("analysis"))
            if analysis_exclude:
                st.warning(f"Will exclude: **{', '.join(analysis_exclude)}**")
        else:
            analysis_exclude = []
            st.caption("No per-sample QC data \u2014 proceeding with all samples.")

        st.markdown("---")

        # ── Step 3: Run Analysis — DESeq2 and DRomics independently ──
        st.markdown("### \U0001f52c Step 3: Run Analysis")

        a2_issues = []
        if not overwrite_ok_a:
            a2_issues.append("Run folder already has results — add a suffix or tick 'Overwrite'")
        if not st.session_state.count_matrix_path:
            a2_issues.append("No count matrix")
        if not st.session_state.meta_path:
            a2_issues.append("No metadata")

        # Check for subsetted files from Step 1
        _sub_dir = Path(outdir) / "runs" / run_name_analysis
        _sub_counts_file = _sub_dir / "subset_counts.csv"
        _sub_meta_file = _sub_dir / "subset_metadata.csv"
        if _sub_counts_file.exists() and _sub_meta_file.exists():
            _analysis_counts = str(_sub_counts_file)
            _analysis_meta = str(_sub_meta_file)
        else:
            # Will be created when user clicks a run button
            _analysis_counts = st.session_state.count_matrix_path
            _analysis_meta = st.session_state.meta_path

        # Independent buttons for DESeq2 and DRomics
        btn_c1, btn_c2, btn_c3 = st.columns(3)

        with btn_c1:
            if st.button(
                "\U0001f4ca Run DESeq2 only",
                disabled=(bool(a2_issues) or running or not run_deseq2_here),
                use_container_width=True, type="primary",
                key="run_deseq2_only",
            ):
                if not _run_is_fresh:
                    # Re-running into an existing folder without a fresh QC step:
                    # drop the previous results and rebuild the subset from the
                    # currently loaded data (the old subset may be from other data)
                    _clear_run_results(_run_dir_a)
                    _sc, _sm, _ = _subset_for_comparison(
                        st.session_state.count_matrix_path, st.session_state.meta_df,
                        treatment_a, control_a, outdir, run_name_analysis)
                    if _sc:
                        _analysis_counts, _analysis_meta = _sc, _sm
                    st.session_state["_fresh_run_analysis"] = run_name_analysis
                params = _build_params(
                    "direct",
                    treatment=treatment_a, control=control_a, run_name=run_name_analysis,
                    phase="analysis",
                    count_matrix=_analysis_counts,
                    exclude_samples=analysis_exclude,
                )
                params["metadata"] = _analysis_meta
                params["run_qc_only"] = False
                params["run_deg"] = True
                params["run_dromics"] = False
                params["run_enrichment"] = run_enrichment_here
                _launch_with_params(params, run_name_analysis, mode="direct", phase="analysis")
                st.session_state._qc_valid = False  # reset after launching analysis
                st.success(
                    f"\u2714 DESeq2 launched "
                    f"({'excluding ' + ', '.join(analysis_exclude) if analysis_exclude else 'all samples'})"
                )
                time.sleep(1)
                st.rerun()

        with btn_c2:
            if st.button(
                "\U0001f4c8 Run DRomics only",
                disabled=(bool(a2_issues) or running or not run_dromics_here),
                use_container_width=True, type="primary",
                key="run_dromics_only",
            ):
                if not _run_is_fresh:
                    # Re-running into an existing folder without a fresh QC step:
                    # drop the previous results and rebuild the subset from the
                    # currently loaded data (the old subset may be from other data)
                    _clear_run_results(_run_dir_a)
                    _sc, _sm, _ = _subset_for_comparison(
                        st.session_state.count_matrix_path, st.session_state.meta_df,
                        treatment_a, control_a, outdir, run_name_analysis)
                    if _sc:
                        _analysis_counts, _analysis_meta = _sc, _sm
                    st.session_state["_fresh_run_analysis"] = run_name_analysis
                params = _build_params(
                    "direct",
                    treatment=treatment_a, control=control_a, run_name=run_name_analysis + "_dromics",
                    phase="analysis",
                    count_matrix=_analysis_counts,
                    exclude_samples=analysis_exclude,
                )
                params["metadata"] = _analysis_meta
                params["run_qc_only"] = False
                params["run_deg"] = False
                params["run_dromics"] = True
                params["run_enrichment"] = False  # no DESeq2 output to enrich
                _launch_with_params(params, run_name_analysis + "_dromics", mode="direct", phase="analysis")
                st.session_state._qc_valid = False
                st.success(
                    f"\u2714 DRomics launched "
                    f"({'excluding ' + ', '.join(analysis_exclude) if analysis_exclude else 'all samples'})"
                )
                time.sleep(1)
                st.rerun()

        with btn_c3:
            if st.button(
                "\U0001f52c Run Both",
                disabled=(bool(a2_issues) or running or (not run_deseq2_here and not run_dromics_here)),
                use_container_width=True,
                key="run_both_analysis",
            ):
                if not _run_is_fresh:
                    # Re-running into an existing folder without a fresh QC step:
                    # drop the previous results and rebuild the subset from the
                    # currently loaded data (the old subset may be from other data)
                    _clear_run_results(_run_dir_a)
                    _sc, _sm, _ = _subset_for_comparison(
                        st.session_state.count_matrix_path, st.session_state.meta_df,
                        treatment_a, control_a, outdir, run_name_analysis)
                    if _sc:
                        _analysis_counts, _analysis_meta = _sc, _sm
                    st.session_state["_fresh_run_analysis"] = run_name_analysis
                params = _build_params(
                    "direct",
                    treatment=treatment_a, control=control_a, run_name=run_name_analysis,
                    phase="analysis",
                    count_matrix=_analysis_counts,
                    exclude_samples=analysis_exclude,
                )
                params["metadata"] = _analysis_meta
                params["run_qc_only"] = False
                params["run_deg"] = run_deseq2_here
                params["run_dromics"] = run_dromics_here
                params["run_enrichment"] = run_enrichment_here
                _launch_with_params(params, run_name_analysis, mode="direct", phase="analysis")
                st.session_state._qc_valid = False
                st.success(
                    f"\u2714 Analysis launched "
                    f"({'excluding ' + ', '.join(analysis_exclude) if analysis_exclude else 'all samples'})"
                )
                time.sleep(1)
                st.rerun()

        if not run_deseq2_here:
            st.caption("\u2139 DESeq2 disabled \u2014 enable it in the Analysis Selection above.")
        if not run_dromics_here:
            st.caption("\u2139 DRomics disabled \u2014 enable it in the Analysis Selection above.")
        if run_deseq2_here and not run_enrichment_here:
            st.caption("\u2139 Pathway enrichment disabled \u2014 enable it in the Analysis Selection above.")

    # ── Step 4: Inline Results — show analysis results right here ──────────
    # Detect completed analysis run for the current comparison and show results
    # inline without requiring the user to switch to the Results tab.
    _analysis_run_dir = Path(outdir) / "runs" / run_name_analysis
    _analysis_has_deg = (_analysis_run_dir / "deg_results" / "analysis_summary.json").exists()
    _analysis_has_dromics = (_analysis_run_dir / "dromics_results" / "dromics_summary.json").exists()
    _analysis_has_results = _analysis_has_deg or _analysis_has_dromics

    # Also check the _dromics variant run name (DRomics-only runs append "_dromics")
    _dromics_run_dir = Path(outdir) / "runs" / (run_name_analysis + "_dromics")
    if not _analysis_has_dromics and (_dromics_run_dir / "dromics_results" / "dromics_summary.json").exists():
        _analysis_has_dromics = True
        _dromics_results_dir = _dromics_run_dir
    else:
        _dromics_results_dir = _analysis_run_dir

    _analysis_has_results = _analysis_has_deg or _analysis_has_dromics

    # Only results produced in this session — older runs live in the Results tab
    _analysis_ran_here = st.session_state.get("_fresh_run_analysis") == run_name_analysis
    if _analysis_has_results and _analysis_ran_here and not running:
        st.markdown("---")
        st.markdown("### \U0001f4ca Step 4: Results")

        # Show DESeq2 results inline
        if _analysis_has_deg:
            _inline_deg_dir = _analysis_run_dir / "deg_results"
            _inline_summary = _inline_deg_dir / "analysis_summary.json"
            if _inline_summary.exists():
                st.markdown("#### DESeq2")
                _s = json.loads(_inline_summary.read_text())
                _n_samples = _jv(_s, "samples_analyzed")
                _n_genes = _jv(_s, "total_genes")
                _n_degs = _jv(_s, "sig_relaxed")
                _n_up = _jv(_s, "upregulated")
                _n_down = _jv(_s, "downregulated")

                _mc = st.columns(5)
                for _col, _val, _label in zip(_mc,
                    [_n_samples, f"{_n_genes:,}", f"{_n_degs:,}", f"{_n_up:,}", f"{_n_down:,}"],
                    ["Samples", "Genes Tested", "DEGs (FDR<0.05)", "\u2b06 Up", "\u2b07 Down"]):
                    _col.markdown(
                        f'<div class="metric-card"><div class="val">{_val}</div>'
                        f'<div class="lab">{_label}</div></div>',
                        unsafe_allow_html=True)

                _pca_out = _jv(_s, "pca_outliers_flagged", 0)
                _batch_cov = "Yes" if _jv(_s, "batch_as_covariate") else "No"
                _batch_pca = "Yes" if _jv(_s, "batch_corrected_pca") else "No"
                st.caption(
                    f"Batch in design: {_batch_cov} \u00b7 "
                    f"Batch-corrected PCA: {_batch_pca} \u00b7 "
                    f"PCA outliers: {_pca_out}"
                )

                _pc, _vc = st.columns(2)
                _pca_img = _inline_deg_dir / "Final_PCA_Plot.png"
                _vol_img = _inline_deg_dir / "Volcano_Plot.png"
                if _pca_img.exists():
                    _pca_cap = "PCA \u2014 batch-corrected VST" if _jv(_s, "batch_corrected_pca") else "PCA \u2014 VST counts"
                    _pc.image(str(_pca_img), caption=_pca_cap, use_container_width=True)
                if _vol_img.exists():
                    _vc.image(str(_vol_img), caption="Volcano Plot", use_container_width=True)

                _sig_csv = _inline_deg_dir / "Custom_Filtered_DEGs.csv"
                if _sig_csv.exists():
                    with st.expander(f"\U0001f4ca Top DEGs ({min(30, _n_degs)} shown)", expanded=True):
                        st.dataframe(_sci_df(pd.read_csv(_sig_csv).head(30)), use_container_width=True, hide_index=True)
                    _dl_cols = st.columns(4)
                    for _dlc, _fname in zip(_dl_cols, ["All_Results.csv", "Custom_Filtered_DEGs.csv",
                                                        "Upregulated_Genes.csv", "Downregulated_Genes.csv"]):
                        _fp = _inline_deg_dir / _fname
                        if _fp.exists():
                            _dlc.download_button(
                                f"\u2b07 {_fname.replace('_', ' ').replace('.csv', '')}",
                                _fp.read_bytes(), file_name=_fname, mime="text/csv",
                                key=f"inline_dl_{run_name_analysis}_{_fname}",
                            )
                st.divider()

        # Show DRomics results inline
        if _analysis_has_dromics:
            _inline_dr_dir = _dromics_results_dir / "dromics_results"
            _inline_dp = _inline_dr_dir / "dromics_summary.json"
            if _inline_dp.exists():
                st.markdown("#### DRomics / BMD")
                _ds = json.loads(_inline_dp.read_text())
                _n_genes_dr   = _jv(_ds, "total_genes_final")
                _n_responsive = _jv(_ds, "genes_selected")
                _n_models     = _jv(_ds, "models_fitted")

                _metrics = [
                    (f"{_n_genes_dr:,}",   "Genes Analyzed"),
                    (f"{_n_responsive:,}", "Responsive Genes"),
                    (f"{_n_models:,}",     "Models Fitted"),
                ]
                if _ds.get("bmd_performed") and _ds.get("bmd_summary"):
                    _bms = _ds["bmd_summary"]
                    _median_bmd = _sci(_jv(_bms, "median_bmd", 0))
                    _metrics.append((f"{_median_bmd} \u03bcM", "Median Gene BMD"))
                if _ds.get("tpod_performed") and _ds.get("tpod_summary"):
                    _tpod_val = _sci(_jv(_ds["tpod_summary"], "tpod_value", 0))
                    _metrics.append((f"{_tpod_val} \u03bcM", "tPOD (NTP 2018)"))

                _mc2 = st.columns(len(_metrics))
                for _col2, (_val2, _label2) in zip(_mc2, _metrics):
                    _col2.markdown(
                        f'<div class="metric-card"><div class="val">{_val2}</div>'
                        f'<div class="lab">{_label2}</div></div>',
                        unsafe_allow_html=True)

                st.caption(
                    f"Samples: {_jv(_ds, 'total_samples_final')} \u00b7 "
                    f"Dose levels: {_jv(_ds, 'dose_levels')} \u00b7 "
                    f"PCA outliers: {_jv(_ds, 'pca_outliers_flagged', 0)}"
                )

                # tPOD highlight
                if _ds.get("tpod_performed") and _ds.get("tpod_summary"):
                    _tpod = _ds["tpod_summary"]
                    st.markdown(
                        f'<div class="box-info" style="border-color:rgba(255,87,34,.4);background:rgba(255,87,34,.04)">'
                        f'\U0001f3af <b>tPOD: '
                        f'{_sci(_jv(_tpod, "tpod_value", 0))} \u03bcM</b> &nbsp;\u00b7&nbsp; '
                        f'Pathway: <b>{_jv(_tpod, "tpod_pathway", "?")}</b> '
                        f'({_jv(_tpod, "tpod_pathway_id", "")}) &nbsp;\u00b7&nbsp; '
                        f'{_jv(_tpod, "tpod_n_genes", "?")} genes &nbsp;\u00b7&nbsp; '
                        f'{_jv(_tpod, "tpod_coverage", "?")}% coverage</div>',
                        unsafe_allow_html=True)

                # Plots
                _c1, _c2 = st.columns(2)
                for _ci, _fname, _cap in [(_c1, "dose_response_curves.png", "Dose-Response Curves"),
                                            (_c2, "bmd_distribution.png",    "BMD Distribution")]:
                    _fp2 = _inline_dr_dir / _fname
                    if _fp2.exists():
                        _ci.image(str(_fp2), caption=_cap, use_container_width=True)

                _pw_plot = _inline_dr_dir / "pathway_sensitivity.png"
                _top25_img = _inline_dr_dir / "top25_sensitive_genes.png"
                if _pw_plot.exists() or _top25_img.exists():
                    _pc3, _pc4 = st.columns(2)
                    if _pw_plot.exists():
                        _pc3.image(str(_pw_plot), caption="Pathway Sensitivity",
                                   use_container_width=True)
                    if _top25_img.exists():
                        _pc4.image(str(_top25_img), caption="Top 25 Sensitive Genes",
                                   use_container_width=True)

                # Downloads
                _dr_dl_files = [
                    "bmd_results.csv", "top50_sensitive_genes.csv",
                    "dose_response_models.csv", "pathway_bmd_summary.csv",
                ]
                _dr_available = [f for f in _dr_dl_files if (_inline_dr_dir / f).exists()]
                if _dr_available:
                    _dr_dl_cols = st.columns(min(len(_dr_available), 4))
                    for _di, _dfname in enumerate(_dr_available):
                        _dfp = _inline_dr_dir / _dfname
                        _dr_dl_cols[_di % 4].download_button(
                            f"\u2b07 {_dfname.replace('_', ' ').replace('.csv', '')}",
                            _dfp.read_bytes(), file_name=_dfname, mime="text/csv",
                            key=f"inline_dr_dl_{run_name_analysis}_{_dfname}",
                        )

        st.caption(
            "\U0001f4cb Full results with additional tables and plots are available in the **Results** tab."
        )


# ═════════════════════════════════════════════════════════════════════════════
#  TAB 3 — PARAMETERS
# ═════════════════════════════════════════════════════════════════════════════

with tab_params:
    st.markdown("#### DESeq2")
    d1, d2, d3 = st.columns(3)
    with d1:
        st.number_input("Strict FDR",  min_value=0.001, max_value=0.1, step=0.001, format="%.3f", key="fdr_strict")
        st.number_input("Relaxed FDR", min_value=0.01,  max_value=0.2, step=0.01, key="fdr_relaxed")
    with d2:
        st.number_input("log2FC threshold",   min_value=0.0, max_value=5.0, step=0.1, key="log2fc")
        st.number_input("Min reads / sample", min_value=0,   step=100000, key="read_thresh",
                        disabled=_tempo_library_qc_on(),
                        help="Samples with fewer total counts are dropped before analysis. "
                             "For TempO-Seq with library QC on, this is replaced by "
                             "'Min mapped reads' under Sample QC, and is not applied.")
        if _tempo_library_qc_on():
            st.caption("Not applied: TempO-Seq library QC sets the read filter "
                       "(see Sample QC below).")
    with d3:
        st.number_input("CPM threshold", value=1.0, min_value=0.0, step=0.1, key="cpm_thresh")
        st.slider("Min proportion expressed", 0.0, 1.0, 0.75, 0.05, key="min_prop")

    st.divider()
    st.markdown("#### Sample QC")
    st.caption(
        "Technical metrics (R-ODAF): Ncov5 and Nsig80 fail below the study-wide "
        "Q1 − k·IQR fence; Gini fails above 0.95 (TempO-Seq) / 0.99 (RNA-seq). "
        "Replicate concordance: a sample fails when its correlation with its own "
        "dose-group replicates falls below the study-wide Q1 − k·IQR fence. "
        "At most one replicate per dose is flagged; if two or more are low, the dose "
        "is reported as a noisy group instead."
    )
    q1, q2, q3 = st.columns(3)
    with q1:
        st.number_input("IQR multiplier (k)", min_value=1.0, max_value=5.0, step=0.5,
                        key="qc_iqr_k",
                        help="3 = Tukey outer fence (R-ODAF default); 1.5 = stricter inner fence")
    with q2:
        st.checkbox("Also use R-ODAF within-dose dendrogram", key="rodaf_dendro",
                    help="1 − Spearman distance, average linkage; samples outside the "
                         "largest cluster of their dose group are flagged")
    with q3:
        st.number_input("Dendrogram cut height", min_value=0.01, max_value=1.0, step=0.05,
                        key="group_tree_height", disabled=not st.session_state.rodaf_dendro,
                        help="R-ODAF default 0.2 (Spearman ρ ≈ 0.8)")

    st.markdown("##### RNA-seq library QC")
    _rna_off = bool(is_temposeq)        # greyed out for TempO-Seq
    st.caption(
        "Bulk RNA-seq follows R-ODAF (Verheijen et al. 2022). A sample fails when fewer "
        "than this share of its reads map uniquely (STAR log); there is no cap on how many "
        "can fail, and unusually high mapping is never flagged. The read filter is "
        "*Min reads / sample* in the DESeq2 section (R-ODAF: 1,000,000, i.e. 10% of a "
        "10 M target depth). Ncov5, Nsig80 and Gini (> 0.99) are checked by the "
        "expression QC above."
    )
    if _rna_off:
        st.info("RNA-seq library QC applies to bulk RNA-seq only. TempO-Seq uses the "
                "library QC below.")
    st.number_input("Min uniquely mapped (%)", min_value=0.0, max_value=100.0, step=5.0,
                    key="rna_min_unique_pct", disabled=_rna_off,
                    help="R-ODAF default: 50%. Typical values depend on library type and "
                         "species; total-RNA libraries usually map lower than poly-A.")

    st.markdown("##### TempO-Seq library QC")
    _lib_off = not is_temposeq          # greyed out for bulk RNA-seq
    st.caption(
        "Based on EPA's count-based sample QC (Harrill et al. 2021). A sample fails on the first of: "
        "low mapped fraction, low mapped reads, low Nsig80, low Ncov5, high Gini. "
        "Thresholds marked *from data* are Tukey fences (the IQR multiplier k above), "
        "fitted per batch when every batch has at least 30 samples, otherwise study-wide. "
        "Mapped fraction needs the raw files, so it is skipped for an uploaded count matrix. "
        "These flags catch failed libraries, not cytotoxicity. Turn exclusion on or off in "
        "the QC review. While it is on, *Min mapped reads* replaces the DESeq2 "
        "*Min reads / sample* filter."
    )
    if _lib_off:
        st.info("TempO-Seq library QC applies to TempO-Seq data only. Select the TempO-Seq "
                "platform in the sidebar to use it. Bulk RNA-seq uses *Min reads / sample* "
                "and the expression QC above.")

    # Fill the "from data" boxes with the values the last QC run derived, so unticking
    # "from data" starts from the fitted number rather than a generic default.
    _epa_last = (st.session_state.get("_epa_qc_cache") or {}).get("result") or {}
    _epa_thr = {} if "error" in _epa_last else (_epa_last.get("thresholds") or {})
    for _auto, _key, _tk in (("epa_nsig80_auto", "epa_min_nsig80", "min_nsig80"),
                             ("epa_ncov5_auto", "epa_min_ncov5", "min_ncov5"),
                             ("epa_gini_auto", "epa_max_gini", "max_gini")):
        if st.session_state[_auto] and _epa_thr.get(_tk) is not None:
            st.session_state[_key] = round(float(_epa_thr[_tk]), 4 if _tk == "max_gini" else 0)

    _meta_for_fence = st.session_state.get("meta_df")
    _treat_opts = set(st.session_state.epa_fence_exclude)
    if _meta_for_fence is not None and "Treatment" in _meta_for_fence.columns:
        _treat_opts |= set(_meta_for_fence["Treatment"].dropna().astype(str))
    st.multiselect(
        "Leave out of fence calculation", sorted(_treat_opts), key="epa_fence_exclude",
        disabled=_lib_off,
        help="Treatments whose wells should not shape the data-derived thresholds, such as "
             "a viability control (e.g. Staurosporine). Dying wells would otherwise widen "
             "the distribution and hide themselves. They are still checked against the "
             "thresholds.",
    )
    e1, e2 = st.columns(2)
    with e1:
        st.number_input("Min mapped fraction", min_value=0.0, max_value=1.0, step=0.05,
                        key="epa_min_mapd_frac", disabled=_lib_off,
                        help="EPA: 0.50. Needs raw files (Phase 1).")
    with e2:
        st.number_input("Min mapped reads", min_value=0, step=50000, key="epa_min_mapd_n",
                        disabled=_lib_off,
                        help="EPA: 300,000, which is 10% of their 3 M target depth.")
    e3, e4, e5 = st.columns(3)
    with e3:
        st.checkbox("Nsig80 from data", key="epa_nsig80_auto", disabled=_lib_off)
        st.number_input("Min Nsig80", min_value=0.0, step=100.0, key="epa_min_nsig80",
                        disabled=_lib_off or st.session_state.epa_nsig80_auto)
    with e4:
        st.checkbox("Ncov5 from data", key="epa_ncov5_auto", disabled=_lib_off)
        st.number_input("Min Ncov5", min_value=0.0, step=100.0, key="epa_min_ncov5",
                        disabled=_lib_off or st.session_state.epa_ncov5_auto)
    with e5:
        st.checkbox("Gini from data", key="epa_gini_auto", disabled=_lib_off,
                    help="After Phase 1 this means EPA's fixed 0.95 (full probe set). For an "
                         "uploaded count matrix it is a data fence, because the matrix may be "
                         "gene-level or a filtered probe set.")
        st.number_input("Max Gini", min_value=0.0, max_value=1.0, step=0.01, format="%.4f",
                        key="epa_max_gini", disabled=_lib_off or st.session_state.epa_gini_auto)
    if _lib_off:
        pass
    elif _epa_last and "error" not in _epa_last:
        st.caption("Last QC run: " + _epa_threshold_text(_epa_last))
    else:
        st.caption("The data-derived values appear here once the QC review has run.")

    st.divider()
    st.markdown("#### Pathway Enrichment (ORA)")
    st.caption(
        "Over-representation analysis on significant DESeq2 DEGs "
        "(gene list) against every gene DESeq2 tested (background universe). "
        "Enable **Pathway Enrichment** in the sidebar to run it."
    )
    if st.button("\U0001f527 Check Enrichment Packages", key="check_enrich_pkgs"):
        st.session_state["_enrich_pkg_status"] = check_enrichment_packages()
    _pkg_status = st.session_state.get("_enrich_pkg_status")

    e1, e2 = st.columns(2)
    with e1:
        st.markdown("**Databases**")
        for _db, (_label, _needs_pkg) in ENRICHMENT_DBS.items():
            _extra_pkg_missing = bool(
                _needs_pkg and _pkg_status and not _pkg_status.get(_needs_pkg, True)
            )
            st.checkbox(
                _label,
                value=(_db in ENRICHMENT_DEFAULT_ON),
                key=f"enrich_{_db.lower()}",
                help=(f"Needs the '{_needs_pkg}' R package — not detected. "
                      f"Re-run setup.sh, or install it and click "
                      f"'Check Enrichment Packages' above.")
                     if _extra_pkg_missing else None,
            )
        if _pkg_status is not None and not _pkg_status.get("clusterProfiler"):
            st.markdown(
                '<div class="box-warn">⚠ clusterProfiler not installed — '
                'no database can run. Re-run setup.sh.</div>',
                unsafe_allow_html=True,
            )
    with e2:
        st.number_input(
            "Adjusted p-value cutoff", min_value=0.001, max_value=0.5, step=0.01,
            help="BH-adjusted p-value threshold for a term to be reported significant.",
            key="enrich_padj",
        )
        st.number_input(
            "Q-value cutoff", min_value=0.01, max_value=1.0, step=0.05,
            help="Additional FDR q-value threshold (clusterProfiler default: 0.2).",
            key="enrich_qvalue",
        )
        st.caption(
            "GO — Ashburner et al. 2000, *Nat Genet* · "
            "KEGG — Kanehisa & Goto 2000, *NAR* · "
            "Reactome — Fabregat et al. 2018, *NAR* · "
            "MSigDB — Liberzon et al. 2015, *Cell Syst*. "
            "KEGG queries the live KEGG REST API (needs internet access at run time)."
        )

    st.divider()
    st.markdown("#### DRomics / BMD")
    b1, b2, b3, b4 = st.columns(4)
    with b1:
        st.number_input("DRomics FDR", min_value=0.001, max_value=0.2, step=0.01, key="dr_fdr")
        st.selectbox(
            "Model criterion", ["AICc", "AIC", "BIC"],
            help="AICc recommended (corrected AIC, prevents overfitting with small samples)",
            key="dr_criterion",
        )
        st.selectbox(
            "Gene selection method", ["quadratic", "linear", "ANOVA"],
            key="dr_select_method",
        )
    with b2:
        st.checkbox("Perform BMD", key="perform_bmd")
        st.checkbox("Bootstrap CIs (slow)", key="bmd_bootstrap")
        st.selectbox(
            "Transformation", ["auto", "vst", "rlog"],
            help="auto = vst for n\u226530, rlog for n<30",
            key="dr_transfo",
        )
    with b3:
        st.number_input("BMD z-value", min_value=0.1, max_value=5.0, step=0.1, help="Signal-to-noise ratio threshold", key="dr_bmd_z")
        st.number_input("BMD x-value (%)", min_value=1.0, max_value=50.0, step=1.0, help="Percent change threshold", key="dr_bmd_x")
        st.number_input("Bootstrap iterations", min_value=100, max_value=20000, step=100, key="dr_niter")
    with b4:
        df_meta = st.session_state.meta_df
        if df_meta is not None and "Dose" in df_meta.columns:
            doses = sorted(df_meta["Dose"].unique())
            st.markdown("**Dose levels:**")
            st.write(", ".join(f"{d} \u03bcM" for d in doses))
            st.dataframe(df_meta.groupby("Dose").size().rename("n"), use_container_width=True)

    st.divider()
    st.markdown("#### NTP 2018 / EFSA Quality Filters")
    st.caption("Applied after BMD calculation to filter unreliable estimates before pathway tPOD.")
    ntp1, ntp2 = st.columns(2)
    with ntp1:
        st.number_input(
            "Max BMDU/BMDL ratio",
            min_value=1.0, max_value=200.0, step=5.0,
            help="Genes with wider CI ratio are removed. NTP default: 40, EFSA: 50.",
            key="bmdu_bmdl_ratio",
        )
        st.checkbox(
            "Exclude BMD > highest dose",
            help="Remove genes with BMD above the highest tested concentration.",
            key="bmd_max_dose_filter",
        )
        st.number_input(
            "Extrapolation factor",
            min_value=1.0, max_value=100.0, step=1.0,
            help="Flag genes with BMD < lowest_dose / factor as extrapolated.",
            key="bmd_extrap_factor",
        )
        st.checkbox(
            "Also remove extrapolated BMDs",
            help=(
                "Off (default): extrapolated genes are flagged but kept in the tPOD "
                "gene set — this reproduces published ARACRA runs. On: they are "
                "dropped, which raises low-end tPODs (rank25, perc05)."
            ),
            key="bmd_extrap_filter",
        )
    with ntp2:
        st.number_input(
            "Min fold-change",
            min_value=0.0, max_value=10.0, step=0.1,
            help="0 = disabled. Post-fit filter: remove genes with absolute fold-change below threshold.",
            key="fold_change_min",
        )
        st.checkbox(
            "Include MSigDB Hallmark + C2 gene sets",
            help="Auto-detected: included when msigdbr R package is installed. ~50 Hallmark and ~6,300 C2 curated gene sets.",
            key="use_msigdb",
        )
        st.number_input(
            "Min pathway coverage for credible tPOD (%)",
            min_value=0.0, max_value=100.0, step=5.0,
            help=(
                "NTP 2018's tPOD is the single lowest-median gene set among every "
                "one tested, with no regard for how much of that gene set was "
                "actually detected — a 3-gene, 13%-coverage set and a 14-gene, "
                "88%-coverage set compete on equal footing. This adds a SECOND, "
                "stricter tPOD (\"pathway_credible\" in the methods table) that "
                "only considers gene sets at or above this coverage — the NTP "
                "2018 headline number is unchanged either way."
            ),
            key="pathway_min_coverage",
        )

    st.divider()
    st.markdown("#### Resource Allocation")
    cpus = os.cpu_count() or 8
    ram  = f"{SYSTEM_RAM_GB:.0f}" if SYSTEM_RAM_GB > 0 else "?"
    st.markdown(f"""
<div class="box-sys">
System: {cpus} CPUs | {ram} GB RAM | Recommended: {RECOMMENDED_ALIGNER.upper()}<br><br>
Download: 1 core \u00d7 3 parallel &nbsp;|&nbsp;
Fastp: 1 core \u00d7 {max(1, cpus - 1)} parallel &nbsp;|&nbsp;
STAR: {max(2, cpus // 2)} cores \u00d7 2 parallel &nbsp;|&nbsp;
Post-QC: 1 core \u00d7 {max(1, cpus - 2)} parallel &nbsp;|&nbsp;
Final: {cpus} cores
</div>""", unsafe_allow_html=True)


# ═════════════════════════════════════════════════════════════════════════════
#  TAB 4 — RESULTS
# ═════════════════════════════════════════════════════════════════════════════

with tab_results:
    st.markdown("#### Analysis Runs")

    # Pipeline-level outputs
    multiqc_report = Path(outdir) / "multiqc" / "multiqc_report.html"
    count_matrix_file = Path(outdir) / "counts" / "gene_count_matrix.csv"

    if multiqc_report.exists() or count_matrix_file.exists():
        qc_cols = st.columns(3)
        if multiqc_report.exists():
            qc_cols[0].download_button(
                "\u2b07 MultiQC Report", multiqc_report.read_bytes(),
                file_name="multiqc_report.html", mime="text/html",
            )
        if count_matrix_file.exists():
            qc_cols[1].download_button(
                "\u2b07 Count Matrix", count_matrix_file.read_bytes(),
                file_name="gene_count_matrix.csv", mime="text/csv",
            )
        timeline = Path(outdir) / "timeline.html"
        if timeline.exists():
            qc_cols[2].download_button(
                "\u2b07 Timeline", timeline.read_bytes(),
                file_name="timeline.html", mime="text/html",
            )
        st.divider()

    runs = list_runs(outdir)

    if not runs:
        st.info("No analysis runs found yet. Run the pipeline first.")
    else:
        rc1, rc2, rc3, rc4 = st.columns([3, 1, 1, 1])
        with rc1:
            run_labels = []
            for r in runs:
                tags = []
                if r["has_deg"]:
                    tags.append("DESeq2")
                if r["has_dromics"]:
                    tags.append("DRomics")
                tag_str = f" [{', '.join(tags)}]" if tags else ""
                run_labels.append(f"{r['name']}  \u2014  {r['mtime']}{tag_str}")
            selected_idx = st.selectbox(
                "Select run", range(len(run_labels)),
                format_func=lambda i: run_labels[i],
                key="run_selector",
            )
        with rc2:
            if st.button("\U0001f4c2 Load", use_container_width=True, key="load_results"):
                st.session_state.show_results = True
        with rc3:
            if st.button("\U0001f504 Refresh", use_container_width=True, key="refresh_results"):
                st.session_state.show_results = False
                st.rerun()
        with rc4:
            if st.button("\U0001f5d1 Delete", use_container_width=True, key="delete_run"):
                shutil.rmtree(runs[selected_idx]["path"])
                st.session_state.show_results = False
                st.success(f"Deleted: {runs[selected_idx]['name']}")
                time.sleep(1)
                st.rerun()

        if st.session_state.show_results:
            selected_run = runs[selected_idx]
            st.markdown(
                f'<div class="box-info">\U0001f4c1 Viewing: <b>{selected_run["name"]}</b> '
                f'| {selected_run["mtime"]}</div>',
                unsafe_allow_html=True,
            )
            display_results(selected_run["path"])
        else:
            st.info(f"Found {len(runs)} run(s). Select one and click **Load** to view.")

# Persist tunable analysis parameters at the end of every script run, so the
# latest values survive a hot-reload / server restart / fresh browser tab.
_save_persisted_params()
