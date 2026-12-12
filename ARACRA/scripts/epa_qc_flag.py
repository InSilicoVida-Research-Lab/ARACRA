#!/usr/bin/env python3
"""EPA-style sample QC for TempO-Seq runs.

Reimplements the sample-level QC of EPA's httrpl pipeline (USEPA/httrpl_pilot,
Rlib/gexp/qc.R: countStats / countGini / countQCflag) on ARACRA output.

Metrics (all from RAW counts - no CPM/TPM, which would mask low-input wells):
  n_reads        total reads                        <- STAR Log.final.out
  n_reads_mapd   reads assigned to probes           <- samtools idxstats / column sum
  mapd_frac      n_reads_mapd / n_reads
  n_cov5         probes with >= 5 reads
  n_sig80        fewest probes carrying > 80% of reads
  top10_prop     share of reads in the top 10 probes (computed, not used for flagging,
                 matching EPA's default httrQCflags)
  gini_coef      Gini coefficient of the probe counts, zeros included

Flags, in EPA's priority order - the FIRST one that fires is assigned:
  LOW_MAPD_FRAC  mapd_frac    < --min_mapd_frac   (default 0.50)
  LOW_READS      n_reads_mapd < --min_mapd_n      (default 300000)
  LOW_NSIG80     n_sig80      < nsig80 threshold
  LOW_NCOV5      n_cov5       < ncov5 threshold
  HIGH_GINI      gini_coef    > gini threshold
  OK             none of the above

Two input modes:
  --outdir   ARACRA phase-1 output: probe-level idxstats + STAR logs. All five flags.
  --counts   a count matrix only (direct upload). There is no total-read count before
             alignment, so mapd_frac is unavailable and LOW_MAPD_FRAC never fires.
             The matrix may be gene-level or a filtered probe set, so Gini is not padded
             to the platform size and its threshold defaults to a data fence.

Data-derived thresholds (Tukey fence, Q1 - k*IQR; Q3 + k*IQR for Gini):
  n_sig80 / n_cov5 always, Gini in --counts mode. Fit on every sample except the
  treatments listed in --fence_exclude (e.g. viability controls, whose dying wells would
  widen the distribution and hide themselves), as in Harrill et al. 2021. When
  --metadata has a Batch column and every batch has >= --min_batch_n fence samples,
  fences are fitted per batch; otherwise study-wide. Any threshold can be fixed instead.

Usage:
  epa_qc_flag.py --outdir <aracra_outdir> [--metadata meta.csv] [--fence_exclude Staurosporine]
  epa_qc_flag.py --counts counts.csv --metadata meta.csv --out qc_dir
  epa_qc_flag.py --sample_key Sample_key.csv          # score a precomputed metric table
"""
import argparse
import glob
import json
import os
import sys

import numpy as np
import pandas as pd

FLAG_ORDER = ["LOW_MAPD_FRAC", "LOW_READS", "LOW_NSIG80", "LOW_NCOV5", "HIGH_GINI"]
ANNOT_COLS = {"gene", "gene_id", "geneid", "gene_name", "symbol", "probe", "probe_id",
              "entrez_id", "entrez", "ensembl", "ensembl_id", "transcript_id", "length"}


def parse_star_log(path):
    d = {}
    with open(path) as fh:
        for line in fh:
            if "|" in line:
                k, v = [x.strip() for x in line.split("|", 1)]
                d[k] = v
    return int(d["Number of input reads"])


def count_stats(counts, proben):
    """qc.R::countStats + countGini on one probe-count vector."""
    counts = np.asarray(counts, dtype=np.int64)
    n_cov5 = int((counts >= 5).sum())
    nz = np.sort(counts[counts > 0])[::-1].astype(float)
    if nz.size == 0:
        return dict(n_cov5=0, n_sig80=0, top10_prop=np.nan, gini_coef=np.nan)
    cum = np.cumsum(nz) / nz.sum()
    hit = np.flatnonzero(cum > 0.8)
    n_sig80 = int(hit[0] + 1) if hit.size else int(nz.size)      # min(which(cumProp > 0.8))
    top10 = float(cum[9]) if cum.size >= 10 else float(cum[-1])
    pad = max(proben - counts.size, 0)
    x = np.sort(np.concatenate([counts.astype(float), np.zeros(pad)]))
    n = x.size
    gini = float((2 * np.arange(1, n + 1) - n - 1) @ x / (n * x.sum()))
    return dict(n_cov5=n_cov5, n_sig80=n_sig80, top10_prop=top10, gini_coef=gini)


def collect(outdir, proben):
    logs = sorted(glob.glob(os.path.join(outdir, "temposeq_aligned", "*_Log.final.out")))
    if not logs:
        sys.exit(f"no STAR logs under {outdir}/temposeq_aligned/ - run ARACRA phase 1 first")
    rows = []
    for lg in logs:
        sid = os.path.basename(lg).replace("_Log.final.out", "")
        idx = None
        for cand in (os.path.join(outdir, "qc", "samtools", f"{sid}_idxstats.txt"),
                     os.path.join(outdir, "temposeq_aligned", f"{sid}_idxstats.tsv")):
            if os.path.exists(cand):
                idx = cand
                break
        if idx is None:
            print(f"  WARNING: no idxstats for {sid}, skipped", file=sys.stderr)
            continue
        t = pd.read_csv(idx, sep="\t", header=None,
                        names=["probe", "len", "mapped", "unmapped"])
        c = t.loc[t.probe != "*", "mapped"].values
        r = {"sample": sid, "n_reads": parse_star_log(lg), "n_reads_mapd": int(c.sum()),
             "n_probes": int(len(c))}
        r["mapd_frac"] = r["n_reads_mapd"] / r["n_reads"] if r["n_reads"] else np.nan
        r.update(count_stats(c, proben if proben else len(c)))
        rows.append(r)
    return pd.DataFrame(rows)


def collect_counts(path):
    """Metrics from a count matrix alone: no pre-alignment read total, so no mapd_frac."""
    with open(path) as fh:
        first = fh.readline()
    sep = "\t" if "\t" in first else ","
    m = pd.read_csv(path, sep=sep, low_memory=False)
    annot = [c for c in m.columns
             if str(c).strip().lower() in ANNOT_COLS or not pd.api.types.is_numeric_dtype(m[c])]
    m = m.drop(columns=annot).fillna(0)
    rows = []
    for s in m.columns:
        c = m[s].values
        r = {"sample": str(s), "n_reads": np.nan, "n_reads_mapd": int(c.sum()),
             "n_probes": int(len(c)), "mapd_frac": np.nan}
        r.update(count_stats(c, len(c)))       # no zero-padding to a platform size
        rows.append(r)
    return pd.DataFrame(rows)


def tukey_fence(x, k=3.0, upper=False):
    x = np.asarray(x, dtype=float)
    x = x[~np.isnan(x)]
    if x.size < 4:
        return np.nan
    q1, q3 = np.quantile(x, [0.25, 0.75])
    return q3 + k * (q3 - q1) if upper else q1 - k * (q3 - q1)


def fit_fences(df, metrics, k, min_batch_n):
    """Fence per metric, fitted on fence samples; per batch when every batch is large enough.

    Returns (per-sample threshold DataFrame, description dict).
    """
    fs = df[df.in_fence]
    has_batch = df.Batch.notna().any() and df.Batch.nunique() > 1
    per_batch = bool(has_batch and fs.groupby("Batch").size().reindex(
        df.Batch.dropna().unique(), fill_value=0).min() >= min_batch_n)
    out = pd.DataFrame(index=df.index)
    desc = {"basis": "per batch" if per_batch else "study-wide",
            "n_fence_samples": int(len(fs)), "k": k, "values": {}}
    if has_batch:
        desc["n_per_batch"] = {str(b): int(n) for b, n in fs.groupby("Batch").size().items()}
    for m, upper in metrics.items():
        if per_batch:
            vals = {str(b): tukey_fence(g[m], k, upper) for b, g in fs.groupby("Batch")}
            out[m] = df.Batch.astype(str).map(vals)
            desc["values"][m] = {b: (None if np.isnan(v) else float(v)) for b, v in vals.items()}
        else:
            v = tukey_fence(fs[m], k, upper)
            out[m] = v
            desc["values"][m] = None if np.isnan(v) else float(v)
    return out, desc


def assign_flags(df, thr):
    """thr maps metric -> scalar or per-sample Series."""
    tests = {
        "LOW_MAPD_FRAC": df.mapd_frac < thr["min_mapd_frac"],
        "LOW_READS":     df.n_reads_mapd < thr["min_mapd_n"],
        "LOW_NSIG80":    df.n_sig80 < thr["min_nsig80"],
        "LOW_NCOV5":     df.n_cov5 < thr["min_ncov5"],
        "HIGH_GINI":     df.gini_coef > thr["max_gini"],
    }
    flag = pd.Series("OK", index=df.index)
    for f in reversed(FLAG_ORDER):          # first flag in priority order wins
        flag[tests[f].fillna(False)] = f
    return flag


def _scalar(v):
    if v is None:
        return None
    v = float(v)
    return None if np.isnan(v) else v


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--outdir", help="ARACRA output directory (phase 1)")
    p.add_argument("--counts", help="count matrix (CSV/TSV) instead of --outdir")
    p.add_argument("--sample_key", help="CSV of precomputed metrics instead of --outdir")
    p.add_argument("--metadata", help="CSV with Sample_Name, and optionally Batch and Treatment")
    p.add_argument("--out", default=None, help="output dir (default <outdir>/qc/epa)")
    p.add_argument("--proben", type=int, default=None,
                   help="probes on the platform, for Gini zero-padding (default: probes seen)")
    p.add_argument("--min_mapd_frac", type=float, default=0.50)
    p.add_argument("--min_mapd_n", type=float, default=3e5)
    p.add_argument("--max_gini", type=float, default=None,
                   help="default: 0.95 with --outdir, data fence with --counts")
    p.add_argument("--min_nsig80", type=float, default=None, help="default: data fence")
    p.add_argument("--min_ncov5", type=float, default=None, help="default: data fence")
    p.add_argument("--iqr_factor", type=float, default=3.0)
    p.add_argument("--fence_exclude", default="",
                   help="comma-separated Treatment values left out of fence fitting")
    p.add_argument("--min_batch_n", type=int, default=30,
                   help="fit fences per batch only if every batch has this many fence samples")
    a = p.parse_args()

    if a.counts:
        df = collect_counts(a.counts)
        mode = "counts"
        out = a.out or "."
    elif a.sample_key:
        df = pd.read_csv(a.sample_key, low_memory=False).rename(columns={"sample_id": "sample"})
        mode = "sample_key"
        out = a.out or "."
    elif a.outdir:
        df = collect(a.outdir, a.proben)
        mode = "outdir"
        out = a.out or os.path.join(a.outdir, "qc", "epa")
    else:
        sys.exit("need --outdir, --counts or --sample_key")
    if df.empty:
        sys.exit("no samples found")
    os.makedirs(out, exist_ok=True)
    df["sample"] = df["sample"].astype(str)

    # ---- metadata: Batch for per-batch fences, Treatment for fence exclusion ------
    excl = [t.strip() for t in a.fence_exclude.split(",") if t.strip()]
    df["Batch"] = pd.Series(np.nan, index=df.index, dtype=object)
    df["Treatment"] = pd.Series(np.nan, index=df.index, dtype=object)
    if a.metadata and os.path.exists(a.metadata):
        md = pd.read_csv(a.metadata, dtype=str, encoding="utf-8-sig")
        md.columns = [c.strip() for c in md.columns]
        if "Sample_Name" in md:
            md["Sample_Name"] = md["Sample_Name"].str.strip()
            md = md.drop_duplicates("Sample_Name").set_index("Sample_Name")
            for c in ("Batch", "Treatment"):
                if c in md:
                    df[c] = df["sample"].map(md[c].str.strip())
    df["in_fence"] = ~df.Treatment.isin(excl)

    # ---- thresholds ----------------------------------------------------------------
    gini_auto = a.max_gini is None and mode == "counts"
    fence_metrics = {}
    if a.min_nsig80 is None:
        fence_metrics["n_sig80"] = False
    if a.min_ncov5 is None:
        fence_metrics["n_cov5"] = False
    if gini_auto:
        fence_metrics["gini_coef"] = True
    if fence_metrics:
        fences, fdesc = fit_fences(df, fence_metrics, a.iqr_factor, a.min_batch_n)
    else:
        fences, fdesc = pd.DataFrame(index=df.index), {"basis": None, "values": {},
                                                       "n_fence_samples": int(df.in_fence.sum())}

    thr = {
        "min_mapd_frac": a.min_mapd_frac,
        "min_mapd_n":    a.min_mapd_n,
        "min_nsig80":    fences["n_sig80"] if "n_sig80" in fences else a.min_nsig80,
        "min_ncov5":     fences["n_cov5"] if "n_cov5" in fences else a.min_ncov5,
        "max_gini":      fences["gini_coef"] if "gini_coef" in fences
                         else (a.max_gini if a.max_gini is not None else 0.95),
    }
    src = {
        "min_mapd_frac": "not available (needs raw files)" if mode == "counts" else "fixed",
        "min_mapd_n":    "fixed",
        "min_nsig80":    "data fence" if "n_sig80" in fences else "fixed",
        "min_ncov5":     "data fence" if "n_cov5" in fences else "fixed",
        "max_gini":      "data fence" if gini_auto else "fixed",
    }

    df["qc_flag"] = assign_flags(df, thr)
    for k in ("min_nsig80", "min_ncov5", "max_gini"):
        if isinstance(thr[k], pd.Series):
            df["thr_" + k] = thr[k]

    cols = ["sample", "Treatment", "Batch", "n_reads", "n_reads_mapd", "mapd_frac", "n_cov5",
            "n_sig80", "top10_prop", "gini_coef", "qc_flag", "in_fence"] + \
           [c for c in df.columns if c.startswith("thr_")]
    df[cols].round(6).to_csv(os.path.join(out, "qc_epa_metrics.csv"), index=False)
    df.loc[df.qc_flag == "OK", "sample"].to_csv(
        os.path.join(out, "samples_pass.txt"), index=False, header=False)
    df.loc[df.qc_flag != "OK", "sample"].to_csv(
        os.path.join(out, "samples_fail.txt"), index=False, header=False)

    def thr_json(key, v):
        # a per-batch fence is a Series; report it through fence.values instead
        return None if isinstance(v, pd.Series) and fdesc.get("basis") == "per batch" \
            else _scalar(v.iloc[0] if isinstance(v, pd.Series) else v)

    counts = df.qc_flag.value_counts().to_dict()
    summary = {
        "mode": mode,
        "n_samples": int(len(df)), "n_pass": int((df.qc_flag == "OK").sum()),
        "n_fail": int((df.qc_flag != "OK").sum()), "flags": counts,
        "mapd_frac_available": mode != "counts",
        "thresholds": {k: thr_json(k, v) for k, v in thr.items()},
        "threshold_source": src,
        "fence": {**fdesc, "excluded_treatments": excl,
                  "n_excluded_samples": int((~df.in_fence).sum())},
        "failed": df.loc[df.qc_flag != "OK", ["sample", "qc_flag"]]
                    .set_index("sample").qc_flag.to_dict(),
    }
    with open(os.path.join(out, "qc_epa_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=2)

    print(f"mode: {mode} | samples: {len(df)}")
    print(f"fence: {fdesc.get('basis')} on {fdesc.get('n_fence_samples')} samples"
          + (f", excluding {', '.join(excl)} ({int((~df.in_fence).sum())} wells)" if excl else ""))
    for k, v in thr.items():
        if isinstance(v, pd.Series):
            vals = sorted({round(float(x), 4) for x in v.dropna()})
            print(f"  {k:14s} {vals} [{src[k]}]")
        else:
            print(f"  {k:14s} {_scalar(v)} [{src[k]}]")
    print("\nflags:")
    for f in ["OK"] + FLAG_ORDER:
        if f in counts:
            print(f"  {f:15s} {counts[f]}")
    print(f"\npass {summary['n_pass']} | fail {summary['n_fail']}")
    print(f"wrote {out}/qc_epa_metrics.csv, samples_pass.txt, samples_fail.txt, qc_epa_summary.json")


if __name__ == "__main__":
    main()
