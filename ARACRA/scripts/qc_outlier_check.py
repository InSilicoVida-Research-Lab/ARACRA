#!/usr/bin/env python3
# =============================================================================
#  Layer 1: Alignment QC
#  Reads STAR _Log.final.out or HISAT2 _align_summary.txt files and flags
#  samples whose uniquely mapped fraction is below a fixed floor
#  (--min_unique_pct, default 50%, the R-ODAF fraction-of-mapped-reads rule).
#  A fixed floor has no cap on how many samples it flags and does not move when
#  many samples are bad. A one-sided Q1 - k*IQR position is reported for
#  information only; samples that map unusually WELL are never flagged.
#  Writes outlier_flag.json for the QC review.
#
#  Usage: python3 qc_outlier_check.py --star_dir PATH --outdir PATH
#         [--aligner star|hisat2] [--min_unique_pct 50] [--iqr_k 3]
# =============================================================================

import re, json, math, argparse, sys
from pathlib import Path

def quantile_linear(sorted_vals, p):
    """Method-7 linear interpolation (numpy/R default)."""
    n = len(sorted_vals)
    if n == 0:
        return 0
    if n == 1:
        return sorted_vals[0]
    h = (n - 1) * p
    lo = int(math.floor(h))
    hi = min(lo + 1, n - 1)
    frac = h - lo
    return sorted_vals[lo] + frac * (sorted_vals[hi] - sorted_vals[lo])


def parse_star_log(path):
    """Parse STAR _Log.final.out file."""
    pats = {
        "pct_unique":    r"Uniquely mapped reads %\s*\|\s*([\d.]+)%",
        "pct_multi":     r"% of reads mapped to multiple loci\s*\|\s*([\d.]+)%",
        "pct_too_short": r"% of reads unmapped: too short\s*\|\s*([\d.]+)%",
        "total_reads":   r"Number of input reads\s*\|\s*(\d+)",
    }
    try:
        txt = open(path).read()
    except Exception as e:
        print(f"  WARNING: Cannot read {path}: {e}", file=sys.stderr)
        return None

    result = {}
    for k, p in pats.items():
        m = re.search(p, txt)
        if m:
            result[k] = float(m.group(1))

    if "pct_unique" not in result:
        print(f"  WARNING: Could not parse mapping rate from {path.name} "
              f"(file may be truncated or malformed)", file=sys.stderr)
        return None

    return result


def parse_hisat2_log(path):
    """Parse HISAT2 _align_summary.txt file."""
    try:
        txt = open(path).read()
    except Exception as e:
        print(f"  WARNING: Cannot read {path}: {e}", file=sys.stderr)
        return None

    result = {}

    # Total reads
    m = re.search(r"(\d+) reads; of these:", txt)
    if m:
        result["total_reads"] = float(m.group(1))

    if re.search(r"were paired; of these:", txt):
        # Paired-end: use the concordant-pair lines. The plain "aligned exactly 1
        # time" lines further down describe only the leftover mates of unaligned
        # pairs, so matching those would give a meaningless rate.
        m = re.search(r"\(([\d.]+)%\) aligned concordantly exactly 1 time", txt)
        if m:
            result["pct_unique"] = float(m.group(1))
        m2 = re.search(r"\(([\d.]+)%\) aligned concordantly >1 times", txt)
        if m2:
            result["pct_multi"] = float(m2.group(1))
    else:
        # Single-end: aligned exactly 1 time (uniquely) / >1 times
        m = re.search(r"(\d+) \(([\d.]+)%\) aligned exactly 1 time", txt)
        if m:
            result["pct_unique"] = float(m.group(2))
        m2 = re.search(r"(\d+) \(([\d.]+)%\) aligned >1 times", txt)
        if m2:
            result["pct_multi"] = float(m2.group(2))

    # Fallback: overall alignment rate
    if "pct_unique" not in result:
        m = re.search(r"([\d.]+)% overall alignment rate", txt)
        if m:
            result["pct_unique"] = float(m.group(1))

    if "pct_unique" not in result:
        print(f"  WARNING: Could not parse alignment rate from {path.name} "
              f"(file may be truncated or malformed)", file=sys.stderr)
        return None

    return result


def iqr_low(vals, k=3.0):
    """Lower Tukey fence Q1 - k*IQR (informational). None if too few samples."""
    if len(vals) < 4:
        return None
    sv = sorted(vals)
    q1 = quantile_linear(sv, 0.25)
    q3 = quantile_linear(sv, 0.75)
    return q1 - k * (q3 - q1)


def main(star_dir, outdir, aligner="star", min_unique_pct=50.0, iqr_k=3.0):
    sd = Path(star_dir)
    od = Path(outdir)
    od.mkdir(parents=True, exist_ok=True)

    # Discover log files based on aligner
    if aligner == "hisat2":
        logs = sorted(sd.glob("*_align_summary.txt"))
        if not logs:
            logs = sorted(sd.glob("**/*_align_summary.txt"))
        suffix = "_align_summary.txt"
        parse_fn = parse_hisat2_log
    else:
        logs = sorted(sd.glob("*_Log.final.out"))
        if not logs:
            logs = sorted(sd.glob("**/*_Log.final.out"))
        suffix = "_Log.final.out"
        parse_fn = parse_star_log

    if not logs:
        (od / "outlier_flag.json").write_text(json.dumps({
            "layer": "alignment", "status": "no_logs",
            "aligner": aligner, "samples": [], "flagged": []
        }, indent=2))
        print(f"No {aligner.upper()} logs found in {star_dir}")
        return

    # Parse all logs — warn on failures instead of silently skipping
    samples = []
    skipped = []
    for lf in logs:
        m = parse_fn(lf)
        if m is not None and "pct_unique" in m:
            samples.append({"sample": lf.name.replace(suffix, ""), **m})
        else:
            skipped.append(lf.name.replace(suffix, ""))

    if skipped:
        print(f"  WARNING: Skipped {len(skipped)} sample(s) with unparseable logs: "
              f"{', '.join(skipped)}", file=sys.stderr)

    if not samples:
        (od / "outlier_flag.json").write_text(json.dumps({
            "layer": "alignment", "status": "no_parseable_logs",
            "aligner": aligner, "skipped": skipped, "samples": [], "flagged": []
        }, indent=2))
        print("No parseable alignment logs")
        return

    names = [s["sample"] for s in samples]
    rates = [s["pct_unique"] for s in samples]
    libs = [s.get("total_reads", 0) / 1e6 for s in samples]
    mu = sum(rates) / len(rates)
    std_r = (math.sqrt(sum((r - mu) ** 2 for r in rates) / (len(rates) - 1))
             if len(rates) > 1 else 0)
    fence = iqr_low(rates, iqr_k)

    report = []
    for s, r, lib in zip(names, rates, libs):
        sd2 = next(x for x in samples if x["sample"] == s)
        below = r < min_unique_pct
        report.append({
            "sample":            s,
            "pct_unique":        round(r, 2),
            "total_reads_M":     round(lib, 2),
            "pct_multi":         round(sd2.get("pct_multi", 0), 2),
            "pct_too_short":     round(sd2.get("pct_too_short", 0), 2),
            "below_floor":       below,
            "iqr_flag":          fence is not None and r < fence,   # information only
            "confirmed_outlier": below,
        })

    flagged = [s["sample"] for s in report if s["confirmed_outlier"]]
    result = {
        "layer":          "alignment",
        "aligner":        aligner,
        "status":         "outliers_found" if flagged else "all_pass",
        "n_samples":      len(samples),
        "skipped":        skipped,
        "mean_mapping":   round(mu, 2),
        "std_mapping":    round(std_r, 2),
        "min_unique_pct": min_unique_pct,
        "iqr_k":          iqr_k,
        "iqr_low_fence":  None if fence is None else round(fence, 2),
        "samples":        report,
        "flagged":        flagged,
    }
    (od / "outlier_flag.json").write_text(json.dumps(result, indent=2))
    print(f"Alignment QC: {len(samples)} samples, mean={mu:.1f}%, "
          f"floor={min_unique_pct}%, flagged={len(flagged)}")
    if skipped:
        print(f"  Skipped (unparseable): {', '.join(skipped)}")
    for s in report:
        if s["confirmed_outlier"]:
            print(f"  BELOW FLOOR: {s['sample']}  {s['pct_unique']}% uniquely mapped")
    print(f"Report: {od}/outlier_flag.json")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(
        description="Alignment QC outlier detection (Layer 1)")
    ap.add_argument("--star_dir", required=True,
                    help="Directory containing alignment log files")
    ap.add_argument("--outdir", required=True,
                    help="Output directory for outlier_flag.json")
    ap.add_argument("--aligner", default="star", choices=["star", "hisat2"],
                    help="Aligner type (default: star)")
    ap.add_argument("--min_unique_pct", type=float, default=50.0,
                    help="Flag samples with fewer uniquely mapped reads than this %% (default 50)")
    ap.add_argument("--iqr_k", type=float, default=3.0,
                    help="IQR multiplier for the informational lower fence (default 3)")
    a = ap.parse_args()
    main(a.star_dir, a.outdir, a.aligner, a.min_unique_pct, a.iqr_k)
