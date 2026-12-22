"""
Unit tests for the Python helpers, the parsing scripts and the strandedness
shell block in main.nf. Standard library only:

    python3 -m unittest discover -s tests -p "test_*.py" -v

pandas and openpyxl tests skip when the package is not installed.
"""

import contextlib
import csv
import importlib.util
import io
import json
import os
import re
import subprocess
import sys
import tempfile
import unittest
import warnings
from pathlib import Path

sys.dont_write_bytecode = True      # keep __pycache__ out of the source tree

ROOT = Path(__file__).resolve().parent.parent
APP = ROOT / "ARACRA"
SCRIPTS = APP / "scripts"
sys.path[:0] = [str(APP), str(SCRIPTS)]

import app_helpers  # noqa: E402
import parse_metadata  # noqa: E402
import qc_outlier_check  # noqa: E402

HAS_PANDAS = importlib.util.find_spec("pandas") is not None
HAS_OPENPYXL = importlib.util.find_spec("openpyxl") is not None


class TempDirCase(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name)

    def write(self, name, text):
        path = self.tmp / name
        path.write_text(text, encoding="utf-8")
        return path

    def run_script(self, name, *args):
        return subprocess.run(
            [sys.executable, "-B", str(SCRIPTS / name), *map(str, args)],
            capture_output=True, text=True, cwd=self.tmp,
        )


# ── parse_metadata.py ────────────────────────────────────────────────────────
class ParseMetadataTests(TempDirCase):
    ROWS = [["Sample_Name", "Treatment", "Dose"],
            ["S1", "Control", "0"],
            ["S2", "Control", "0.0"],
            ["S3", "BPA", "1.5"]]

    def parse(self, path):
        out_ids, out_csv = self.tmp / "ids.txt", self.tmp / "out.csv"
        ids = parse_metadata.parse_metadata_file(path, out_ids, out_csv)
        with open(out_csv, newline="", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        self.assertEqual(out_ids.read_text().split(), ids)
        return ids, rows

    def test_csv_and_tsv_keep_zero_doses(self):
        for ext, sep in ((".csv", ","), (".tsv", "\t")):
            with self.subTest(ext=ext):
                text = "".join(sep.join(r) + "\n" for r in self.ROWS)
                ids, rows = self.parse(self.write("meta" + ext, text))
                self.assertEqual(ids, ["S1", "S2", "S3"])
                self.assertEqual([r["Dose"] for r in rows], ["0", "0.0", "1.5"])

    @unittest.skipUnless(HAS_OPENPYXL, "openpyxl not installed")
    def test_xlsx_keeps_numeric_zero_doses(self):
        import openpyxl
        wb = openpyxl.Workbook()
        for row in (self.ROWS[0], ["S1", "Control", 0], ["S2", "Control", 0.0],
                    ["S3", "BPA", 1.5]):
            wb.active.append(row)
        wb.save(self.tmp / "meta.xlsx")
        ids, rows = self.parse(self.tmp / "meta.xlsx")
        self.assertEqual(ids, ["S1", "S2", "S3"])
        for row in rows[:2]:
            self.assertNotEqual(row["Dose"], "")
            self.assertEqual(float(row["Dose"]), 0.0)

    def test_invalid_sample_ids_are_rejected(self):
        for bad in ("a b", "../evil", "-flag", ".", "a;id", ""):
            with self.subTest(sample_id=bad):
                self.assertFalse(parse_metadata.validate_sample_id(bad))
                # A second filled column keeps the empty-ID row from being blank.
                path = self.write("bad.csv", f'Sample_Name,Dose\n"{bad}",1\n')
                proc = self.run_script(
                    "parse_metadata.py", "--input", path,
                    "--out_ids", "ids.txt", "--out_csv", "out.csv")
                self.assertNotEqual(proc.returncode, 0, proc.stdout)
                self.assertIn("ERROR", proc.stderr)
                self.assertFalse((self.tmp / "ids.txt").exists())

    def test_duplicate_sample_ids_are_rejected(self):
        path = self.write("dup.csv", "Sample_Name,Dose\nS1,0\nS2,1\nS1,2\n")
        with self.assertRaisesRegex(ValueError, "Duplicate sample ID"):
            parse_metadata.parse_metadata_file(
                path, self.tmp / "ids.txt", self.tmp / "out.csv")
        self.assertFalse((self.tmp / "ids.txt").exists())

    def test_xls_branch_normalizes_int_ids_and_zero_dose(self):
        import types
        from unittest import mock

        class _FakeValues:
            def __init__(self, rows):
                self._rows = rows

            def tolist(self):
                return [list(r) for r in self._rows]

        class _FakeDF:
            def __init__(self, rows):
                self.values = _FakeValues(rows)

        fake_pd = types.SimpleNamespace(
            read_excel=lambda *a, **kw: _FakeDF([
                ("Sample_Name", "Treatment", "Dose"),
                (101.0, "Control", 0.0),
                ("S2", "BPA", 1.5),
            ])
        )
        xls_path = self.write("meta.xls", "placeholder")
        with mock.patch.dict(sys.modules, {"pandas": fake_pd}):
            ids, rows = self.parse(xls_path)
        self.assertEqual(ids, ["101", "S2"])
        self.assertEqual([r["Dose"] for r in rows], ["0.0", "1.5"])

    @unittest.skipUnless((ROOT / "metadata_input.csv").is_file(),
                         "metadata_input.csv not present")
    def test_repository_metadata_file(self):
        ids, rows = self.parse(ROOT / "metadata_input.csv")
        self.assertEqual(len(ids), 286)
        self.assertTrue(all(parse_metadata.validate_sample_id(i) for i in ids))
        dose = next(k for k in rows[0] if "dose" in k.lower())
        self.assertIn("0.0", {r[dose] for r in rows})
        with open(ROOT / "metadata_input.csv", newline="", encoding="utf-8-sig") as fh:
            source = [r[dose].strip() for r in csv.DictReader(fh)]
        self.assertEqual([r[dose] for r in rows], source)


# ── app_helpers.py ───────────────────────────────────────────────────────────
class AppHelperTests(TempDirCase):
    def test_validate_sample_id(self):
        for good in ("SRR123", "Sample_01.r1", "Ctrl-1"):
            self.assertTrue(app_helpers.validate_sample_id(good), good)
        for bad in ("", ".", "..", "a..b", "-flag", "a b", "../evil", "a/b", "a;id", "$(id)",
                    "a\n", None, 7):
            self.assertFalse(app_helpers.validate_sample_id(bad), repr(bad))

    def test_normalize_sample_name(self):
        cases = {
            "Sample_01_Aligned.sortedByCoord.out.bam": "Sample_01",
            "Sample_01_sorted.bam": "Sample_01",
            "/data/star/Sample_01_Aligned.sortedByCoord.out.bam": "Sample_01",
            "C:\\data\\Sample_01_sorted.bam": "Sample_01",
            "liver_SRR123456_rep1_sorted.bam": "SRR123456",
        }
        for column, expected in cases.items():
            with self.subTest(column=column):
                self.assertEqual(app_helpers.normalize_sample_name(column), expected)

    def test_sanitize_run_name(self):
        for hostile in ("../../etc/passwd", "..", "a/../b", "/abs", ""):
            clean = app_helpers.sanitize_run_name(hostile, add_timestamp=False)
            self.assertRegex(clean, r"\A[A-Za-z0-9_-]+\Z")
        self.assertEqual(
            len(app_helpers.sanitize_run_name("x" * 200, add_timestamp=False)), 32)
        first = app_helpers.sanitize_run_name("BPA")
        second = app_helpers.sanitize_run_name("BPA")
        self.assertRegex(first, r"\ABPA_\d{8}_\d{6}_[0-9a-f]{4}\Z")
        # The random suffix is 16 bits, so compare several draws, not just two.
        draws = {first, second} | {app_helpers.sanitize_run_name("BPA")
                                   for _ in range(8)}
        self.assertGreater(len(draws), 1)

    def test_is_safe_subpath(self):
        parent = self.tmp / "runs"
        parent.mkdir()
        safe = app_helpers.is_safe_subpath
        self.assertTrue(safe(parent / "a", parent))
        self.assertTrue(safe(parent / "a" / "b", parent))
        for bad in (parent, self.tmp, self.tmp / "runs_sibling",
                    self.tmp / "other", parent / "..", parent / "a" / ".." / ".."):
            self.assertFalse(safe(bad, parent), str(bad))

    def test_featurecounts_long_comment_line(self):
        comment = "# Program:featureCounts v2.0.6; Command:" + '"x" ' * 200
        self.assertGreater(len(comment), 600)
        text = (comment + "\n"
                "Geneid\tChr\tStart\tEnd\tStrand\tLength\ts.bam\n"
                "G1\t1\t1\t9\t+\t9\t5\n")
        self.assertEqual(app_helpers.detect_featurecounts_and_sep(text),
                         (True, "\t", 1))

    @unittest.skipUnless(HAS_PANDAS, "pandas not installed")
    def test_subset_for_comparison(self):
        import pandas as pd
        columns = {
            "HT_1_sorted.bam": "HT_1",
            "ST_2_Aligned.sortedByCoord.out.bam": "ST_2",
            "my custom sample": "my custom sample",
            "unrelated": None,
        }
        counts = pd.DataFrame({"gene_id": ["G1"],
                               **{c: [i] for i, c in enumerate(columns)}})
        meta = pd.DataFrame({
            "Sample_Name": ["HT_1", "ST_2", "my custom sample", "other"],
            "Treatment": ["BPA", "BPA", "Control", "Lead"],
        })
        sub, meta_sub = app_helpers.subset_for_comparison(counts, meta, "BPA", "Control")
        self.assertEqual(list(sub.columns), ["gene_id", "HT_1", "ST_2", "my custom sample"])
        self.assertEqual(sub.iloc[0].tolist(), ["G1", 0, 1, 2])
        self.assertEqual(list(meta_sub["Sample_Name"]), ["HT_1", "ST_2", "my custom sample"])

    def test_detect_completion_exit_code_wins(self):
        log = self.write("run.log", "❌ FAILED\n")
        code = self.write("exit_code", "0\n")
        self.assertEqual(app_helpers.detect_completion(log, code), "completed")
        log.write_text("✅ SUCCESS\n", encoding="utf-8")
        code.write_text("1\n")
        self.assertEqual(app_helpers.detect_completion(log, code), "failed")

    def test_detect_completion_from_log(self):
        missing = self.tmp / "exit_code"
        for text, expected in (
                ("✅ SUCCESS\nERROR ~ crashed\n", "failed"),
                ("✅ Cleanup complete\nStatus : FAILED\n", "failed"),
                ("Status : ✅ SUCCESS\n", "completed"),
                ("still running\n", None)):
            with self.subTest(text=text):
                log = self.write("run.log", text)
                self.assertEqual(app_helpers.detect_completion(log, missing), expected)

    def test_detect_completion_honours_offset(self):
        log = self.write("run.log", "ERROR ~ earlier launch\n")
        offset = log.stat().st_size
        self.assertIsNone(app_helpers.detect_completion(log, offset_bytes=offset))
        with open(log, "a", encoding="utf-8") as fh:
            fh.write("✅ SUCCESS\n")
        self.assertEqual(app_helpers.detect_completion(log, offset_bytes=offset),
                         "completed")
        self.assertEqual(app_helpers.detect_completion(log), "failed")

    def test_verify_pid_is_nextflow(self):
        for pid in (os.getpid(), 999_999_999, 1, 0, -5, None, "abc"):
            self.assertFalse(app_helpers.verify_pid_is_nextflow(pid), repr(pid))

    def test_esc(self):
        out = app_helpers.esc("<script>alert(\"x\" + 'y') && 1</script>")
        for raw in ("<", ">", '"', "'"):
            self.assertNotIn(raw, out)
        for entity in ("&lt;script&gt;", "&quot;", "&#x27;", "&amp;&amp;"):
            self.assertIn(entity, out)


# ── qc_outlier_check.py ──────────────────────────────────────────────────────
class QcOutlierTests(TempDirCase):
    def peers(self, n=8):
        """name -> (unique %, input reads, multi %), with a little spread."""
        return {f"P{i:02d}": (80 + (i % 5) * 0.5, 20_000_000 + i % 7 * 100_000,
                              5 + (i % 4) * 0.2) for i in range(n)}

    def run_qc(self, samples):
        logs = self.tmp / "logs"
        logs.mkdir()
        for name, (unique, reads, multi) in samples.items():
            (logs / f"{name}_Log.final.out").write_text(
                f"Number of input reads |\t{reads}\n"
                f"Uniquely mapped reads % |\t{unique}%\n"
                f"% of reads mapped to multiple loci |\t{multi}%\n")
        with contextlib.redirect_stdout(io.StringIO()):
            qc_outlier_check.main(logs, self.tmp / "out")
        result = json.loads((self.tmp / "out" / "outlier_flag.json").read_text())
        return result, {s["sample"]: s for s in result["samples"]}

    def test_high_unique_mapping_is_not_an_outlier(self):
        result, by_name = self.run_qc({**self.peers(), "HIGH": (99.0, 20_300_000, 5.2)})
        self.assertFalse(by_name["HIGH"]["confirmed_outlier"])
        self.assertEqual(result["flagged"], [])

    def test_low_unique_mapping_is_flagged(self):
        _, by_name = self.run_qc({**self.peers(), "LOW": (30.0, 20_300_000, 5.2)})
        self.assertTrue(by_name["LOW"]["confirmed_outlier"])
        self.assertIn("low_unique_mapping", by_name["LOW"]["outlier_reasons"])

    def test_near_empty_library_is_flagged(self):
        _, by_name = self.run_qc({**self.peers(), "EMPTY": (95.0, 100, 5.2)})
        self.assertTrue(by_name["EMPTY"]["confirmed_outlier"])
        self.assertIn("near_empty_library", by_name["EMPTY"]["outlier_reasons"])

    def test_high_multimapping_is_flagged(self):
        _, by_name = self.run_qc({**self.peers(), "MULTI": (80.5, 20_300_000, 45.0)})
        self.assertIn("high_multimapping", by_name["MULTI"]["outlier_reasons"])

    def test_large_batch_flags_every_blank_well(self):
        blanks = {f"B{i}": (2.0 + i, 50 + i, 5.0) for i in range(8)}
        result, _ = self.run_qc({**self.peers(50), **blanks})
        self.assertEqual(sorted(result["flagged"]), sorted(blanks))

    def test_grubbs_iterations_are_not_capped_at_five(self):
        # Each failure is 10x the next, so one is detectable per iteration.
        vals = [100 + (i % 5) for i in range(50)] + [10 ** k for k in range(4, 12)]
        names = [f"s{i}" for i in range(len(vals))]
        hits = qc_outlier_check.grubbs_test_iterative(vals, names)
        self.assertEqual({h["sample"] for h in hits}, set(names[50:]))


# ── TempO-Seq manifest and count aggregation ─────────────────────────────────
class TempoSeqTests(TempDirCase):
    MANIFEST = ("PROBE_NAME,GENE_SYMBOL,PROBE_SEQUENCE,ENSEMBL_GENE_ID\n"
                "TP53 probe 1,TP53,ACGTACGT,ENSG00000141510\n"
                "TP53 probe 2,TP53,TTGCAACG,ENSG00000141510\n"
                "EGFR  probe,EGFR,GGGCCCAA,ENSG00000146648\n"
                "EGFR_probe,DUP,AAAACCCC,ENSG00000000001\n")

    def build_mapping(self):
        manifest = self.write("manifest.csv", self.MANIFEST)
        proc = self.run_script("parse_temposeq_manifest.py",
                               "--manifest", manifest, "--outdir", "ref")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        return proc

    def aggregate(self, counts_by_sample):
        for sample, counts in counts_by_sample.items():
            lines = [f"{p}\t8\t{n}\t0" for p, n in counts.items()]
            self.write(f"{sample}_idxstats.tsv", "\n".join(lines + ["*\t0\t0\t3"]) + "\n")
        return self.run_script("temposeq_counts.py",
                               "--mapping", "ref/probe_to_gene.tsv",
                               "--counts_dir", ".", "--outfile", "genes.csv")

    def test_manifest_sanitizes_names_and_skips_duplicates(self):
        proc = self.build_mapping()
        headers = [ln[1:] for ln in (self.tmp / "ref/probes.fa").read_text().splitlines()
                   if ln.startswith(">")]
        self.assertEqual(headers, ["TP53_probe_1", "TP53_probe_2", "EGFR_probe"])
        self.assertIn("collides", proc.stderr)
        self.assertNotIn("DUP", (self.tmp / "ref/probe_to_gene.tsv").read_text())

    def test_sanitized_probes_match_and_multi_probe_genes_sum(self):
        self.build_mapping()
        proc = self.aggregate({
            "A": {"TP53_probe_1": 3, "TP53_probe_2": 4, "EGFR_probe": 5},
            "B": {"TP53_probe_1": 1, "TP53_probe_2": 0, "EGFR_probe": 2},
        })
        self.assertEqual(proc.returncode, 0, proc.stderr)
        with open(self.tmp / "genes.csv", newline="") as fh:
            rows = list(csv.reader(fh))
        self.assertEqual(rows, [["", "A", "B"],
                                ["ENSG00000141510", "7", "1"],
                                ["ENSG00000146648", "5", "2"]])

    def test_zero_assigned_reads_exits_1(self):
        self.build_mapping()
        proc = self.aggregate({"A": {"unknown": 9}, "B": {"TP53_probe_1": 0}})
        self.assertEqual(proc.returncode, 1, proc.stdout)
        self.assertIn("0 reads map", proc.stderr)
        self.assertFalse((self.tmp / "genes.csv").exists())


# ── INFER_STRANDEDNESS shell block from main.nf ──────────────────────────────
def render_strand_script(layout):
    """Turn the process script (a Groovy GString) into the bash Nextflow runs."""
    nf = (APP / "main.nf").read_text(encoding="utf-8")
    process = re.search(r"^process INFER_STRANDEDNESS \{.*?^\}", nf, re.M | re.S).group(0)
    body = re.search(r'"""\n(.*?)"""', process, re.S).group(1)
    values = {"sq(params.housekeeping_bed)": "'hk.bed'", "bam": "s.bam",
              "report": "'s_strandedness.txt'"}
    for name, pe, se in re.findall(
            r"def (\w+_lib)\s*=\s*params\.layout == 'PE' \? '(\w+)' : '(\w+)'", process):
        values[name] = pe if layout == "PE" else se
    # One pass: Groovy escapes (\$ and \\) become literals, ${...} interpolates.
    return re.sub(r"\\([\\$])|\$\{([^}]*)\}",
                  lambda m: m.group(1) or values[m.group(2)], body)


class StrandednessTests(TempDirCase):
    SE = ("This is SingleEnd Data\n"
          "Fraction of reads failed to determine: 0.0200\n"
          'Fraction of reads explained by "++,--": {fwd}\n'
          'Fraction of reads explained by "+-,-+": {rev}\n')
    PE = ("This is PairEnd Data\n"
          "Fraction of reads failed to determine: 0.0200\n"
          'Fraction of reads explained by "1++,1--,2+-,2-+": {fwd}\n'
          'Fraction of reads explained by "1+-,1-+,2++,2--": {rev}\n')

    def infer(self, layout, rseqc_output):
        bindir = self.tmp / "bin"
        bindir.mkdir(exist_ok=True)
        fixture = self.write("rseqc.txt", rseqc_output)
        stub = bindir / "infer_experiment.py"
        stub.write_text('#!/bin/sh\ncat "$RSEQC_FIXTURE"\n')
        stub.chmod(0o755)
        script = render_strand_script(layout)
        script += '\necho "RESULT $STRAND_FEATURECOUNTS $STRAND_SALMON"\n'
        env = {**os.environ, "RSEQC_FIXTURE": str(fixture),
               "PATH": f"{bindir}{os.pathsep}{os.environ['PATH']}"}
        return subprocess.run(["bash", "-ue", "-c", script], cwd=self.tmp,
                              env=env, capture_output=True, text=True)

    def check(self, layout, output, strand, libtype):
        proc = self.infer(layout, output)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(proc.stdout.split()[-3:], ["RESULT", strand, libtype])
        report = (self.tmp / "s_strandedness.txt").read_text()
        self.assertIn(f"featureCounts_strand={strand}\n", report)
        self.assertIn(f"salmon_libtype={libtype}\n", report)

    def test_single_end(self):
        for fwd, rev, strand, libtype in (("0.9500", "0.0300", "1", "SF"),
                                          ("0.0300", "0.9500", "2", "SR"),
                                          ("0.4900", "0.4900", "0", "U")):
            with self.subTest(libtype=libtype):
                self.check("SE", self.SE.format(fwd=fwd, rev=rev), strand, libtype)

    def test_paired_end(self):
        for fwd, rev, strand, libtype in (("0.9500", "0.0300", "1", "ISF"),
                                          ("0.0300", "0.9500", "2", "ISR"),
                                          ("0.4900", "0.4900", "0", "IU")):
            with self.subTest(libtype=libtype):
                self.check("PE", self.PE.format(fwd=fwd, rev=rev), strand, libtype)

    def test_zero_reads_is_unknown(self):
        self.check("SE", "Unknown Data type\n", "UNKNOWN", "U")
        self.check("PE", "Unknown Data type\n", "UNKNOWN", "IU")

    def test_garbage_fails(self):
        proc = self.infer("SE", "Traceback: something broke\n")
        self.assertNotEqual(proc.returncode, 0)
        self.assertNotIn("RESULT", proc.stdout)


if __name__ == "__main__":
    unittest.main()
