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
import aop_helpers  # noqa: E402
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


# ── aop_helpers.py ───────────────────────────────────────────────────────────
class AopHelpersTests(unittest.TestCase):
    def test_bundled_packs_list_and_validate(self):
        packs = aop_helpers.list_aop_packs(APP / "aop_packs")
        ids = {p["pack_id"] for p in packs}
        self.assertIn("dili_steatosis_cholestasis", ids)
        self.assertIn("t4gentox_demuynck2026_compat", ids)
        for p in packs:
            data = json.loads(p["path"].read_text(encoding="utf-8"))
            ok, errs, _, topo = aop_helpers.validate_aop_pack(data)
            self.assertTrue(ok, f"{p['pack_id']} failed: {errs}")
            self.assertEqual(data["genes_sha256"], aop_helpers.compute_pack_genes_sha256(data))
            self.assertTrue(topo)

    def test_validate_rejects_cycle_and_missing_edge_target(self):
        cyclic = {
            "schema_version": "1.0", "pack_id": "cyc", "title": "Cycle",
            "endpoint_category": "Test",
            "branches": [{"id": "B1", "label": "B1"}],
            "nodes": [
                {"id": "A", "label": "A", "node_type": "MIE", "branch_id": "B1",
                 "layer_role": "specific_mechanism", "transcriptomic_measurable": False, "genes": []},
                {"id": "B", "label": "B", "node_type": "KE", "branch_id": "B1",
                 "layer_role": "specific_mechanism", "transcriptomic_measurable": False, "genes": []},
            ],
            "edges": [
                {"source": "A", "target": "B", "relationship": "leads_to"},
                {"source": "B", "target": "A", "relationship": "leads_to"},
            ],
        }
        ok, errs, _, _ = aop_helpers.validate_aop_pack(cyclic)
        self.assertFalse(ok)
        self.assertTrue(any("cycle" in e.lower() for e in errs))

        bad_edge = dict(cyclic, edges=[{"source": "A", "target": "MISSING", "relationship": "leads_to"}])
        ok2, errs2, _, _ = aop_helpers.validate_aop_pack(bad_edge)
        self.assertFalse(ok2)
        self.assertTrue(any("MISSING" in e for e in errs2))

        # H5: malformed branches, None/empty pack_id, and missing branch label must fail cleanly
        bad_meta = {
            "schema_version": "1.0", "pack_id": None, "title": "T", "endpoint_category": "C",
            "branches": ["B1"], "nodes": [], "edges": [],
        }
        ok3, errs3, _, _ = aop_helpers.validate_aop_pack(bad_meta)
        self.assertFalse(ok3)
        self.assertTrue(any("pack_id" in e for e in errs3))
        self.assertTrue(any("object" in e.lower() for e in errs3))

        no_lbl = dict(cyclic, edges=[], branches=[{"id": "B1"}])
        ok4, errs4, _, _ = aop_helpers.validate_aop_pack(no_lbl)
        self.assertFalse(ok4)
        self.assertTrue(any("label" in e.lower() for e in errs4))

    def test_parse_gmt_and_gene_table_packs(self):
        gmt = "SET_ALPHA\tdesc\tTP53\tCDKN1A\tMDM2\tBAX\tBBC3\n"
        pk = aop_helpers.parse_gmt_to_pack(gmt, pack_id="gmt_test", title="GMT Test")
        ok, errs, _, _ = aop_helpers.validate_aop_pack(pk)
        self.assertTrue(ok, errs)
        self.assertEqual(pk["nodes"][0]["binding_type"], "membership")

        tsv = "node_id\tgene_symbol\tbranch_id\tweight\nFXR\tNR0B2\tCHOL\t1\nFXR\tFGF19\tCHOL\t1\nFXR\tCYP7A1\tCHOL\t-1\nFXR\tCYP8B1\tCHOL\t-1\nFXR\tSLC10A1\tCHOL\t-1\n"
        pk2 = aop_helpers.parse_gene_table_to_pack(tsv, pack_id="tbl_test")
        ok2, errs2, _, _ = aop_helpers.validate_aop_pack(pk2)
        self.assertTrue(ok2, errs2)
        self.assertEqual(pk2["nodes"][0]["binding_type"], "regulon")

        # M4: colliding sanitized node IDs + positive non-unit weights preserved as response_signature
        tsv_m4 = (
            "node_id\tgene_symbol\tweight\n"
            "DNA Repair (BER)\tOGG1\t2.4\n"
            "DNA Repair [BER]\tAPEX1\t1.5\n"
        )
        pk3 = aop_helpers.parse_gene_table_to_pack(tsv_m4, pack_id="m4_test")
        ok3, errs3, _, _ = aop_helpers.validate_aop_pack(pk3)
        self.assertTrue(ok3, errs3)
        self.assertEqual(len({n["id"] for n in pk3["nodes"]}), 2)
        self.assertEqual(pk3["nodes"][0]["binding_type"], "response_signature")

        # M4: safe_pack_dirname avoids 32-char prefix collisions
        d1 = aop_helpers.safe_pack_dirname("a" * 40 + "_variant_alpha")
        d2 = aop_helpers.safe_pack_dirname("a" * 40 + "_variant_beta")
        self.assertNotEqual(d1, d2)
        self.assertLessEqual(len(d1), 64)

    def test_build_aop_dot_escapes_and_colors(self):
        pk = {
            "schema_version": "1.0", "pack_id": "d", "title": "D", "endpoint_category": "T",
            "branches": [{"id": "B1", "label": 'Branch "1"', "color": "#2563eb"}],
            "nodes": [
                {"id": "M1", "label": 'Direct "Binding"', "node_type": "MIE", "branch_id": "B1",
                 "layer_role": "specific_mechanism", "transcriptomic_measurable": False, "genes": []},
                {"id": "K1", "label": "KE One", "node_type": "KE", "branch_id": "B1",
                 "layer_role": "specific_mechanism", "transcriptomic_measurable": True, "binding_type": "membership",
                 "genes": [{"gene_symbol": f"G{i}"} for i in range(6)]},
                {"id": "K2", "label": "KE Two", "node_type": "KE", "branch_id": "B1",
                 "layer_role": "specific_mechanism", "transcriptomic_measurable": True, "binding_type": "membership",
                 "genes": [{"gene_symbol": f"H{i}"} for i in range(6)]},
            ],
            "edges": [
                {"source": "M1", "target": "K1", "relationship": "leads_to"},
                {"source": "K1", "target": "K2", "relationship": "leads_to"},
            ],
        }
        dot = aop_helpers.build_aop_dot(
            pk,
            ke_activity_rows=[
                {"contrast_id": "C1", "node_id": "K1", "assessable": True, "delta": 2.4, "padj": 0.001},
                {"contrast_id": "C1", "node_id": "K2", "assessable": True, "delta": -1.2, "padj": 0.2},
            ],
            ker_rows=[{"source": "K1", "target": "K2", "status": "concordant", "delta_log10": 0.4}],
            selected_contrast="C1",
            color_mode="activity",
        )
        self.assertIn('Branch \\"1\\"', dot)
        self.assertIn("dashed", dot)
        self.assertIn("concordant", dot)
        self.assertIn("#15803d", dot)

        # H1: float('nan') never renders literal 'nan', and bmd mode never falls through to activity
        dot_bmd_empty = aop_helpers.build_aop_dot(
            pk,
            ke_activity_rows=[
                {"contrast_id": "C1", "node_id": "K1", "assessable": True, "delta": 2.4, "padj": float("nan")},
            ],
            ke_bmd_rows=[],
            ker_rows=[{"source": "K1", "target": "K2", "status": "concordant", "delta_log10": float("nan")}],
            selected_contrast="C1",
            color_mode="bmd",
        )
        self.assertNotIn("nan", dot_bmd_empty.lower())
        self.assertIn("(no BMD data)", dot_bmd_empty)
        self.assertNotIn("Δ=+2.40", dot_bmd_empty)

        dot_act_nan = aop_helpers.build_aop_dot(
            pk,
            ke_activity_rows=[
                {"contrast_id": "C1", "node_id": "K1", "assessable": True, "delta": 2.4, "padj": float("nan")},
            ],
            selected_contrast="C1",
            color_mode="activity",
        )
        self.assertNotIn("padj=nan", dot_act_nan.lower())

    def test_pair_deg_and_dromics_runs(self):
        runs = [
            {"name": "BPA_vs_Control_20261223_101502_4a9f", "has_deg": True, "has_dromics": False},
            {"name": "BPA_vs_Control_20261223_101844_c71b_dromics", "has_deg": False, "has_dromics": True},
            {"name": "BPS_both", "has_deg": True, "has_dromics": True},
        ]
        deg, dr, sug = aop_helpers.pair_deg_and_dromics_runs(runs)
        self.assertEqual(len(deg), 2)
        self.assertEqual(len(dr), 2)
        self.assertEqual(
            sug["BPA_vs_Control_20261223_101502_4a9f"],
            "BPA_vs_Control_20261223_101844_c71b_dromics",
        )
        self.assertEqual(sug["BPS_both"], "BPS_both")

    def test_null_gene_symbol_edges_and_cache_mismatch(self):
        base = {
            "schema_version": "1.0",
            "pack_id": "t_guards",
            "title": "Guards",
            "endpoint_category": "Test",
            "branches": [{"id": "B1", "label": "Branch 1"}],
            "nodes": [
                {
                    "id": "K1", "label": "KE 1", "node_type": "KE", "branch_id": "B1",
                    "layer_role": "specific_mechanism", "transcriptomic_measurable": True,
                    "binding_type": "membership",
                    "genes": [{"gene_symbol": None}, {"gene_symbol": "TP53"}],
                },
                {
                    "id": "K2", "label": "KE 2", "node_type": "KE", "branch_id": "B1",
                    "layer_role": "specific_mechanism", "transcriptomic_measurable": True,
                    "binding_type": "membership",
                    "genes": [{"gene_symbol": 123}],
                },
            ],
            "edges": None,
        }
        # New-M3: null / non-string gene_symbol rejected; hash ignores non-string entries
        ok, errs, _, _ = aop_helpers.validate_aop_pack(base)
        self.assertFalse(ok)
        self.assertTrue(any("missing 'gene_symbol'" in e for e in errs), errs)
        self.assertTrue(any("'edges' must be a list" in e for e in errs), errs)

        pk_only_tp53 = dict(base, nodes=[
            dict(base["nodes"][0], genes=[{"gene_symbol": "TP53"}]),
            dict(base["nodes"][1], genes=[]),
        ], edges=[])
        self.assertEqual(
            aop_helpers.compute_pack_genes_sha256(base),
            aop_helpers.compute_pack_genes_sha256(pk_only_tp53),
        )

        # New-L2: edges={} rejected; relationship=null treated as leads_to for cycle detection
        pk_bad_edges = dict(pk_only_tp53, edges={})
        ok_e, errs_e, _, _ = aop_helpers.validate_aop_pack(pk_bad_edges)
        self.assertFalse(ok_e)
        self.assertTrue(any("'edges' must be a list" in e for e in errs_e), errs_e)

        pk_cycle = dict(pk_only_tp53, nodes=[
            dict(pk_only_tp53["nodes"][0], genes=[{"gene_symbol": f"G{i}"} for i in range(5)]),
            dict(pk_only_tp53["nodes"][1], genes=[{"gene_symbol": f"H{i}"} for i in range(5)]),
        ], edges=[
            {"source": "K1", "target": "K2", "relationship": None},
            {"source": "K2", "target": "K1", "relationship": "leads_to"},
        ])
        ok_c, errs_c, _, _ = aop_helpers.validate_aop_pack(pk_cycle)
        self.assertFalse(ok_c)
        self.assertTrue(any("cycle" in e.lower() for e in errs_c), errs_c)

        # New-L3: check_cached_summary_mismatch detects changed dromics_dir and rho
        summary = {
            "inputs": {"deg_dir": "/run/deg", "dromics_dir": "/run/dr_a"},
            "parameters": {"rho": 0.01, "min_ke_genes": 5, "min_ke_coverage": 50.0, "n_boot": 1000},
        }
        self.assertEqual(
            aop_helpers.check_cached_summary_mismatch(
                summary,
                expected_inputs={"deg_dir": "/run/deg", "dromics_dir": "/run/dr_a"},
                expected_params={"rho": 0.01, "min_ke_genes": 5, "min_ke_coverage": 50.0, "n_boot": 1000},
            ),
            [],
        )
        diffs = aop_helpers.check_cached_summary_mismatch(
            summary,
            expected_inputs={"deg_dir": "/run/deg", "dromics_dir": "/run/dr_b"},
            expected_params={"rho": 0.05, "min_ke_genes": 5, "min_ke_coverage": 50.0, "n_boot": 1000},
        )
        self.assertEqual(len(diffs), 2, diffs)
        self.assertTrue(any("DRomics dir changed" in d for d in diffs))
        self.assertTrue(any("rho" in d for d in diffs))


if __name__ == "__main__":
    unittest.main()
