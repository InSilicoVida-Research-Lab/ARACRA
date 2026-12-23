# ARACRA — tests

Five tiers, ordered by cost. Nothing here installs anything, touches
`~/databases`, or writes outside `tests/.out/`.

```bash
bash tests/run_tests.sh              # tiers 1-2 + unit tests, seconds
bash tests/run_tests.sh --solve      # + tier 3    ~2-5 minutes
bash tests/run_tests.sh --fixture    # + tier 4    ~5 minutes
bash tests/run_tests.sh --pathway    # + tier 5    ~1-2 minutes
bash tests/run_tests.sh --all        # everything
bash tests/run_tests.sh --complexity # report only
```

**A `skip` is never a `pass`.** If a check could not run on this machine — no
Rscript, no conda, no network — it is reported as skipped and counted
separately. The suite is meant to be honest about what was actually verified,
not to look green.

---

## Tier 1 — `01_static.sh` (seconds, no dependencies)

Syntax, cross-file agreement, and regression guards against each defect
previously found in `main`: the stray `=1.10` redirect file, the doubled quote
in `nextflow.config`, the literal `~` that Groovy never expands, the hardcoded
`rtracklayer_1.66.0` tarball, the 8501/8502 port split, and the `.env` key that
`run_app.sh` wrote but the app needed.

The `.env` parity check is the useful one to keep: it parses the keys
`aracra_star_app.py` reads and the keys `lib/aracra_common.sh` writes, and fails
if they diverge. That class of bug is invisible until a user hits it.

Parameter parity fails the run, not just reports, when:

- `main.nf` passes a `--flag` to `run_qc_check.R`, `run_deseq2.R`,
  `run_dromics.R` or `run_enrichment.R` that the script's `make_option()` list
  does not define;
- `_build_params()` emits a key with no `params.<key>` in `main.nf` or
  `nextflow.config` (`run_star` is exempt as a legacy key);
- the `dr_criterion` default is not `AICc` in `main.nf`, `run_dromics.R` and
  the app.

It also guards that `run_app.sh` binds `127.0.0.1` unless `--lan` is given,
that `main.nf` never `deleteDir`s `ncbi/sra`, and that `run_dromics.R` does not
index `f$fits[[`.

**This tier and the unit tests are the ones to put in CI.** They need only bash
and Python.

## Python unit tests — `test_python_units.py`

```bash
python3 -m unittest discover -s tests -p "test_*.py" -v
```

`run_tests.sh` runs them after `01_static.sh`. They use the standard library's
`unittest`; the `pandas` and `openpyxl` cases skip when those are missing.

| area | covers |
| ---- | ------ |
| `parse_metadata.py` | CSV/TSV/XLSX, zero doses, unsafe sample IDs, the repository's `metadata_input.csv` |
| `app_helpers.py` | sample IDs and names, run names, path containment, featureCounts detection, comparison subsets, run completion, PID check, HTML escaping |
| `qc_outlier_check.py` | direction of each flag, near-empty wells, more than five Grubbs iterations |
| TempO-Seq scripts | probe-name sanitizing, duplicate probes, multi-probe sums, zero assigned reads |
| `INFER_STRANDEDNESS` | the shell block extracted from `main.nf`, run with a stub `infer_experiment.py` |

## Tier 2 — `02_preflight.sh` (seconds, no downloads)

Run this *before* `setup.sh`. Reports cores, RAM, disk, architecture and which
aligner will be chosen, then estimates what the install will cost in GB and
minutes. Finds in five seconds what would otherwise surface ninety minutes into
a failed install — most often insufficient disk, or arm64 hardware that needs
`dgx_install_branch` rather than `main`.

## Tier 3 — `03_solve.sh` (minutes, network, no install)

The most valuable check, because it tests the one thing about `setup.sh` that
cannot be verified by reading it: whether the version-constrained solve actually
resolves. Uses `--dry-run`, so it downloads no packages.

It also solves the R/Bioconductor spec (`r-base`, DESeq2, edgeR, sva,
`org.Hs.eg.db`) separately, so an R conflict is reported on its own.

It solves the pinned spec *and* the unpinned fallback. If the pinned one fails
you immediately know whether the version floors are the cause or the channels
are simply broken — and the floors live in one file,
`ARACRA/lib/aracra_common.sh`, so the fix is one line.

Requires conda or mamba on PATH; skips cleanly otherwise.

## Tier 4 — `04_fixture.sh` (minutes, needs the ARACRA env)

End-to-end statistics on a synthetic dataset, entering through **Direct Mode**
so no genome, index or aligner is needed. Runs the real `run_deseq2.R` and
`run_dromics.R`, not mocks.

```bash
conda activate ~/miniforge3/envs/test_ARACRA
bash tests/04_fixture.sh
```

`fixtures/make_fixture.py` builds 500 genes × 27 samples (8 half-log doses plus
vehicle, 3 replicates) from a **fixed seed**, so the count matrix is identical on
every machine. A change in output therefore means a change in the code, not
sampling noise.

Three gene classes are planted on purpose:

| class | n | purpose |
| ----- | - | ------- |
| `null` | 420 | no dose dependence — measures false positives |
| `responder` | 60 | Hill curves with BMDs inside the tested range |
| `low_mover` | 20 | responses steep enough to land **below** the lowest dose |

The `low_mover` genes exist specifically to trigger the NTP extrapolation flag.
The script runs DRomics twice, with `--bmd_extrap_filter FALSE` and `TRUE`, and
asserts that:

- with the filter **off**, `n_removed_extrap == 0` — the default must not have
  changed, because that is what reproduces published ARACRA runs;
- with the filter **on**, every flagged gene is actually removed;
- turning it on **raises** the rank25 tPOD rather than lowering it.

That third assertion is the regression test for the defect originally found on
BPA, where the extrapolation filter flagged but never removed.

## Tier 5 — `05_pathway_fixture.sh` (minutes, needs org.Hs.eg.db/GO.db)

The main fixture's gene IDs (`ENSG_RESP_0000` etc.) never match real GO/KEGG/
MSigDB annotations, so `run_dromics.R`'s pathway-level tPOD code — the part
that maps genes to gene sets, takes each set's median BMD, and reports the
single lowest one as the tPOD (NTP 2018's own stated method — verified
against [NTP Research Report 5](https://www.ncbi.nlm.nih.gov/books/NBK531562/))
— had never actually run in this suite. This tier uses real Ensembl IDs
(`fixtures/dump_real_pathway.R` picks one real, well-sized GO:BP term plus a
background sample) so it finally does, on two scenarios:

- **null** — no true signal anywhere. Informational: reports whatever tPOD
  (if any) the method turns up from pure chance, given hundreds of real gene
  sets get tested with no multiple-comparisons correction — the noise floor
  a real result should be judged against.
- **spike** — every gene in the chosen pathway gets an identical known-EC50
  response. Asserts the pathway is detected (present in the ranked output,
  high coverage, BMD near the true EC50) — but *not* that it wins the
  single-minimum contest, because a first real run already showed a 3-gene
  overlapping subset of the same spiked genes out-noise it and win instead.
  That is reproduced NTP-2018-faithful behavior (no correction for gene-set
  overlap), not a code defect — see the printed ranked table for a concrete
  example.

## Complexity — `complexity_report.py`

```bash
python3 tests/complexity_report.py          # human readable
python3 tests/complexity_report.py --json   # machine readable
```

Not a quality score. It answers: which files would a new maintainer have to
read, how many branch points does a run cross, how many knobs exist and are they
wired end to end, and what does the install actually cost.

Two findings worth acting on, as of this writing:

- **70% of the code sits in three files**, and `aracra_star_app.py` alone holds
  ~2,600 lines with ~500 branch points — far more than `main.nf` or
  `run_dromics.R`. The GUI, not the science, is the largest maintenance surface,
  and it is the least covered by these tests.
- **A full install is ~71 GB**; the leanest viable configuration
  (`--skip-index --skip-screen`) is ~26 GB. Worth stating in the manual, since
  the README's stated 100 GB minimum is the right number but the reason for it
  isn't obvious.

## Adding a check

Source `lib/assert.sh` and use `pass` / `fail` / `skip`, or the helpers
`assert_ok`, `assert_contains`, `assert_absent`, `need_tool`. Call `summary` at
the end; it sets the exit status. No framework, no install.
