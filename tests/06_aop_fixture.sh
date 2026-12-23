#!/usr/bin/env bash
# =============================================================================
#  06_aop_fixture.sh — end-to-end synthetic check of ARACRA/scripts/run_aop.R
#  (requires only optparse + jsonlite in R; skips gracefully if unavailable).
# =============================================================================
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "${HERE}/.." && pwd)"
APP="${ROOT}/ARACRA"
WORK="${HERE}/.out/aop_fixture"
source "${HERE}/lib/assert.sh"

section "Environment"
if ! need_tool Rscript; then
    skip "Rscript not installed"
    summary; exit 0
fi
MISSING_R=$(Rscript -e 'pkgs <- c("optparse","jsonlite"); cat(paste(pkgs[!sapply(pkgs, requireNamespace, quietly=TRUE)], collapse=" "))' 2>/dev/null)
if [ -n "$MISSING_R" ]; then
    skip "missing R packages for run_aop.R CLI test: ${MISSING_R}"
    summary; exit 0
fi
pass "optparse and jsonlite available"

rm -rf "$WORK"
mkdir -p "$WORK/deg" "$WORK/dr" "$WORK/out"

section "Generate synthetic multi-dose DE + DRomics fixture"
python3 - "$WORK" "$APP/aop_packs/dili_steatosis_cholestasis.aop.json" <<'PY'
import csv, json, pathlib, random, sys

work = pathlib.Path(sys.argv[1])
pack = json.loads(pathlib.Path(sys.argv[2]).read_text(encoding="utf-8"))
rng = random.Random(42)

node_genes = {nd["id"]: [g["gene_symbol"] for g in nd.get("genes", [])]
              for nd in pack["nodes"] if nd.get("transcriptomic_measurable")}
all_pack_genes = sorted({g for gs in node_genes.values() for g in gs})
bg_genes = [f"BG_{i:04d}" for i in range(400)]
universe = all_pack_genes + bg_genes

# Dose progression: MIE_LXR_SREBF1 activates strongly at 1 & 10 uM, stress at 10 uM only
doses = [(0.1, "Treated_0p1uM"), (1.0, "Treated_1uM"), (10.0, "Treated_10uM")]
manifest = []
for dose, cid in doses:
    fn = f"Dose_Full_{cid}.csv"
    with (work / "deg" / fn).open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["ensembl_id", "gene_symbol", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"])
        for g in universe:
            z = rng.gauss(0, 1)
            if g in node_genes["MIE_LXR_SREBF1"] and dose >= 1.0:
                z += 4.0
            if g in node_genes["KE_DNL_LIPOGENESIS"] and dose >= 1.0:
                z += 3.0
            if g in node_genes["KE_ER_STRESS_UPR"] and dose >= 10.0:
                z += 3.5
            p = max(1e-12, min(1.0, 2.0 * (1.0 - 0.5 * (1.0 + __import__("math").erf(abs(z) / (2 ** 0.5))))))
            w.writerow(["", g, 100.0, round(z * 0.4, 4), 0.2, round(z, 4), p, "" if p > 0.2 else p])
    manifest.append({
        "contrast_id": cid, "group": cid, "dose": dose, "dose_label": f"{dose} uM",
        "file": fn, "full_file": fn, "n_treated": 3, "n_control": 3, "n_genes_tested": len(universe),
    })

(work / "deg" / "analysis_summary.json").write_text(json.dumps({"dose_contrasts": manifest}, indent=2))

# Planted BMD progression: MIE (~0.5 uM) -> KE_DNL (~2.0 uM) -> Stress (~15.0 uM)
with (work / "dr" / "tested_genes.csv").open("w", newline="") as f:
    w = csv.writer(f); w.writerow(["ensembl_id", "gene_symbol"])
    for g in universe:
        w.writerow(["", g])

with (work / "dr" / "bmd_results.csv").open("w", newline="") as f:
    w = csv.writer(f); w.writerow(["id", "gene_symbol", "BMD.zSD", "ratio_pass", "BMDL", "BMDU"])
    seen_bmd = set()
    def emit_unique(genes, center):
        for g in genes:
            if g in seen_bmd:
                continue
            seen_bmd.add(g)
            b = round(center * rng.uniform(0.85, 1.15), 4)
            w.writerow([g, g, b, "TRUE", "", ""])
    mie_set = set(node_genes["MIE_LXR_SREBF1"])
    dnl_only = [g for g in node_genes["KE_DNL_LIPOGENESIS"] if g not in mie_set]
    shared_md = [g for g in node_genes["KE_DNL_LIPOGENESIS"] if g in mie_set]
    mie_only = [g for g in node_genes["MIE_LXR_SREBF1"] if g not in set(node_genes["KE_DNL_LIPOGENESIS"])]
    emit_unique(mie_only[:10], 0.5)
    emit_unique(shared_md[:4], 0.8)
    emit_unique(dnl_only[:12], 2.0)
    emit_unique(node_genes["KE_ER_STRESS_UPR"][:10], 15.0)
    emit_unique(node_genes["KE_APOPTOSIS"][:10], 18.0)

(work / "dr" / "dromics_summary.json").write_text(json.dumps({"tested_doses": [0, 0.1, 1.0, 10.0, 30.0]}))

# Single-contrast DE dir + UTF-8 BOM external DE table for extra CLI checks
(work / "deg_single").mkdir(exist_ok=True)
(work / "deg_single" / "All_Results_Full.csv").write_text(
    (work / "deg" / "Dose_Full_Treated_1uM.csv").read_text(encoding="utf-8"),
    encoding="utf-8",
)
(work / "external_bom.csv").write_bytes(
    b"\xef\xbb\xbf" + (work / "deg" / "Dose_Full_Treated_10uM.csv").read_bytes()
)
PY
pass "synthetic fixture generated"

section "Run run_aop.R"
assert_ok "run_aop.R exits 0" \
    Rscript "${APP}/scripts/run_aop.R" \
        --pack "${APP}/aop_packs/dili_steatosis_cholestasis.aop.json" \
        --deg_dir "${WORK}/deg" \
        --dromics_dir "${WORK}/dr" \
        --outdir "${WORK}/out" \
        --n_boot 200 --seed 42

for f in aop_summary.json aop_ke_activity.csv aop_branch_activity.csv aop_ke_overlap.csv \
         aop_ke_bmd_summary.csv aop_ker_concordance.csv aop_specificity_margin.csv \
         aop_ke_dose_heatmap.png aop_ke_bmd_forest.png; do
    assert_ok "output exists: ${f}" test -s "${WORK}/out/${f}"
done

python3 - "${WORK}/out/aop_summary.json" <<'PY'
import json, sys
obj = json.loads(open(sys.argv[1]).read())
assert obj["de_performed"] is True
assert obj["bmd_performed"] is True
assert obj["n_kers_concordant"] >= 1, obj
assert obj["n_branches_selective"] >= 1, obj
assert isinstance(obj["doses"], list) and len(obj["doses"]) == 3, obj
print("  verified concordant KERs:", obj["n_kers_concordant"], "selective branches:", obj["n_branches_selective"])
PY
[ $? -eq 0 ] && pass "planted concordance & selective branch recovered" || fail "planted concordance & selective branch recovered"

assert_ok "run_aop.R single-contrast deg_dir exits 0" \
    Rscript "${APP}/scripts/run_aop.R" \
        --pack "${APP}/aop_packs/dili_steatosis_cholestasis.aop.json" \
        --deg_dir "${WORK}/deg_single" \
        --outdir "${WORK}/out_single"
python3 - "${WORK}/out_single/aop_summary.json" <<'PY'
import json, sys
obj = json.loads(open(sys.argv[1]).read())
assert isinstance(obj["doses"], list) and len(obj["doses"]) == 1, obj
PY
[ $? -eq 0 ] && pass "single-contrast doses serialized as JSON array" || fail "single-contrast doses serialized as JSON array"

assert_ok "run_aop.R UTF-8 BOM external_de exits 0" \
    Rscript "${APP}/scripts/run_aop.R" \
        --pack "${APP}/aop_packs/dili_steatosis_cholestasis.aop.json" \
        --external_de "${WORK}/external_bom.csv" \
        --outdir "${WORK}/out_ext"

# New-M1: re-running without --dromics_dir cleans stale BMD outputs from --outdir
mkdir -p "${WORK}/out_stale"
printf "node_id,n_bmd\nSTALE,1\n" > "${WORK}/out_stale/aop_ke_bmd_summary.csv"
printf "stale" > "${WORK}/out_stale/aop_ke_bmd_forest.png"
assert_ok "run_aop.R re-run clears stale BMD outputs" \
    Rscript "${APP}/scripts/run_aop.R" \
        --pack "${APP}/aop_packs/dili_steatosis_cholestasis.aop.json" \
        --deg_dir "${WORK}/deg_single" \
        --outdir "${WORK}/out_stale"
python3 - "${WORK}/out_stale" <<'PY'
import json, sys
from pathlib import Path
out = Path(sys.argv[1])
assert not (out / "aop_ke_bmd_summary.csv").exists(), "stale aop_ke_bmd_summary.csv survived"
assert not (out / "aop_ke_bmd_forest.png").exists(), "stale aop_ke_bmd_forest.png survived"
obj = json.loads((out / "aop_summary.json").read_text())
assert obj["bmd_performed"] is False, obj
PY
[ $? -eq 0 ] && pass "stale BMD CSV/PNG deleted on DE-only re-run" || fail "stale BMD CSV/PNG deleted on DE-only re-run"

summary
