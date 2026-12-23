"""
Streamlit UI module for ARACRA's generic multi-endpoint AOP Explorer (Tab 5).

Uses only Streamlit + pandas + pure-stdlib aop_helpers (zero extra dependencies).
Renders Graphviz DOT strings client-side via st.graphviz_chart() (static SVG, no
click callbacks) and R-generated PNG figures via st.image().
"""

from __future__ import annotations

import json
import subprocess
import tempfile
from datetime import datetime
from pathlib import Path

import pandas as pd
import streamlit as st

from aop_helpers import (
    build_aop_dot,
    check_cached_summary_mismatch,
    list_aop_packs,
    pair_deg_and_dromics_runs,
    parse_gene_table_to_pack,
    parse_gmt_to_pack,
    safe_pack_dirname,
    validate_aop_pack,
)
from app_helpers import is_safe_subpath, sanitize_run_name

EXPLORATORY_DISCLAIMER = (
    "**Exploratory Mechanistic Interpretation Only:** "
    "AOP Key Event (KE) activity scores, direct KER dose-concordance calls, and specificity margins "
    "are hypothesis-generating readouts based on curated transcriptomic gene sets and a fixed "
    "inter-gene correlation assumption (`rho`). They do **not** establish causal KE occurrence, "
    "confirm a shared mode of action, or provide regulatory hazard classification."
)


def _read_csv_records(path: Path) -> list[dict]:
    if not path.exists():
        return []
    try:
        df = pd.read_csv(path)
        return df.astype(object).where(pd.notnull(df), None).to_dict(orient="records")
    except Exception:
        return []


def _render_aop_outputs(
    out_dir: Path,
    pack_dict: dict,
    key_prefix: str,
    expected_inputs: dict | None = None,
    expected_params: dict | None = None,
):
    """Display cached or newly generated run_aop.R outputs."""
    sum_path = out_dir / "aop_summary.json"
    if not sum_path.exists():
        return
    try:
        summary = json.loads(sum_path.read_text(encoding="utf-8"))
    except Exception as e:
        st.warning(f"Could not read AOP summary JSON: {e}")
        return

    # Guard against stale/mismatched cached results rendered onto a different pack DAG
    if str(summary.get("pack_id", "")) != str(pack_dict.get("pack_id", "")):
        st.info(
            f"Cached results in `{out_dir.name}` belong to pack `{summary.get('pack_id')}`, "
            f"not `{pack_dict.get('pack_id')}`. Run AOP Analysis to score the selected pack."
        )
        return

    inp = summary.get("inputs") or {}
    prov_parts = [p for p in (inp.get("deg_dir"), inp.get("dromics_dir"), inp.get("external_de")) if p]
    if prov_parts:
        st.caption("Sources: " + " | ".join(prov_parts))

    mismatches = check_cached_summary_mismatch(summary, expected_inputs=expected_inputs, expected_params=expected_params)
    if mismatches:
        st.info(
            "Cached results differ from current selections ("
            + "; ".join(mismatches)
            + "). Click **▶ Run AOP Analysis** to refresh."
        )

    de_done = bool(summary.get("de_performed"))
    bmd_done = bool(summary.get("bmd_performed"))

    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Measurable KEs", f"{summary.get('n_nodes_measurable', 0)} / {summary.get('n_nodes_total', 0)}")
    c2.metric("Active (KE × Dose)", f"{summary.get('n_kes_active', 0)} / {summary.get('n_kes_assessable', 0)}")
    c3.metric("KER Concordant", f"{summary.get('n_kers_concordant', 0)}")
    c4.metric("Selective Branches", f"{summary.get('n_branches_selective', 0)}")

    ke_act_path = out_dir / "aop_ke_activity.csv"
    ke_bmd_path = out_dir / "aop_ke_bmd_summary.csv"
    ker_path = out_dir / "aop_ker_concordance.csv"
    br_path = out_dir / "aop_branch_activity.csv"
    sp_path = out_dir / "aop_specificity_margin.csv"
    ov_path = out_dir / "aop_ke_overlap.csv"

    ke_act_rows = _read_csv_records(ke_act_path) if de_done else []
    ke_bmd_rows = _read_csv_records(ke_bmd_path) if bmd_done else []
    ker_rows = _read_csv_records(ker_path) if bmd_done else []

    # ── AOP DAG Visualization (client-side DOT SVG; static, no click events) ──
    st.subheader("AOP Network Diagram")
    dc1, dc2 = st.columns([1, 2])
    color_mode = dc1.radio(
        "Color nodes by",
        ["activity", "bmd"],
        format_func=lambda m: "KE Activity (Δ)" if m == "activity" else "DRomics BMD Potency",
        horizontal=True,
        key=f"{key_prefix}_dot_mode",
    )
    selected_contrast = None
    if color_mode == "activity" and ke_act_rows:
        c_ids = list(dict.fromkeys(str(r.get("contrast_id")) for r in ke_act_rows if r.get("contrast_id")))
        if c_ids:
            selected_contrast = dc2.selectbox("Contrast / Dose", c_ids, key=f"{key_prefix}_dot_contrast")

    dot_str = build_aop_dot(
        pack_dict,
        ke_activity_rows=ke_act_rows,
        ke_bmd_rows=ke_bmd_rows,
        ker_rows=ker_rows,
        selected_contrast=selected_contrast,
        color_mode=color_mode,
    )
    st.graphviz_chart(dot_str, use_container_width=True)
    st.download_button(
        "⬇ Download DOT Graph",
        dot_str.encode("utf-8"),
        file_name=f"{summary.get('pack_id', 'aop')}.dot",
        mime="text/vnd.graphviz",
        key=f"{key_prefix}_dl_dot",
    )

    # ── R-generated PNG figures ──────────────────────────────────────────────
    hm_png = out_dir / "aop_ke_dose_heatmap.png"
    fp_png = out_dir / "aop_ke_bmd_forest.png"
    show_hm = de_done and hm_png.exists()
    show_fp = bmd_done and fp_png.exists()
    if show_hm or show_fp:
        pc1, pc2 = st.columns(2)
        if show_hm:
            pc1.image(str(hm_png), caption="KE Activity Across Contrasts / Doses", use_container_width=True)
        if show_fp:
            pc2.image(str(fp_png), caption="KE Median BMD Progression (Descriptive 95% CI)", use_container_width=True)

    # ── Result tables ────────────────────────────────────────────────────────
    table_specs = [
        ("Branch Summary (Union Test + k/n Active KEs)", br_path, True, de_done),
        ("Specificity Margin vs. Stress Union (log10 BMD)", sp_path, True, bmd_done),
        ("Key Event Activity (incl. rho = 0 / 0.01 / 0.05 Sensitivity)", ke_act_path, False, de_done),
        ("Key Event BMD Summary (ratio_pass genes)", ke_bmd_path, False, bmd_done),
        ("Direct Disjoint KER Dose-Concordance", ker_path, False, bmd_done),
        ("KE Gene Overlap Matrix (Jaccard)", ov_path, False, True),
    ]
    for title, fp, expanded, enabled in table_specs:
        if enabled and fp.exists():
            with st.expander(title, expanded=expanded):
                st.dataframe(pd.read_csv(fp), use_container_width=True, hide_index=True)

    # ── Downloads ────────────────────────────────────────────────────────────
    dl_candidates = [
        (sum_path, True),
        (br_path, de_done),
        (sp_path, bmd_done),
        (ke_act_path, de_done),
        (ke_bmd_path, bmd_done),
        (ker_path, bmd_done),
        (ov_path, True),
    ]
    dl_files = [p for p, enabled in dl_candidates if enabled and p.exists()]
    if dl_files:
        cols = st.columns(min(4, len(dl_files)))
        for idx, p in enumerate(dl_files):
            mime = "application/json" if p.suffix == ".json" else "text/csv"
            cols[idx % 4].download_button(
                f"⬇ {p.name}",
                p.read_bytes(),
                file_name=p.name,
                mime=mime,
                key=f"{key_prefix}_dl_{p.name}",
            )


def render_inline_aop_card(run_dir: Path):
    """Compact summary card rendered at the bottom of Tab 4 (Results)."""
    aop_root = Path(run_dir) / "aop_results"
    if not aop_root.exists():
        return
    summaries = sorted(aop_root.glob("*/aop_summary.json"))
    if not summaries:
        return
    with st.expander("🕸️ AOP Interpretation Summaries (Exploratory)", expanded=False):
        st.caption(EXPLORATORY_DISCLAIMER)
        rows = []
        for sp in summaries:
            try:
                obj = json.loads(sp.read_text(encoding="utf-8"))
                rows.append({
                    "Pack": obj.get("pack_title", obj.get("pack_id", sp.parent.name)),
                    "Active (KE×Dose)": f"{obj.get('n_kes_active', 0)}/{obj.get('n_kes_assessable', 0)}",
                    "KER Concordant": obj.get("n_kers_concordant", 0),
                    "KER Discordant": obj.get("n_kers_discordant", 0),
                    "Selective Branches": obj.get("n_branches_selective", 0),
                    "rho": (obj.get("parameters") or {}).get("rho"),
                })
            except Exception:
                continue
        if rows:
            st.dataframe(pd.DataFrame(rows), use_container_width=True, hide_index=True)


def render_aop_explorer_tab(outdir: str, pipeline_dir: Path, process_env_fn, runs: list[dict]):
    """Render Tab 5: Generic Multi-Endpoint AOP Explorer."""
    st.header("🕸️ AOP Explorer (Generic Multi-Endpoint)")
    st.warning(EXPLORATORY_DISCLAIMER)

    packs_dir = Path(pipeline_dir) / "aop_packs"
    bundled = list_aop_packs(packs_dir)

    col_src, col_pack = st.columns(2)

    deg_dir = ""
    dromics_dir = ""
    ext_upload = None
    target_parent = Path(outdir) / "aop_standalone"
    target_run_label = "standalone"

    with col_src:
        st.subheader("1. Data Source")
        data_mode = st.radio(
            "Input source",
            ["Completed ARACRA Run(s)", "Upload Standalone DE Table"],
            key="aop_data_mode",
            horizontal=True,
        )
        if data_mode == "Completed ARACRA Run(s)":
            deg_runs, dr_runs, suggested = pair_deg_and_dromics_runs(runs)
            deg_opts = ["(none)"] + [r["name"] for r in deg_runs]
            dr_opts = ["(none)"] + [r["name"] for r in dr_runs]
            sel_deg = st.selectbox("DESeq2 Run", deg_opts, key="aop_deg_run")
            # Explicitly sync DRomics pairing when DESeq2 selection changes, because
            # Streamlit ignores selectbox index= once the widget key exists in session_state.
            prev_deg = st.session_state.get("_aop_prev_deg_run")
            if prev_deg != sel_deg:
                st.session_state["_aop_prev_deg_run"] = sel_deg
                sug_dr = suggested.get(sel_deg, "(none)") if sel_deg != "(none)" else "(none)"
                st.session_state["aop_dr_run"] = sug_dr if sug_dr in dr_opts else "(none)"
            elif st.session_state.get("aop_dr_run") not in dr_opts:
                st.session_state["aop_dr_run"] = "(none)"
            sel_dr = st.selectbox(
                "DRomics Run (auto-pairs sibling _dromics / matching comparison)",
                dr_opts,
                key="aop_dr_run",
            )
            if sel_deg != "(none)":
                deg_match = next(r["path"] for r in deg_runs if r["name"] == sel_deg)
                deg_dir = str(deg_match / "deg_results")
                target_parent = deg_match / "aop_results"
                target_run_label = sel_deg
            if sel_dr != "(none)":
                dr_match = next(r["path"] for r in dr_runs if r["name"] == sel_dr)
                dromics_dir = str(dr_match / "dromics_results")
                if not deg_dir:
                    target_parent = dr_match / "aop_results"
                    target_run_label = sel_dr
        else:
            ext_upload = st.file_uploader(
                "Upload DE CSV/TSV (gene_symbol/ensembl_id, stat or log2FoldChange + pvalue)",
                type=["csv", "tsv", "txt"],
                key="aop_ext_de",
            )

    pack_dict = None
    pack_path_on_disk = None
    pack_ok = False

    with col_pack:
        st.subheader("2. AOP Pack")
        pack_mode = st.radio(
            "Pack source",
            ["Bundled Pack / Template", "Upload Custom Pack (.aop.json / .gmt / CSV)"],
            key="aop_pack_mode",
            horizontal=True,
        )
        if pack_mode == "Bundled Pack / Template":
            if not bundled:
                st.error(f"No bundled *.aop.json packs found in {packs_dir}.")
            else:
                labels = [
                    f"{p['title']} [{p['endpoint_category']}]" + (" (Template)" if p["is_template"] else "")
                    for p in bundled
                ]
                idx_p = st.selectbox("Select pack", range(len(labels)), format_func=lambda i: labels[i], key="aop_pack_sel")
                pack_path_on_disk = bundled[idx_p]["path"]
                try:
                    pack_dict = json.loads(pack_path_on_disk.read_text(encoding="utf-8"))
                except Exception as e:
                    st.error(f"Failed to read pack JSON: {e}")
        else:
            up_pack = st.file_uploader(
                "Upload .aop.json, .gmt, or CSV/TSV (node_id, gene_symbol[, branch_id, weight])",
                type=["json", "gmt", "csv", "tsv", "txt"],
                key="aop_custom_pack",
            )
            if up_pack is not None:
                raw = up_pack.getvalue().decode("utf-8", errors="replace")
                nm = up_pack.name.lower()
                try:
                    if nm.endswith(".json"):
                        pack_dict = json.loads(raw)
                    elif nm.endswith(".gmt"):
                        pack_dict = parse_gmt_to_pack(raw, pack_id=Path(up_pack.name).stem, title=up_pack.name)
                    else:
                        pack_dict = parse_gene_table_to_pack(raw, pack_id=Path(up_pack.name).stem, title=up_pack.name)
                except Exception as e:
                    st.error(f"Could not parse uploaded pack: {e}")

        if pack_dict is not None:
            pack_ok, p_errs, p_warns, _ = validate_aop_pack(pack_dict)
            if p_errs:
                for err in p_errs:
                    st.error(f"Pack validation error: {err}")
            for w in p_warns:
                st.caption(f"⚠ {w}")
            ad = pack_dict.get("applicability_domain")
            if isinstance(ad, dict) and ad:
                rec_raw = ad.get("recommended_models")
                caut_raw = ad.get("caution_models")
                rec_items = [str(x) for x in rec_raw] if isinstance(rec_raw, list) else ([str(rec_raw)] if rec_raw else [])
                caut_items = [str(x) for x in caut_raw] if isinstance(caut_raw, list) else ([str(caut_raw)] if caut_raw else [])
                rec = ", ".join(rec_items) or "unspecified"
                caut = ", ".join(caut_items)
                msg = f"Applicability guidance — Species: {ad.get('species', 'Homo sapiens')} | Recommended: {rec}"
                if caut:
                    msg += f" | Caution: {caut}"
                st.info(msg)

    with st.expander("Parameters (Competitive VIF-adjusted OLS / cameraPR)", expanded=False):
        p1, p2, p3, p4 = st.columns(4)
        rho_val = p1.number_input("Inter-gene rho", min_value=0.0, max_value=0.5, value=0.01, step=0.01, key="aop_rho")
        min_genes = p2.number_input("Min KE genes", min_value=3, max_value=50, value=5, step=1, key="aop_min_genes")
        min_cov = p3.number_input("Min KE coverage (%)", min_value=10.0, max_value=100.0, value=50.0, step=5.0, key="aop_min_cov")
        n_boot = p4.number_input("Bootstrap draws (BMD CI)", min_value=100, max_value=5000, value=1000, step=100, key="aop_nboot")

    can_run = pack_ok and (bool(deg_dir) or bool(dromics_dir) or ext_upload is not None)
    run_out_dir = None
    if pack_ok and target_run_label != "standalone":
        cand_dir = target_parent / safe_pack_dirname(pack_dict["pack_id"])
        if (cand_dir / "aop_summary.json").exists():
            run_out_dir = cand_dir

    if st.button("▶ Run AOP Analysis", type="primary", disabled=not can_run, key="aop_run_btn"):
        safe_pid = safe_pack_dirname(pack_dict["pack_id"])
        if target_run_label == "standalone":
            stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
            run_out_dir = target_parent / f"{stamp}_{safe_pid}"
        else:
            run_out_dir = target_parent / safe_pid

        if not is_safe_subpath(run_out_dir, Path(outdir)):
            st.error("Refusing to write AOP outputs outside the configured output directory.")
            return
        run_out_dir.mkdir(parents=True, exist_ok=True)

        with tempfile.TemporaryDirectory(prefix="aracra_aop_") as td:
            pack_arg = str(pack_path_on_disk) if pack_path_on_disk else str(Path(td) / f"{safe_pid}.aop.json")
            if not pack_path_on_disk:
                Path(pack_arg).write_text(json.dumps(pack_dict, indent=2), encoding="utf-8")

            cmd = [
                "Rscript", str(Path(pipeline_dir) / "scripts" / "run_aop.R"),
                "--pack", pack_arg,
                "--outdir", str(run_out_dir),
                "--rho", str(rho_val),
                "--min_ke_genes", str(int(min_genes)),
                "--min_ke_coverage", str(float(min_cov)),
                "--n_boot", str(int(n_boot)),
            ]
            if deg_dir:
                cmd += ["--deg_dir", deg_dir]
            if dromics_dir:
                cmd += ["--dromics_dir", dromics_dir]
            if ext_upload is not None:
                ext_path = Path(td) / "external_de.csv"
                ext_path.write_bytes(ext_upload.getvalue())
                cmd += ["--external_de", str(ext_path)]

            with st.spinner("Running generic AOP analysis..."):
                try:
                    res = subprocess.run(
                        cmd,
                        capture_output=True,
                        text=True,
                        timeout=300,
                        env=process_env_fn(),
                    )
                    if res.returncode != 0:
                        st.error(f"AOP analysis failed (exit code {res.returncode}).")
                        with st.expander("Error details"):
                            st.code((res.stderr or res.stdout or "No output")[-2500:])
                    else:
                        st.success(f"✔ AOP analysis complete ({pack_dict['pack_id']}).")
                        if target_run_label == "standalone":
                            st.session_state["aop_last_standalone"] = {
                                "outdir": str(run_out_dir),
                                "pack_id": str(pack_dict["pack_id"]),
                            }
                except subprocess.TimeoutExpired:
                    st.error("AOP analysis timed out after 5 minutes.")
                except FileNotFoundError:
                    st.error("Rscript not found. Check that R is installed and in PATH.")
                except Exception as e:
                    st.error(f"AOP analysis error: {e}")

    # Show cached per-run result in run mode, or last matching standalone upload result
    show_dir = run_out_dir
    if target_run_label == "standalone" and show_dir is None and pack_dict is not None:
        last_sa = st.session_state.get("aop_last_standalone")
        if (isinstance(last_sa, dict)
                and str(last_sa.get("pack_id", "")) == str(pack_dict.get("pack_id", ""))
                and last_sa.get("outdir")
                and Path(last_sa["outdir"], "aop_summary.json").exists()):
            show_dir = Path(last_sa["outdir"])
    if show_dir is not None and pack_dict is not None and (show_dir / "aop_summary.json").exists():
        st.divider()
        exp_in = {"deg_dir": deg_dir, "dromics_dir": dromics_dir} if target_run_label != "standalone" else None
        exp_p = (
            {
                "rho": float(rho_val),
                "min_ke_genes": int(min_genes),
                "min_ke_coverage": float(min_cov),
                "n_boot": int(n_boot),
            }
            if target_run_label != "standalone"
            else None
        )
        _render_aop_outputs(
            show_dir,
            pack_dict,
            key_prefix=sanitize_run_name(show_dir.name, add_timestamp=False),
            expected_inputs=exp_in,
            expected_params=exp_p,
        )
