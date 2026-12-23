"""
Pure-Python helpers for ARACRA's generic multi-endpoint AOP Engine.

Standard library only (no Streamlit, pandas, scipy, matplotlib, or graphviz)
so tests/test_python_units.py and tests/01_static.sh can import this module
directly in any environment.
"""

from __future__ import annotations

import csv
import hashlib
import io
import json
import math
import re
from collections import deque
from pathlib import Path

_PACK_ID_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_-]*$")
_RUN_STAMP_RE = re.compile(r"_\d{8}_\d{6}_[0-9a-f]{4}(?:_dromics|_deg)?$", re.IGNORECASE)
_VALID_NODE_TYPES = {"MIE", "KE", "AO"}


def safe_pack_dirname(pack_id: str) -> str:
    """Path-safe directory name up to 64 chars with hash suffix if truncated."""
    raw = str(pack_id or "").strip()
    clean = re.sub(r"[^A-Za-z0-9_-]+", "_", raw).strip("_-") or "pack"
    if len(clean) <= 64:
        return clean
    digest = hashlib.sha256(raw.encode("utf-8")).hexdigest()[:8]
    return f"{clean[:55].rstrip('_-')}_{digest}"
_VALID_LAYER_ROLES = {
    "specific_mechanism",
    "adaptive_response",
    "general_stress_cytotoxicity",
    "apical_outcome",
}
_VALID_BINDING_TYPES = {"membership", "regulon", "response_signature"}


def compute_pack_genes_sha256(pack_dict: dict) -> str:
    """Deterministic SHA-256 over sorted (node_id, gene_symbol, weight) tuples."""
    tuples = []
    for node in pack_dict.get("nodes", []) or []:
        nid = str(node.get("id", "")).strip()
        for g in node.get("genes", []) or []:
            if not isinstance(g, dict):
                continue
            raw_sym = g.get("gene_symbol")
            if not isinstance(raw_sym, str):
                continue
            sym = raw_sym.strip().upper()
            if not sym:
                continue
            try:
                w = float(g.get("weight", 1.0))
            except (TypeError, ValueError):
                w = 1.0
            tuples.append((nid, sym, round(w, 6)))
    tuples.sort()
    payload = json.dumps(tuples, separators=(",", ":"), ensure_ascii=True).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def list_aop_packs(packs_dir: str | Path) -> list[dict]:
    """List bundled *.aop.json packs and templates under packs_dir."""
    base = Path(packs_dir)
    if not base.exists():
        return []
    found = []
    for path in sorted(base.rglob("*.aop.json")):
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            continue
        found.append({
            "path": path,
            "pack_id": str(data.get("pack_id", path.stem)),
            "pack_version": str(data.get("pack_version", "1.0.0")),
            "title": str(data.get("title", path.stem)),
            "endpoint_category": str(data.get("endpoint_category", "Uncategorized")),
            "is_template": bool(data.get("is_template", False)),
            "n_nodes": len(data.get("nodes", []) or []),
            "n_edges": len(data.get("edges", []) or []),
        })
    found.sort(key=lambda r: (r["is_template"], r["title"].lower()))
    return found


def validate_aop_pack(pack_dict: dict) -> tuple[bool, list[str], list[str], dict[str, int]]:
    """
    Validate an AOP pack dict (Schema v1.0) and verify DAG acyclicity.

    Returns (ok, errors, warnings, topo_depth).
    """
    errors: list[str] = []
    warnings: list[str] = []
    topo_depth: dict[str, int] = {}

    if not isinstance(pack_dict, dict):
        return False, ["AOP pack must be a JSON object."], warnings, topo_depth

    for key in ("schema_version", "pack_id", "title", "endpoint_category", "branches", "nodes", "edges"):
        if key not in pack_dict:
            errors.append(f"Missing required top-level field '{key}'.")

    if pack_dict.get("schema_version") != "1.0":
        errors.append(f"Unsupported schema_version '{pack_dict.get('schema_version')}' (expected '1.0').")

    raw_pid = pack_dict.get("pack_id")
    if not isinstance(raw_pid, str) or not raw_pid.strip():
        errors.append("'pack_id' must be a non-empty string.")
    elif not _PACK_ID_RE.fullmatch(raw_pid.strip()):
        errors.append(f"Invalid pack_id '{raw_pid}' (use letters, digits, '_', '-').")

    for req_str in ("title", "endpoint_category"):
        val = pack_dict.get(req_str)
        if not isinstance(val, str) or not val.strip():
            errors.append(f"'{req_str}' must be a non-empty string.")

    branches = pack_dict.get("branches")
    branch_ids: set[str] = set()
    if not isinstance(branches, list) or len(branches) == 0:
        errors.append("'branches' must be a non-empty list.")
    else:
        for b in branches:
            if not isinstance(b, dict):
                errors.append("Every branch entry must be an object.")
                continue
            bid = str(b.get("id") or "").strip()
            if not bid:
                errors.append("Every branch must have a non-empty 'id'.")
            elif bid in branch_ids:
                errors.append(f"Duplicate branch id '{bid}'.")
            else:
                branch_ids.add(bid)
            blbl = b.get("label")
            if not isinstance(blbl, str) or not blbl.strip():
                errors.append(f"Branch '{bid or '?'}' must have a non-empty 'label'.")

    nodes = pack_dict.get("nodes")
    node_ids: set[str] = set()
    measurable_count = 0
    if not isinstance(nodes, list) or len(nodes) == 0:
        errors.append("'nodes' must be a non-empty list.")
    else:
        for nd in nodes:
            if not isinstance(nd, dict):
                errors.append("Every node entry must be an object.")
                continue
            nid = str(nd.get("id") or "").strip()
            if not nid:
                errors.append("Every node must have a non-empty 'id'.")
                continue
            if nid in node_ids:
                errors.append(f"Duplicate node id '{nid}'.")
                continue
            node_ids.add(nid)

            if not isinstance(nd.get("label"), str) or not nd.get("label", "").strip():
                errors.append(f"Node '{nid}' is missing 'label'.")
            ntype = nd.get("node_type")
            if ntype not in _VALID_NODE_TYPES:
                errors.append(f"Node '{nid}' has invalid node_type '{ntype}'.")
            bid = str(nd.get("branch_id") or "").strip()
            if bid not in branch_ids:
                errors.append(f"Node '{nid}' references unknown branch_id '{bid}'.")
            lrole = nd.get("layer_role")
            if lrole not in _VALID_LAYER_ROLES:
                errors.append(f"Node '{nid}' has invalid layer_role '{lrole}'.")

            is_meas = nd.get("transcriptomic_measurable")
            if not isinstance(is_meas, bool):
                errors.append(f"Node '{nid}' field 'transcriptomic_measurable' must be a boolean.")
                continue
            if is_meas:
                measurable_count += 1
                btype = nd.get("binding_type")
                if btype not in _VALID_BINDING_TYPES:
                    errors.append(f"Measurable node '{nid}' has invalid binding_type '{btype}'.")
                genes = nd.get("genes") or []
                if not isinstance(genes, list) or len(genes) == 0:
                    errors.append(f"Measurable node '{nid}' must contain a non-empty 'genes' list.")
                else:
                    for g in genes:
                        if not isinstance(g, dict) or not isinstance(g.get("gene_symbol"), str) or not g["gene_symbol"].strip():
                            errors.append(f"Node '{nid}' contains a gene entry missing 'gene_symbol'.")
                            break
                        if "weight" in g and g["weight"] is not None:
                            try:
                                w = float(g["weight"])
                                if not math.isfinite(w) or w == 0.0:
                                    errors.append(f"Node '{nid}' has non-finite or zero gene weight.")
                                    break
                            except (TypeError, ValueError):
                                errors.append(f"Node '{nid}' has non-numeric gene weight.")
                                break
                    if len(genes) < 5:
                        warnings.append(f"Node '{nid}' has only {len(genes)} defined gene(s) (below default min_ke_genes=5).")

    if measurable_count == 0 and not errors:
        warnings.append("Pack has zero transcriptomic_measurable nodes.")

    # Edge checks + Kahn topological sort for DAG acyclicity
    edges = pack_dict.get("edges", [])
    adj: dict[str, list[str]] = {nid: [] for nid in node_ids}
    indeg: dict[str, int] = {nid: 0 for nid in node_ids}
    if not isinstance(edges, list):
        errors.append("'edges' must be a list.")
    else:
        for e in edges:
            if not isinstance(e, dict):
                errors.append("Every edge entry must be an object.")
                continue
            src = str(e.get("source", "")).strip()
            tgt = str(e.get("target", "")).strip()
            if src not in node_ids:
                errors.append(f"Edge source '{src}' is not a defined node.")
                continue
            if tgt not in node_ids:
                errors.append(f"Edge target '{tgt}' is not a defined node.")
                continue
            if src == tgt:
                errors.append(f"Self-loop edge detected on node '{src}'.")
                continue
            rel_raw = e.get("relationship")
            rel = str(rel_raw).strip() if rel_raw is not None and str(rel_raw).strip() else "leads_to"
            if rel == "leads_to":
                adj[src].append(tgt)
                indeg[tgt] += 1

    if node_ids:
        q = deque(sorted(nid for nid, deg in indeg.items() if deg == 0))
        depth: dict[str, int] = {nid: 0 for nid in q}
        visited = 0
        while q:
            u = q.popleft()
            visited += 1
            for v in adj[u]:
                depth[v] = max(depth.get(v, 0), depth[u] + 1)
                indeg[v] -= 1
                if indeg[v] == 0:
                    q.append(v)
        if visited != len(node_ids):
            errors.append("AOP graph contains a cycle among 'leads_to' edges (must be an acyclic DAG).")
        else:
            topo_depth = depth

    stored_hash = pack_dict.get("genes_sha256")
    if stored_hash:
        actual_hash = compute_pack_genes_sha256(pack_dict)
        if str(stored_hash) != actual_hash:
            warnings.append(f"genes_sha256 mismatch (stored={str(stored_hash)[:12]}..., actual={actual_hash[:12]}...).")

    return len(errors) == 0, errors, warnings, topo_depth


def parse_gmt_to_pack(
    gmt_text: str,
    pack_id: str = "custom_gmt",
    title: str = "Custom GMT Pack",
    endpoint_category: str = "Custom Endpoint",
) -> dict:
    """Convert standard tab-separated GMT text into a valid Schema v1.0 AOP pack."""
    safe_id = re.sub(r"[^A-Za-z0-9_-]+", "_", str(pack_id)).strip("_-") or "custom_gmt"
    nodes = []
    seen_ids: set[str] = set()
    for raw_line in gmt_text.splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) < 3:
            continue
        raw_name = parts[0].strip()
        desc = parts[1].strip()
        genes = []
        seen_g: set[str] = set()
        for tok in parts[2:]:
            sym = tok.strip().upper()
            if sym and sym not in seen_g:
                seen_g.add(sym)
                genes.append({"gene_symbol": sym, "ensembl_id": None, "weight": 1.0})
        if not genes:
            continue
        nid = re.sub(r"[^A-Za-z0-9_]+", "_", raw_name).strip("_") or f"SET_{len(nodes)+1}"
        base_nid = nid
        suffix = 2
        while nid in seen_ids:
            nid = f"{base_nid}_{suffix}"
            suffix += 1
        seen_ids.add(nid)
        nodes.append({
            "id": nid,
            "label": raw_name,
            "node_type": "KE",
            "branch_id": "CUSTOM",
            "biological_level": "cellular",
            "layer_role": "specific_mechanism",
            "transcriptomic_measurable": True,
            "binding_type": "membership",
            "genes": genes,
        })

    pack = {
        "schema_version": "1.0",
        "pack_id": safe_id,
        "pack_version": "1.0.0",
        "title": title,
        "endpoint_category": endpoint_category,
        "description": "User-imported GMT gene sets (membership two-sided shift tests).",
        "is_template": False,
        "provenance": {"authors": ["User upload"], "license": "User-supplied"},
        "applicability_domain": {"species": "Homo sapiens", "supported_platforms": ["rnaseq", "temposeq"]},
        "branches": [{"id": "CUSTOM", "label": "Custom Gene Sets", "color": "#0d9488", "role": "specific"}],
        "nodes": nodes,
        "edges": [],
    }
    pack["genes_sha256"] = compute_pack_genes_sha256(pack)
    return pack


def parse_gene_table_to_pack(
    text: str,
    pack_id: str = "custom_table",
    title: str = "Custom Table Pack",
    endpoint_category: str = "Custom Endpoint",
) -> dict:
    """
    Parse CSV/TSV with node_id (or ke_id/pathway), gene_symbol (or gene),
    optional branch_id, optional layer_role, optional weight/mor into a pack.
    """
    clean_text = text.lstrip("\ufeff")
    first = next((ln for ln in clean_text.splitlines() if ln.strip()), "")
    delim = "\t" if "\t" in first else (";" if "," not in first and ";" in first else ",")
    reader = csv.DictReader(io.StringIO(clean_text), delimiter=delim)
    if not reader.fieldnames:
        raise ValueError("Uploaded gene table has no header row.")

    col_map = {c.strip().lower(): c for c in reader.fieldnames if c}
    node_col = next((col_map[k] for k in ("node_id", "ke_id", "set_id", "pathway", "gene_set") if k in col_map), None)
    gene_col = next((col_map[k] for k in ("gene_symbol", "gene", "symbol") if k in col_map), None)
    if not node_col or not gene_col:
        raise ValueError("Table must include node_id/ke_id/pathway and gene_symbol/gene columns.")

    branch_col = next((col_map[k] for k in ("branch_id", "branch") if k in col_map), None)
    role_col = col_map.get("layer_role")
    w_col = next((col_map[k] for k in ("weight", "mor", "sign") if k in col_map), None)

    grouped: dict[str, dict] = {}
    used_ids: set[str] = set()
    branches_seen: dict[str, dict] = {}

    for row in reader:
        raw_nid = str(row.get(node_col) or "").strip()
        sym = str(row.get(gene_col) or "").strip().upper()
        if not raw_nid or not sym:
            continue
        bid = str(row.get(branch_col) or "CUSTOM").strip() if branch_col else "CUSTOM"
        bid = re.sub(r"[^A-Za-z0-9_]+", "_", bid).strip("_") or "CUSTOM"
        role = str(row.get(role_col) or "specific_mechanism").strip() if role_col else "specific_mechanism"
        if role not in _VALID_LAYER_ROLES:
            role = "specific_mechanism"
        w = 1.0
        if w_col and row.get(w_col) not in (None, ""):
            try:
                wv = float(str(row.get(w_col)).strip())
                if math.isfinite(wv) and wv != 0.0:
                    w = wv
            except ValueError:
                pass

        if bid not in branches_seen:
            b_role = "stress_reference" if role == "general_stress_cytotoxicity" else "specific"
            branches_seen[bid] = {"id": bid, "label": bid, "color": "#0d9488", "role": b_role}
        if raw_nid not in grouped:
            base_id = re.sub(r"[^A-Za-z0-9_]+", "_", raw_nid).strip("_") or "NODE"
            nid = base_id
            suffix = 2
            while nid in used_ids:
                nid = f"{base_id}_{suffix}"
                suffix += 1
            used_ids.add(nid)
            grouped[raw_nid] = {
                "id": nid,
                "label": raw_nid,
                "branch_id": bid,
                "layer_role": role,
                "genes": {},
                "has_neg": False,
                "has_nonunit": False,
            }
        entry = grouped[raw_nid]
        if w < 0:
            entry["has_neg"] = True
        if abs(w - 1.0) > 1e-12:
            entry["has_nonunit"] = True
        entry["genes"][sym] = {"gene_symbol": sym, "ensembl_id": None, "weight": w}

    nodes = []
    for entry in grouped.values():
        if entry["has_neg"]:
            btype = "regulon"
        elif entry["has_nonunit"]:
            btype = "response_signature"
        else:
            btype = "membership"
        nodes.append({
            "id": entry["id"],
            "label": entry["label"],
            "node_type": "KE",
            "branch_id": entry["branch_id"],
            "biological_level": "cellular",
            "layer_role": entry["layer_role"],
            "transcriptomic_measurable": True,
            "binding_type": btype,
            "genes": list(entry["genes"].values()),
        })

    safe_id = re.sub(r"[^A-Za-z0-9_-]+", "_", str(pack_id)).strip("_-") or "custom_table"
    pack = {
        "schema_version": "1.0",
        "pack_id": safe_id,
        "pack_version": "1.0.0",
        "title": title,
        "endpoint_category": endpoint_category,
        "description": "User-imported CSV/TSV gene table pack.",
        "is_template": False,
        "provenance": {"authors": ["User upload"], "license": "User-supplied"},
        "applicability_domain": {"species": "Homo sapiens", "supported_platforms": ["rnaseq", "temposeq"]},
        "branches": list(branches_seen.values()) or [{"id": "CUSTOM", "label": "Custom", "color": "#0d9488", "role": "specific"}],
        "nodes": nodes,
        "edges": [],
    }
    pack["genes_sha256"] = compute_pack_genes_sha256(pack)
    return pack


def _dot_escape(text: str) -> str:
    return (
        str(text)
        .replace("\\", "\\\\")
        .replace('"', '\\"')
        .replace("\n", "\\n")
        .replace("\r", "")
    )


def _blend_hex(c_low: str, c_high: str, frac: float) -> str:
    t = max(0.0, min(1.0, float(frac)))
    rl, gl, bl = int(c_low[1:3], 16), int(c_low[3:5], 16), int(c_low[5:7], 16)
    rh, gh, bh = int(c_high[1:3], 16), int(c_high[3:5], 16), int(c_high[5:7], 16)
    return f"#{int(rl + (rh - rl) * t):02x}{int(gl + (gh - gl) * t):02x}{int(bl + (bh - bl) * t):02x}"


def _activity_color(delta: float | None, vmax: float) -> str:
    if delta is None or not math.isfinite(delta):
        return "#f1f5f9"
    lim = vmax if vmax > 0 else 1.0
    x = max(-1.0, min(1.0, delta / lim))
    if x >= 0:
        return _blend_hex("#f8fafc", "#ef4444", x)
    return _blend_hex("#f8fafc", "#3b82f6", -x)


def _potency_color(bmd: float | None, log_min: float, log_max: float) -> str:
    if bmd is None or not math.isfinite(bmd) or bmd <= 0:
        return "#f1f5f9"
    span = max(1e-9, log_max - log_min)
    # More potent (lower BMD) -> deeper amber/crimson
    frac = 1.0 - (math.log10(bmd) - log_min) / span
    return _blend_hex("#fef3c7", "#dc2626", frac)


def build_aop_dot(
    pack_dict: dict,
    ke_activity_rows: list[dict] | None = None,
    ke_bmd_rows: list[dict] | None = None,
    ker_rows: list[dict] | None = None,
    selected_contrast: str | None = None,
    color_mode: str = "activity",
) -> str:
    """Build a Graphviz DOT string for client-side st.graphviz_chart rendering."""
    act_map: dict[str, dict] = {}
    vmax = 1.0
    if ke_activity_rows:
        filtered = [
            r for r in ke_activity_rows
            if selected_contrast is None or str(r.get("contrast_id")) == str(selected_contrast)
        ]
        deltas = []
        for r in filtered:
            nid = str(r.get("node_id"))
            act_map[nid] = r
            try:
                if r.get("assessable") and r.get("delta") is not None:
                    dv = float(r["delta"])
                    if math.isfinite(dv):
                        deltas.append(abs(dv))
            except (TypeError, ValueError):
                pass
        if deltas:
            vmax = max(deltas)

    bmd_map: dict[str, dict] = {}
    log_bmds = []
    if ke_bmd_rows:
        for r in ke_bmd_rows:
            nid = str(r.get("node_id"))
            bmd_map[nid] = r
            try:
                if r.get("passes_gate") and r.get("median_bmd") is not None:
                    bv = float(r["median_bmd"])
                    if math.isfinite(bv) and bv > 0:
                        log_bmds.append(math.log10(bv))
            except (TypeError, ValueError):
                pass
    log_min = min(log_bmds) if log_bmds else 0.0
    log_max = max(log_bmds) if log_bmds else 1.0

    edge_map: dict[tuple[str, str], dict] = {}
    if ker_rows:
        for r in ker_rows:
            edge_map[(str(r.get("source")), str(r.get("target")))] = r

    lines = [
        "digraph AOP {",
        '  rankdir=LR;',
        '  graph [fontname="Helvetica", fontsize=11, bgcolor="transparent", pad="0.2"];',
        '  node  [fontname="Helvetica", fontsize=10, shape=box, style="rounded,filled", margin="0.14,0.08"];',
        '  edge  [fontname="Helvetica", fontsize=9];',
    ]

    nodes_by_branch: dict[str, list[dict]] = {}
    for nd in pack_dict.get("nodes", []) or []:
        nodes_by_branch.setdefault(str(nd.get("branch_id", "")), []).append(nd)

    for b in pack_dict.get("branches", []) or []:
        bid = str(b.get("id", ""))
        blbl = _dot_escape(b.get("label", bid))
        bcol = str(b.get("color", "#64748b"))
        lines.append(f'  subgraph "cluster_{_dot_escape(bid)}" {{')
        lines.append(f'    label="{blbl}";')
        lines.append(f'    color="{_dot_escape(bcol)}";')
        lines.append('    style="rounded";')

        for nd in nodes_by_branch.get(bid, []):
            nid = str(nd.get("id", ""))
            lbl = str(nd.get("label", nid))
            ntype = str(nd.get("node_type", "KE"))
            is_meas = bool(nd.get("transcriptomic_measurable", False))
            if not is_meas:
                node_label = _dot_escape(f"[{ntype}] {lbl}\n(non-transcriptional)")
                lines.append(
                    f'    "{_dot_escape(nid)}" [label="{node_label}", fillcolor="#f3f4f6", '
                    'color="#9ca3af", style="rounded,filled,dashed", fontcolor="#4b5563"];'
                )
                continue

            fill = "#f8fafc"
            penwidth = "1.2"
            border = "#64748b"
            extra = ""
            if color_mode == "bmd":
                if nid in bmd_map:
                    br = bmd_map[nid]
                    try:
                        bv = float(br["median_bmd"]) if br.get("median_bmd") is not None else None
                        if bv is not None and not math.isfinite(bv):
                            bv = None
                    except (TypeError, ValueError):
                        bv = None
                    if br.get("passes_gate") and bv is not None and bv > 0:
                        fill = _potency_color(bv, log_min, log_max)
                        border = "#9a3412"
                        penwidth = "2.2"
                        extra = f"\nBMD={bv:.3g} (n={br.get('n_bmd', '?')})"
                    else:
                        extra = f"\nBMD: gate not met (n={br.get('n_bmd', 0)})"
                else:
                    extra = "\n(no BMD data)"
            elif color_mode == "activity" and nid in act_map:
                ar = act_map[nid]
                try:
                    dv = float(ar["delta"]) if ar.get("delta") is not None else None
                    if dv is not None and not math.isfinite(dv):
                        dv = None
                except (TypeError, ValueError):
                    dv = None
                try:
                    pj = float(ar["padj"]) if ar.get("padj") is not None else None
                    if pj is not None and not math.isfinite(pj):
                        pj = None
                except (TypeError, ValueError):
                    pj = None
                if ar.get("assessable") and dv is not None:
                    fill = _activity_color(dv, vmax)
                    if pj is not None and pj <= 0.05:
                        border = "#111827"
                        penwidth = "2.6"
                        extra = f"\nΔ={dv:+.2f} | padj={pj:.2g} *"
                    else:
                        extra = f"\nΔ={dv:+.2f} | padj={pj:.2g}" if pj is not None else f"\nΔ={dv:+.2f}"
                else:
                    extra = "\n(not assessable)"

            # Dark background contrast guard
            r_c, g_c, b_c = int(fill[1:3], 16), int(fill[3:5], 16), int(fill[5:7], 16)
            fc = "#ffffff" if (0.299 * r_c + 0.587 * g_c + 0.114 * b_c) < 135 else "#0f172a"
            full_label = _dot_escape(f"[{ntype}] {lbl}{extra}")
            lines.append(
                f'    "{_dot_escape(nid)}" [label="{full_label}", fillcolor="{fill}", '
                f'color="{border}", penwidth={penwidth}, fontcolor="{fc}"];'
            )
        lines.append("  }")

    status_colors = {
        "concordant": "#15803d",
        "equivocal": "#d97706",
        "discordant": "#b91c1c",
    }
    for e in pack_dict.get("edges", []) or []:
        src = str(e.get("source", ""))
        tgt = str(e.get("target", ""))
        kr = edge_map.get((src, tgt))
        if kr and kr.get("status") in status_colors:
            ec = status_colors[kr["status"]]
            try:
                dl = float(kr["delta_log10"]) if kr.get("delta_log10") is not None else None
                elbl = _dot_escape(f"{kr['status']} (Δ={dl:+.2f})") if (dl is not None and math.isfinite(dl)) else _dot_escape(str(kr["status"]))
            except (TypeError, ValueError):
                elbl = _dot_escape(str(kr["status"]))
            lines.append(
                f'  "{_dot_escape(src)}" -> "{_dot_escape(tgt)}" '
                f'[color="{ec}", fontcolor="{ec}", penwidth=2.0, label="{elbl}"];'
            )
        else:
            lines.append(f'  "{_dot_escape(src)}" -> "{_dot_escape(tgt)}" [color="#64748b"];')

    lines.append("}")
    return "\n".join(lines)


def _run_comparison_stem(name: str) -> str:
    """Strip Tab 2 timestamp + hex token + optional _deg/_dromics suffix."""
    stem = _RUN_STAMP_RE.sub("", str(name or ""))
    return re.sub(r"_(dromics|deg)$", "", stem, flags=re.IGNORECASE)


def _read_run_pair(run: dict, subdir: str, filename: str) -> tuple[str, str] | None:
    p = run.get("path")
    if not p:
        return None
    fp = Path(p) / subdir / filename
    if not fp.is_file():
        return None
    try:
        obj = json.loads(fp.read_text(encoding="utf-8"))
        t = str(obj.get("treatment") or "").strip()
        c = str(obj.get("control") or "").strip()
        if t and c:
            return (t, c)
    except (OSError, json.JSONDecodeError, TypeError):
        return None
    return None


def pair_deg_and_dromics_runs(runs: list[dict]) -> tuple[list[dict], list[dict], dict[str, str]]:
    """
    Split runs into DESeq2-capable and DRomics-capable lists and suggest the
    best DRomics run pairing for each DESeq2 run:
      1. Exact same run folder
      2. Explicit <name>_dromics / <base>_dromics sibling
      3. Matching (treatment, control) from summary JSONs (preferring same stem)
      4. Matching timestamp-stripped comparison stem (handles Tab 2 divergent timestamps/hex)
    """
    deg_runs = [r for r in runs if r.get("has_deg")]
    dr_runs = [r for r in runs if r.get("has_dromics")]
    dr_by_name = {r["name"]: r for r in dr_runs}
    dr_meta = {r["name"]: _read_run_pair(r, "dromics_results", "dromics_summary.json") for r in dr_runs}
    dr_stems = {r["name"]: _run_comparison_stem(r["name"]) for r in dr_runs}

    suggested: dict[str, str] = {}
    for r in deg_runs:
        nm = r["name"]
        if nm in dr_by_name:
            suggested[nm] = nm
            continue
        if f"{nm}_dromics" in dr_by_name:
            suggested[nm] = f"{nm}_dromics"
            continue
        base = re.sub(r"_deg$", "", nm)
        if f"{base}_dromics" in dr_by_name:
            suggested[nm] = f"{base}_dromics"
            continue

        deg_pair = _read_run_pair(r, "deg_results", "analysis_summary.json")
        deg_stem = _run_comparison_stem(nm)

        if deg_pair is not None:
            meta_hits = [dr["name"] for dr in dr_runs if dr_meta.get(dr["name"]) == deg_pair]
            if meta_hits:
                stem_pref = [h for h in meta_hits if dr_stems.get(h) == deg_stem]
                suggested[nm] = stem_pref[0] if stem_pref else meta_hits[0]
                continue

        stem_hits = [dr["name"] for dr in dr_runs if dr_stems.get(dr["name"]) == deg_stem]
        if stem_hits:
            suggested[nm] = stem_hits[0]
    return deg_runs, dr_runs, suggested


def check_cached_summary_mismatch(
    summary: dict,
    expected_inputs: dict | None = None,
    expected_params: dict | None = None,
) -> list[str]:
    """Compare cached aop_summary.json inputs/parameters against current UI selections."""
    diffs: list[str] = []
    if expected_inputs:
        cached_in = summary.get("inputs") if isinstance(summary.get("inputs"), dict) else {}
        for key, label in (("deg_dir", "DESeq2 dir"), ("dromics_dir", "DRomics dir")):
            if key not in expected_inputs:
                continue
            cur_v = str(expected_inputs.get(key) or "")
            old_v = str(cached_in.get(key) or "")
            if cur_v != old_v:
                diffs.append(f"{label} changed")
    if expected_params:
        cached_p = summary.get("parameters") if isinstance(summary.get("parameters"), dict) else {}
        for key in ("rho", "min_ke_coverage"):
            if key not in expected_params or key not in cached_p:
                continue
            try:
                cur_f = float(expected_params[key])
                old_f = float(cached_p[key])
                if not (math.isfinite(cur_f) and math.isfinite(old_f) and math.isclose(cur_f, old_f, abs_tol=1e-9)):
                    diffs.append(f"{key} (cached={old_f}, selected={cur_f})")
            except (TypeError, ValueError):
                diffs.append(f"{key} changed")
        for key in ("min_ke_genes", "n_boot"):
            if key not in expected_params or key not in cached_p:
                continue
            try:
                cur_i = int(expected_params[key])
                old_i = int(cached_p[key])
                if cur_i != old_i:
                    diffs.append(f"{key} (cached={old_i}, selected={cur_i})")
            except (TypeError, ValueError):
                diffs.append(f"{key} changed")
    return diffs
