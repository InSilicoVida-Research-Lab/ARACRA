# ARACRA AOP Pack Schema (`*.aop.json`, Schema v1.0)

ARACRA's AOP Engine separates **declarative, endpoint-agnostic AOP network packs** (`*.aop.json`) from **statistical scoring and DRomics dose-concordance evaluation** (`scripts/aop_utils.R`, `scripts/run_aop.R`). Any toxicological endpoint (hepatic injury, oxidative/mitochondrial stress, endocrine disruption, nephrotoxicity, neurotoxicity, genotoxicity, etc.) can be represented using the same schema.

## Licensing & Offline Policy

- All bundled starter packs under `ARACRA/aop_packs/` are **MIT-clean** and contain **no raw KEGG pathway definitions** and **no bulk CollecTRI/OmniPath dumps**.
- Packs freeze explicit human gene lists (`gene_symbol`, optional `ensembl_id`, optional signed `weight` for regulons/signatures) at **build time** via `ARACRA/scripts/build_aop_pack.R` so Key Event (KE) definitions never silently drift when a user's installed `msigdbr` or `org.Hs.eg.db` version changes.
- Users who hold appropriate local licenses can build private packs from custom `.gmt` files, CSV/TSV tables, or local `msigdbr` collections (passing `--allow_kegg TRUE` only for private, non-redistributed packs).

## Top-Level Fields

| Field | Type | Required | Description |
|---|---|---|---|
| `schema_version` | string | Yes | Must be `"1.0"`. |
| `pack_id` | string | Yes | Path-safe unique identifier (letters, digits, `_`, `-`). |
| `pack_version` | string | Yes | Semantic version (e.g., `"1.0.0"`). |
| `title` | string | Yes | Human-readable pack title. |
| `endpoint_category` | string | Yes | Toxicological endpoint family (e.g., `"Hepatotoxicity / DILI"`). |
| `aop_wiki_ids` | string[] | No | Related AOP-Wiki identifiers (e.g., `["AOP:34", "AOP:27"]`). |
| `description` | string | No | Short scientific summary. |
| `is_template` | boolean | No | `true` for compatibility/template packs (e.g., T4GENTOX Tab. S1 structure). |
| `provenance` | object | No | `authors`, `license`, `references`, optional `msigdbr_version`, `org_hs_eg_version`. |
| `applicability_domain` | object | No | Soft metadata: `species`, `recommended_models`, `caution_models`, `supported_platforms`, `recommended_exposure_hours`, `max_cytotoxicity_pct`. Displayed as informational guidance, never a hard lock. |
| `branches` | object[] | Yes | Array of `{id, label, color, role?}` grouping nodes into mechanistic or stress branches (`role: "stress_reference"` marks the pre-declared stress branch for Specificity Margin). |
| `nodes` | object[] | Yes | Directed AOP graph nodes (`MIE`, `KE`, `AO`). |
| `edges` | object[] | Yes | Directed Key Event Relationships (`source`, `target`, `relationship: "leads_to"`, optional `weight_of_evidence`, `aop_wiki_ker_id`). Must form an **acyclic DAG**. |
| `genes_sha256` | string | No | Deterministic SHA-256 hash over sorted `(node_id, gene_symbol, weight)` tuples produced by `compute_pack_genes_sha256()` / `build_aop_pack.R`. |

## Node Schema

| Field | Type | Required | Description |
|---|---|---|---|
| `id` | string | Yes | Unique node ID. |
| `label` | string | Yes | Short readable label. |
| `node_type` | string | Yes | `"MIE"`, `"KE"`, or `"AO"`. |
| `branch_id` | string | Yes | Must match an entry in `branches`. |
| `layer_role` | string | Yes | `"specific_mechanism"`, `"adaptive_response"`, `"general_stress_cytotoxicity"`, or `"apical_outcome"`. |
| `transcriptomic_measurable` | boolean | Yes | `false` for direct chemical-target interactions or apical histopathological outcomes without a direct mRNA readout. |
| `binding_type` | string | If measurable | `"membership"` (unsigned canonical pathway -> **two-sided shift** test, no assumed direction), `"regulon"` (signed TF/receptor targets `weight` in `{-1, +1}`), or `"response_signature"` (signed empirical response `weight` in `{-1, +1}`). |
| `expected_direction` | string | No | Informational only for `regulon` / `response_signature` (`"regulon_signed"`, `"up"`, `"down"`). Ignored for `membership` sets. |
| `genes` | object[] | If measurable | Array of `{gene_symbol, ensembl_id?, weight?}`. `ensembl_id` may be `null` until enriched by `build_aop_pack.R`. Default `weight` is `1.0`. |
| `source_bindings` | object[] | No | Build-time provenance descriptors (e.g., `msigdb` Reactome/Hallmark/GO:BP sets, `go_bp`, `inline_regulon`, `gmt`) resolved by `scripts/build_aop_pack.R`. |
| `aop_wiki_ke_id` | string | No | Optional AOP-Wiki KE identifier. |
| `biological_level` | string | No | e.g., `"molecular"`, `"organelle"`, `"cellular"`, `"organ"`. |
| `non_transcriptional_reason` | string | No | Explanation shown when `transcriptomic_measurable` is `false`. |

## Building or Expanding a Pack

```bash
Rscript ARACRA/scripts/build_aop_pack.R \
  --spec ARACRA/aop_packs/dili_steatosis_cholestasis.aop.json \
  --out /path/to/frozen_pack.aop.json
```

When run in an environment with `org.Hs.eg.db` and `msigdbr`, `build_aop_pack.R` resolves `source_bindings` (blocking KEGG sets unless `--allow_kegg TRUE`), applies `exclude_patterns`, attaches `ensembl_id` alongside `gene_symbol`, records database versions, and writes the updated `genes_sha256`.

## Statistical Interpretation Summary

- **Competitive VIF-adjusted OLS / `cameraPR` test** over tested genes with non-`NA` `pvalue` (retaining DESeq2 independent-filtering `padj = NA` rows, excluding Cook's-outlier `pvalue = NA` rows).
- **Default inter-gene correlation:** `rho = 0.01`, with sensitivity p-values reported alongside at `rho = 0` and `rho = 0.05`.
- **Assessability gate:** KEs with fewer than `5` measured genes or `< 50%` coverage are flagged `not_assessable` and excluded from the BH `padj` denominator.
- **Direct disjoint KER dose-concordance:** Evaluated only on direct measurable-to-measurable edges using disjoint sets (`v \ u` vs. `u \ v`).
- **Specificity margin:** Log10 median BMD difference between the pre-declared `general_stress_cytotoxicity` union and each branch's disjoint specific union, with a descriptive gene-bootstrap 95% CI.
- All outputs are **exploratory mechanistic hypotheses** — not proof of causal KE occurrence, shared mode of action, or regulatory classification.
