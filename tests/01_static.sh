#!/usr/bin/env bash
# =============================================================================
#  01_static.sh — syntax and cross-file consistency. No install, no network.
#  Runs in about a second. This is the one to put in CI.
# =============================================================================
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "${HERE}/.." && pwd)"
APP="${ROOT}/ARACRA"
source "${HERE}/lib/assert.sh"

section "Shell syntax"
for f in "${APP}/setup.sh" "${APP}/run_app.sh" "${APP}/lib/aracra_common.sh" "${HERE}/06_aop_fixture.sh"; do
    assert_ok "bash -n $(basename "$f")" bash -n "$f"
done

section "Python / R / Groovy parse"
assert_ok "python parse aracra_star_app.py" \
    python3 -c "import ast,sys;ast.parse(open(sys.argv[1]).read())" "${APP}/aracra_star_app.py"
assert_ok "python parse app_helpers.py" \
    python3 -c "import ast,sys;ast.parse(open(sys.argv[1]).read())" "${APP}/app_helpers.py"
assert_ok "python parse aop_helpers.py" \
    python3 -c "import ast,sys;ast.parse(open(sys.argv[1]).read())" "${APP}/aop_helpers.py"
assert_ok "python parse aop_ui.py" \
    python3 -c "import ast,sys;ast.parse(open(sys.argv[1]).read())" "${APP}/aop_ui.py"
for pyf in "${APP}"/scripts/*.py; do
    assert_ok "python parse $(basename "$pyf")" \
        python3 -c "import ast,sys;ast.parse(open(sys.argv[1]).read())" "$pyf"
done

if need_tool Rscript; then
    for rf in "${APP}"/scripts/*.R; do
        assert_ok "R parse $(basename "$rf")" \
            Rscript -e 'invisible(parse(commandArgs(TRUE)[1]))' "$rf"
    done
else
    skip "R parse of scripts/*.R (Rscript not installed)"
fi

# Brace/quote balance is a weak proxy for a Groovy parser, but it catches the
# class of damage that was actually in nextflow.config (a stray extra quote).
section "Config structure"
python3 - "$APP" <<'PY'
import sys, pathlib
app = pathlib.Path(sys.argv[1])
ok = True
for name in ["nextflow.config", "main.nf"]:
    s = (app / name).read_text()
    for o, c in [("{", "}"), ("(", ")"), ("[", "]")]:
        if s.count(o) != s.count(c):
            print(f"  FAIL  {name}: unbalanced {o}{c}"); ok = False
    if s.count('"') % 2:
        print(f"  FAIL  {name}: odd number of double quotes"); ok = False
sys.exit(0 if ok else 1)
PY
[ $? -eq 0 ] && pass "nextflow.config / main.nf balanced" || fail "nextflow.config / main.nf balanced"

section "Regression guards (defects previously found in main)"
assert_ok      "no stray shell-redirect file (=*)" \
    bash -c "! compgen -G '${APP}/=*' > /dev/null"
assert_absent  "nextflow.config: no doubled opening quote" "${APP}/nextflow.config" '=  ""'
assert_absent  "nextflow.config: no literal ~ path"        "${APP}/nextflow.config" '"~/'
assert_contains "setup.sh: salmon spec is quoted"          "${APP}/setup.sh"        '"salmon${ARACRA_SALMON_SPEC}"'
assert_absent  "setup.sh: rtracklayer version not hardcoded" "${APP}/setup.sh"      'rtracklayer_1.66.0'
assert_contains "nextflow.config: version guard present"   "${APP}/nextflow.config" 'nextflowVersion'

section "Cross-file agreement"

# The app reads keys from .env; the shared writer must emit every one of them.
python3 - "$APP" <<'PY'
import sys, re, pathlib
app = pathlib.Path(sys.argv[1])
needed = set(re.findall(r'_env\("([A-Z_0-9]+)"', (app/"aracra_star_app.py").read_text()))
written = set(re.findall(r'^([A-Z_0-9]+)=', (app/"lib"/"aracra_common.sh").read_text(), re.M))
missing = sorted(needed - written)
print("  app reads %d key(s); writer emits all of them" % len(needed) if not missing
      else "  MISSING from .env writer: %s" % ", ".join(missing))
sys.exit(1 if missing else 0)
PY
[ $? -eq 0 ] && pass ".env key parity (app vs writer)" || fail ".env key parity (app vs writer)"

# Port must agree between the launcher, the shared default and the manual.
PORT_LIB=$(grep -oP 'ARACRA_DEFAULT_PORT:-\K[0-9]+' "${APP}/lib/aracra_common.sh" | head -1)
if [ -n "$PORT_LIB" ] && grep -q "localhost:${PORT_LIB}" "${ROOT}/README.md" \
   && ! grep -qE '\b850[0-9]\b' "${APP}/run_app.sh"; then
    pass "port ${PORT_LIB} consistent (lib / run_app.sh / README)"
else
    fail "port consistent (lib / run_app.sh / README)"
fi

# Every --option run_dromics.R defines should be reachable from main.nf, or it
# is dead config. (Informational: reports, does not fail.)
python3 - "$APP" <<'PY'
import sys, re, pathlib
app = pathlib.Path(sys.argv[1])
opts = set(re.findall(r'make_option\("--([a-z_0-9]+)"', (app/"scripts"/"run_dromics.R").read_text()))
nf   = (app/"main.nf").read_text()
unused = sorted(o for o in opts if f"--{o}" not in nf)
print(f"  run_dromics.R defines {len(opts)} options; {len(opts)-len(unused)} passed by main.nf")
if unused:
    print("  not passed by main.nf (CLI-only): " + ", ".join(unused))
PY
pass "DRomics option surface reported"

section "Parameter parity (app -> main.nf -> R scripts)"

# Every --flag main.nf hands an R script must be one that script defines.
python3 - "$APP" <<'PY'
import sys, re, pathlib
app = pathlib.Path(sys.argv[1])
nf = (app/"main.nf").read_text()
bad = []
for proc, script in [("QC_EXPRESSION_CHECK", "run_qc_check.R"),
                     ("DESEQ2_ANALYSIS",     "run_deseq2.R"),
                     ("DROMICS_ANALYSIS",    "run_dromics.R"),
                     ("ENRICHMENT_ANALYSIS", "run_enrichment.R")]:
    block = re.search(r"^process %s \{.*?^\}" % proc, nf, re.M | re.S)
    cmd = block and re.search(r'"""(.*?)"""', block.group(0), re.S)
    passed = set(re.findall(r"(?<!\S)--([A-Za-z0-9_]+)", cmd.group(1))) if cmd else set()
    defined = set(re.findall(r'make_option\(\s*"--([A-Za-z0-9_]+)"',
                             (app/"scripts"/script).read_text()))
    if not passed:
        bad.append(f"{proc}: found no --flags (check needs updating)")
    for flag in sorted(passed - defined):
        bad.append(f"{proc} passes --{flag}, which {script} does not define")
    print(f"  {proc}: {len(passed)} flag(s) checked against {script}")
for b in bad: print("  MISMATCH  " + b)
sys.exit(1 if bad else 0)
PY
[ $? -eq 0 ] && pass "main.nf --flags are defined by the R scripts" \
             || fail "main.nf --flags are defined by the R scripts"

# Every key _build_params() emits must be a param Nextflow knows about.
python3 - "$APP" <<'PY'
import ast, sys, re, pathlib
app = pathlib.Path(sys.argv[1])
tree = ast.parse((app/"aracra_star_app.py").read_text())
fn = next((n for n in tree.body
           if isinstance(n, ast.FunctionDef) and n.name == "_build_params"), None)
keys = set()
for node in ast.walk(fn) if fn else []:
    if isinstance(node, ast.Assign):
        for t in node.targets:
            if isinstance(t, ast.Name) and t.id == "params" and isinstance(node.value, ast.Dict):
                keys |= {k.value for k in node.value.keys if isinstance(k, ast.Constant)}
            elif (isinstance(t, ast.Subscript) and isinstance(t.value, ast.Name)
                  and t.value.id == "params" and isinstance(t.slice, ast.Constant)):
                keys.add(t.slice.value)
keys.discard("run_star")     # legacy: main.nf selects the aligner via params.aligner
src = (app/"main.nf").read_text() + (app/"nextflow.config").read_text()
src = re.sub(r"(?m)^\s*//.*$", "", src)
missing = sorted(k for k in keys if not re.search(r"\bparams\.%s\b" % re.escape(k), src))
if not keys:
    print("  MISMATCH  no keys found in _build_params()"); sys.exit(1)
print(f"  _build_params() emits {len(keys)} key(s)")
if missing:
    print("  MISMATCH  no params.<key> in main.nf / nextflow.config: " + ", ".join(missing))
sys.exit(1 if missing else 0)
PY
[ $? -eq 0 ] && pass "app params are all known to Nextflow" \
             || fail "app params are all known to Nextflow"

# One model-selection default, in all three places.
python3 - "$APP" <<'PY'
import sys, re, pathlib
app = pathlib.Path(sys.argv[1])
found = {}
for label, name, pat in [
        ("main.nf", "main.nf", r'^params\.dr_criterion\s*=\s*"([^"]*)"'),
        ("run_dromics.R", "scripts/run_dromics.R",
         r'make_option\("--criterion"[^)]*?default\s*=\s*"([^"]*)"'),
        ("app", "aracra_star_app.py", r'"dr_criterion"\s*:\s*"([^"]*)"')]:
    m = re.search(pat, (app/name).read_text(), re.M)
    found[label] = m.group(1) if m else None
print("  " + ", ".join(f"{k}={v}" for k, v in found.items()))
sys.exit(0 if set(found.values()) == {"AICc"} else 1)
PY
[ $? -eq 0 ] && pass "dr_criterion default is AICc everywhere" \
             || fail "dr_criterion default is AICc everywhere"

# Every local .py module imported (directly or transitively) by aracra_star_app.py
# must be copied into Dockerfile, and ARACRA/aop_packs must be copied as well.
python3 - "$ROOT" <<'PY'
import ast, collections, pathlib, re, sys
root = pathlib.Path(sys.argv[1])
app_dir = root / "ARACRA"
local_mods = set()
visited = set()
queue = collections.deque([app_dir / "aracra_star_app.py"])
while queue:
    src_path = queue.popleft()
    if src_path in visited or not src_path.is_file():
        continue
    visited.add(src_path)
    tree = ast.parse(src_path.read_text())
    for node in ast.walk(tree):
        names = []
        if isinstance(node, ast.Import):
            names = [alias.name.split(".")[0] for alias in node.names]
        elif isinstance(node, ast.ImportFrom) and node.module:
            names = [node.module.split(".")[0]]
        for mod in names:
            cand = app_dir / f"{mod}.py"
            if cand.is_file():
                local_mods.add(f"ARACRA/{mod}.py")
                if cand not in visited:
                    queue.append(cand)
copy_lines = "\n".join(
    ln for ln in (root / "Dockerfile").read_text().splitlines()
    if ln.lstrip().startswith("COPY ")
)
missing = sorted(m for m in local_mods if not re.search(r"\b" + re.escape(m) + r"\b", copy_lines))
if not re.search(r"\bARACRA/aop_packs\b", copy_lines):
    missing.append("ARACRA/aop_packs")
if missing:
    print("  MISSING from Dockerfile COPY: " + ", ".join(missing))
    sys.exit(1)
print("  Dockerfile copies all local app modules (transitive) + aop_packs: " + ", ".join(sorted(local_mods)))
PY
[ $? -eq 0 ] && pass "Dockerfile copies all local app modules (transitive) + aop_packs" \
             || fail "Dockerfile copies all local app modules (transitive) + aop_packs"

# Bundled AOP packs must validate (Schema v1.0, acyclic DAG, matching genes_sha256, MIT-clean no KEGG).
python3 - "$ROOT" <<'PY'
import json, pathlib, sys
root = pathlib.Path(sys.argv[1])
sys.path.insert(0, str(root / "ARACRA"))
import aop_helpers
packs = sorted((root / "ARACRA" / "aop_packs").rglob("*.aop.json"))
if not packs:
    print("  FAIL  no bundled *.aop.json packs found"); sys.exit(1)
ok_all = True
for p in packs:
    text = p.read_text(encoding="utf-8")
    data = json.loads(text)
    ok, errs, warns, _ = aop_helpers.validate_aop_pack(data)
    if not ok:
        print(f"  FAIL  {p.name}: {errs}"); ok_all = False
    stored = data.get("genes_sha256")
    actual = aop_helpers.compute_pack_genes_sha256(data)
    if stored != actual:
        print(f"  FAIL  {p.name}: genes_sha256 mismatch"); ok_all = False
    # Ensure MIT-clean bundled packs contain zero KEGG pathway identifiers
    for nd in data.get("nodes", []):
        for sb in nd.get("source_bindings", []) or []:
            gs = str(sb.get("gs_name", ""))
            sub = str(sb.get("subcollection", ""))
            if gs.upper().startswith("KEGG") or "KEGG" in sub.upper():
                print(f"  FAIL  {p.name}: disallowed KEGG binding {gs}/{sub}"); ok_all = False
    print(f"  pack {p.name}: ok={ok}, nodes={len(data.get('nodes', []))}, warnings={len(warns)}")
sys.exit(0 if ok_all else 1)
PY
[ $? -eq 0 ] && pass "bundled AOP packs valid, hashed, and MIT-clean (no KEGG)" \
             || fail "bundled AOP packs valid, hashed, and MIT-clean (no KEGG)"

assert_contains "aop_ui.py defines EXPLORATORY_DISCLAIMER" "${APP}/aop_ui.py" 'EXPLORATORY_DISCLAIMER ='
assert_contains "aop_ui.py renders EXPLORATORY_DISCLAIMER" "${APP}/aop_ui.py" 'st.warning(EXPLORATORY_DISCLAIMER)'
# Pure-base-R isolation guard: aop_utils.R and run_aop.R must never source utils.R or load heavy Bioconductor stacks.
assert_ok "aop_utils.R and run_aop.R stay Bioconductor-free" \
    bash -c '! grep -E "source\(.*utils\.R|library\((DESeq2|edgeR|sva|DRomics|org\.Hs\.eg\.db)\)" "$1" "$2"' _ \
    "${APP}/scripts/aop_utils.R" "${APP}/scripts/run_aop.R"

# Legacy .xls reading needs xlrd in all install/runtime manifests.
assert_contains "environment.yml includes xlrd" "${APP}/environment.yml" 'xlrd'
assert_contains "setup.sh installs xlrd"        "${APP}/setup.sh"        'xlrd'
assert_contains "run_app.sh installs xlrd"      "${APP}/run_app.sh"      'xlrd'

# Check direct call signatures in aracra_star_app.py and aop_ui.py against local/helper defs.
python3 - "$APP" <<'PY'
import ast, pathlib, sys
app = pathlib.Path(sys.argv[1])

def sig_of(fn: ast.FunctionDef):
    args = fn.args
    pos = [a.arg for a in args.posonlyargs + args.args]
    kwonly = [a.arg for a in args.kwonlyargs]
    pos_only = {a.arg for a in args.posonlyargs}
    return {
        "pos": pos,
        "pos_only": pos_only,
        "kwonly": kwonly,
        "has_vararg": args.vararg is not None,
        "has_kwarg": args.kwarg is not None,
        "n_required_pos": len(pos) - len(args.defaults),
        "req_kwonly": {
            a.arg for a, d in zip(args.kwonlyargs, args.kw_defaults) if d is None
        },
        "allowed_kw": set(pos) - pos_only | set(kwonly),
    }

mod_defs_cache = {}
for mod_name in ("app_helpers", "aop_ui", "aop_helpers"):
    mod_path = app / f"{mod_name}.py"
    if mod_path.is_file():
        mod_tree = ast.parse(mod_path.read_text())
        mod_defs_cache[mod_name] = {
            node.name: sig_of(node)
            for node in mod_tree.body
            if isinstance(node, ast.FunctionDef)
        }

errors = []
checked = 0
for caller_name, imports in [
    ("aracra_star_app.py", ("app_helpers", "aop_ui", "aop_helpers")),
    ("aop_ui.py", ("app_helpers", "aop_helpers")),
]:
    caller_tree = ast.parse((app / caller_name).read_text())
    sigs = {
        node.name: sig_of(node)
        for node in caller_tree.body
        if isinstance(node, ast.FunctionDef)
    }
    for mod_name in imports:
        mdefs = mod_defs_cache.get(mod_name, {})
        for node in caller_tree.body:
            if isinstance(node, ast.ImportFrom) and node.module == mod_name:
                for alias in node.names:
                    if alias.name in mdefs:
                        sigs[alias.asname or alias.name] = mdefs[alias.name]
    for node in ast.walk(caller_tree):
        if not isinstance(node, ast.Call) or not isinstance(node.func, ast.Name):
            continue
        name = node.func.id
        if name not in sigs:
            continue
        if any(isinstance(a, ast.Starred) for a in node.args) or any(k.arg is None for k in node.keywords):
            continue
        s = sigs[name]
        checked += 1
        n_pos = len(node.args)
        kw_names = [k.arg for k in node.keywords]
        if not s["has_vararg"] and n_pos > len(s["pos"]):
            errors.append(f"{caller_name}:{node.lineno}: {name}() got {n_pos} positional args, max {len(s['pos'])}")
        for kw in kw_names:
            if not s["has_kwarg"] and kw not in s["allowed_kw"]:
                errors.append(f"{caller_name}:{node.lineno}: {name}() unexpected keyword '{kw}'")
        if not s["has_vararg"] and not s["has_kwarg"]:
            bound = set(s["pos"][:n_pos]) | set(kw_names)
            missing_pos = [p for p in s["pos"][:s["n_required_pos"]] if p not in bound]
            missing_kw = sorted(k for k in s["req_kwonly"] if k not in kw_names)
            if missing_pos:
                errors.append(f"{caller_name}:{node.lineno}: {name}() missing required arg(s): {', '.join(missing_pos)}")
            if missing_kw:
                errors.append(f"{caller_name}:{node.lineno}: {name}() missing required kw-only arg(s): {', '.join(missing_kw)}")

print(f"  checked {checked} direct call(s) across aracra_star_app.py and aop_ui.py")
if errors:
    for e in errors:
        print("  FAIL  " + e)
    sys.exit(1)
PY
[ $? -eq 0 ] && pass "app call signatures match local/helper defs" \
             || fail "app call signatures match local/helper defs"

section "Security and crash guards"
assert_contains "run_app.sh: binds 127.0.0.1 by default" \
    "${APP}/run_app.sh" 'BIND_ADDR="${ARACRA_BIND_ADDR:-127.0.0.1}"'
assert_absent "run_app.sh: no 0.0.0.0 fallback default" "${APP}/run_app.sh" ':-0.0.0.0'
# The only assignment of 0.0.0.0 allowed is the explicit --lan branch.
assert_ok "run_app.sh: 0.0.0.0 only behind --lan" \
    bash -c '! grep -E "BIND_ADDR=.*0\.0\.0\.0" "$1" | grep -vqE "^[[:space:]]*--lan\)"' _ "${APP}/run_app.sh"
# Deleting the user's ~/ncbi/sra removes downloads that are not ours.
assert_ok "main.nf: never deleteDir()s ncbi/sra" \
    bash -c '! grep -B5 -A1 "deleteDir" "$1" | grep -qE "ncbi.*sra"' _ "${APP}/main.nf"
assert_absent "run_dromics.R: no f\$fits[[ indexing" "${APP}/scripts/run_dromics.R" 'f$fits[['

section "Documented defaults match code defaults"
python3 - "$ROOT" <<'PY'
import sys, re, pathlib
root = pathlib.Path(sys.argv[1])
r  = (root/"ARACRA"/"scripts"/"run_dromics.R").read_text()
app = (root/"ARACRA"/"aracra_star_app.py").read_text()

def r_default(opt):
    m = re.search(r'make_option\("--%s".*?default\s*=\s*([^,\)]+)' % opt, r, re.S)
    return m.group(1).strip() if m else None

bad = []
# niter: was 20000L in the script but 1000 in the app/README.
if r_default("niter") not in ("1000L", "1000"):
    bad.append("niter: run_dromics.R=%s, app=1000" % r_default("niter"))
if '"dr_niter":         1000' not in app and '"dr_niter": 1000' not in app:
    bad.append("app dr_niter default is not 1000")
for b in bad: print("  FAIL  " + b)
sys.exit(1 if bad else 0)
PY
[ $? -eq 0 ] && pass "bootstrap iteration default agrees (script/app)" \
             || fail "bootstrap iteration default agrees (script/app)"

summary
