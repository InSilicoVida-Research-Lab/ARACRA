#!/usr/bin/env bash
# =============================================================================
#  run_tests.sh — ARACRA test entrypoint
#
#    bash tests/run_tests.sh            static + unit + preflight (seconds, no install)
#    bash tests/run_tests.sh --solve    + conda solve dry-run (~2-5 min)
#    bash tests/run_tests.sh --fixture  + end-to-end statistics (~5 min)
#    bash tests/run_tests.sh --pathway  + pathway-level tPOD, real gene IDs (~1-2 min)
#    bash tests/run_tests.sh --aop      + generic AOP engine fixture (seconds)
#    bash tests/run_tests.sh --all      everything
#    bash tests/run_tests.sh --complexity   report only
#
#  The tiers are ordered by cost. Nothing here installs anything or touches
#  ~/databases; the fixture writes only inside tests/.out/.
# =============================================================================
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "${HERE}/.." && pwd)"

RUN_SOLVE=false
RUN_FIXTURE=false
RUN_PATHWAY=false
RUN_AOP=false
ONLY_COMPLEXITY=false
case "${1:-}" in
    --solve)      RUN_SOLVE=true ;;
    --fixture)    RUN_FIXTURE=true ;;
    --pathway)    RUN_PATHWAY=true ;;
    --aop)        RUN_AOP=true ;;
    --all)        RUN_SOLVE=true; RUN_FIXTURE=true; RUN_PATHWAY=true; RUN_AOP=true ;;
    --complexity) ONLY_COMPLEXITY=true ;;
    "")           ;;
    *) echo "unknown option: $1"; sed -n '4,12p' "$0"; exit 2 ;;
esac

RC=0
banner() { printf "\n\033[1m═══ %s ═══\033[0m\n" "$*"; }

if [ "$ONLY_COMPLEXITY" = true ]; then
    python3 "${HERE}/complexity_report.py" --repo "$ROOT"
    exit 0
fi

banner "1. Static checks"
bash "${HERE}/01_static.sh" || RC=1

banner "1b. Python unit tests"
if PYTHONDONTWRITEBYTECODE=1 python3 -m unittest discover -s "${HERE}" -p "test_*.py" -v; then
    UNIT_RESULT="passed"
else
    UNIT_RESULT="FAILED"
    RC=1
fi

banner "1c. Base-R unit tests"
if command -v Rscript >/dev/null 2>&1; then
    if Rscript "${HERE}/test_r_units.R"; then
        R_UNIT_RESULT="passed"
    else
        R_UNIT_RESULT="FAILED"
        RC=1
    fi
else
    R_UNIT_RESULT="skipped (Rscript not installed)"
    printf "  skip  Rscript not installed\n"
fi

banner "2. Preflight (this machine)"
bash "${HERE}/02_preflight.sh" || RC=1

if [ "$RUN_SOLVE" = true ]; then
    banner "3. Dependency solve (dry-run)"
    bash "${HERE}/03_solve.sh" || RC=1
else
    printf "\n\033[1;33m  skipped: dependency solve\033[0m  (add --solve)\n"
fi

if [ "$RUN_FIXTURE" = true ]; then
    banner "4. End-to-end fixture"
    bash "${HERE}/04_fixture.sh" || RC=1
else
    printf "\033[1;33m  skipped: end-to-end fixture\033[0m  (add --fixture)\n"
fi

if [ "$RUN_PATHWAY" = true ]; then
    banner "5. Pathway-level tPOD (real gene IDs)"
    bash "${HERE}/05_pathway_fixture.sh" || RC=1
else
    printf "\033[1;33m  skipped: pathway-level tPOD\033[0m  (add --pathway)\n"
fi

if [ "$RUN_AOP" = true ]; then
    banner "6. Generic AOP Engine fixture"
    bash "${HERE}/06_aop_fixture.sh" || RC=1
else
    printf "\n\033[1;33m  skipped: generic AOP fixture\033[0m  (add --aop)\n"
fi

banner "Complexity"
python3 "${HERE}/complexity_report.py" --repo "$ROOT"

printf "  Python unit tests: %s (counts and skips under 1b above)\n" "$UNIT_RESULT"
printf "  Base-R unit tests: %s\n" "$R_UNIT_RESULT"
if [ "$RC" -eq 0 ]; then
    printf "\033[0;32m  All executed checks passed.\033[0m\n"
else
    printf "\033[0;31m  Some checks failed — see above.\033[0m\n"
fi
printf "  A 'skip' is not a pass; it means the check could not run here.\n\n"
exit $RC
