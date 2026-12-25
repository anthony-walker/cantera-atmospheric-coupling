#!/bin/bash
# Build tables and figures from whatever has finished, and zip them.
#   bash aws/collect.sh      -> results-atmos.zip
set -uo pipefail     # no -e: one missing input must not block the rest
source "$(dirname "${BASH_SOURCE[0]}")/config.sh"
sc_activate
cd "$SC_ROOT"; mkdir -p logs
{ echo "commit: $(git rev-parse HEAD)"; echo "cantera: $SC_CANTERA_REPO $SC_CANTERA_COMMIT"
  echo "--- local changes"; git status --short -uno; } > PROVENANCE.txt
git diff HEAD -- '*.py' '*.sh' > uncommitted.patch
PROBLEMS=0
step() { echo "--- $*"; "$@" || { echo "PROBLEM: $*"; PROBLEMS=$((PROBLEMS+1)); }; }
{
    echo "collected $(date -u '+%F %T') UTC"; cat PROVENANCE.txt
    echo "--- machine"; cat /sys/devices/virtual/dmi/id/product_name 2>/dev/null; lscpu 2>/dev/null
    echo "--- status"; python aws/run.py status
    echo "--- packages"; conda list
} > MANIFEST.txt 2>&1

cd "$SC_ROOT/study/postprocess"; mkdir -p out
step python condensable_budget.py ../tier1 --csv out/budget_tier1.csv
step python soa_analysis.py ../lto --csv out/soa_lto.csv
step python soa_analysis.py ../lto-surro --csv out/soa_lto_surro.csv
step python plot_condensable_budget.py out/budget_tier1.csv -o out/condensable-budget.pdf
step python plot_soa.py out/soa_lto.csv -o out/soa-precursors.pdf
for c in 0.3-0.50-s0 0.3-0.10-s600 0.3-0.10-s3000; do
    echo "=== case $c ==="; python photochemical_fate.py ../tier2 --case $c; echo
done > out/tier2_matched_local.txt || PROBLEMS=$((PROBLEMS+1))
python exit_seeding_compare.py > out/exit_seeding_compare.txt || PROBLEMS=$((PROBLEMS+1))
cd "$SC_ROOT"
if [ -d aws/reference-mac ]; then python aws/compare_reference.py 2>&1 | tee logs/compare-with-mac.txt; fi
rm -f results-atmos.zip
zip -qr results-atmos.zip MANIFEST.txt PROVENANCE.txt uncommitted.patch logs cac/data/verification \
    study/postprocess/out study/tier1 study/tier2 study/lto study/lto-surro study/sens-exit
echo "collect finished with $PROBLEMS problem(s): $(ls -lh results-atmos.zip | awk '{print $5, $9}')"
exit $((PROBLEMS > 0))
