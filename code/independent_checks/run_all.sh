#!/bin/sh
# Run every independent check program and write its output to outputs/<name>.txt.
# Each program prints its comparisons and ends with the line RESULT: PASS.
# Needs Python 3.10 or later with numpy, scipy and sympy (used by some programs).
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
run() {
  topic="$1"; shift
  mkdir -p "$topic/outputs"
  for name in "$@"; do
    (cd "$topic/code" && python3 -I -B "$name.py" > "../outputs/$name.txt" 2>&1)
    last=$(tail -n 1 "$topic/outputs/$name.txt")
    echo "$topic/$name: $last"
    [ "$last" = "RESULT: PASS" ] || { echo "FAILED: $topic/$name" >&2; exit 1; }
  done
}
run sections_1-4_appendices_A-B appendix_b bounds designs intro_claims pooling random_releases sampling screening
run section_5_appendix_C c01_base c02_vote_fee c03_joint c04_global c05_priors_regret c06_late c07_jointlaw c08_game c09_independent c10_figures
run sections_6-7_10-11_appendices_F-G appG_nodes lagchecks pilot_dp pricing procure_checks procure_extra renewal sec6_checks sec7_table
run sections_8-9_appendices_D-E check_D_archshift check_D_sensitivity check_D_wide_validate check_s8_numbers check_s8_price check_s8_procure check_s9_investigation check_s9_regions check_s9_robust profile_polytope
echo 'All independent checks end with RESULT: PASS.'
