#!/bin/sh
# Rerun every program in replication/ in dependency order.
# The programs rewrite the saved results in replication/*/results, the
# top-level JSON files in replication/ and the generated TikZ inputs in figures/.
# Python 3.10 or later, standard library only. Keep assertions enabled (no -O).
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
for module in m1 m2 m3; do
  (cd "replication/$module" && python3 -B code/verify.py)
done
python3 -B replication/bridge.py
python3 -B replication/illustrate.py
python3 -B replication/continuous.py
for group in id dynamic office coupled independent drift; do
  python3 -B "replication/check_${group}8.py"
done
python3 -B replication/drift.py
python3 -B replication/verify_drift8.py
python3 -B replication/check_margins.py
for check in broadcheck independent incidence generate sensitivity archive table; do
  python3 -B "replication/r2/$check.py"
done
for check in control recheck generate robust figures; do
  python3 -B "replication/discovery/$check.py"
done
for check in controls independent generate verify expiry figures; do
  python3 -B "replication/revisions/$check.py"
done
for check in identification dynamics robust discovery feedback integration private_audit verify_private; do
  python3 -B "replication/final/$check.py"
done
echo 'All programs in replication/ finished without a failed assertion.'
