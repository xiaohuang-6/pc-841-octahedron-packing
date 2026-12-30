#!/usr/bin/env bash
set -euo pipefail

# Refuse -O / PYTHONOPTIMIZE so Python assertions cannot be stripped.
if [[ "${PYTHONOPTIMIZE:-}" != "" && "${PYTHONOPTIMIZE:-}" != "0" ]]; then
  echo "ERROR: refusing to run with PYTHONOPTIMIZE=${PYTHONOPTIMIZE}" >&2
  exit 2
fi
for arg in "$@"; do
  if [[ "$arg" == "-O" || "$arg" == "-OO" ]]; then
    echo "ERROR: refusing to run with $arg" >&2
    exit 2
  fi
done

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"

export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

# Ensure zero stale bytecode
rm -rf __pycache__ scripts/__pycache__ cpp/__pycache__
rm -f scripts/*.pyc cpp/*.pyc *.pyc

# Check python -O refusal explicitly
if python3 -O scripts/prove_theorem_1.py >/dev/null 2>&1; then
  echo "ERROR: prove_theorem_1.py did not refuse -O" >&2
  exit 1
fi

echo "=== [1/7] Theorem 1 (GEK audit + Arb delta_inf(2,1) + Fubini ridge-tube) ==="
python3 scripts/prove_theorem_1.py

echo "=== [2/7] Theorem 2 (Radius 6/125 + explicit moving-frame eps_0 + 2D kernel) ==="
python3 scripts/prove_theorem_2.py

echo "=== [3/7] Theorem 3 (Bravais + ABAB twisted + 3D toric code) ==="
python3 scripts/prove_theorem_3.py

echo "=== [4/7] Exact rational 44-axis SAT motif controls ==="
python3 cpp/verify_motif_exact.py

echo "=== [5/7] Dynamic primary-source literature audit ==="
python3 scripts/audit_literature.py

echo "=== [6/7] Zero-warning ISO C++17 cross-check & SAT motif search ==="
g++ -std=c++17 -O2 -Wall -Wextra -Werror cpp/crosscheck.cpp -o cpp/crosscheck
./cpp/crosscheck
rm -f cpp/crosscheck

echo "=== [7/7] 36-test tamper suite, manifest SHA-256, and hygiene ==="
python3 scripts/test_tamper.py
python3 scripts/verify_manifest.py verify
python3 scripts/check_hygiene.py

echo "ALL CHECKS PASSED"
