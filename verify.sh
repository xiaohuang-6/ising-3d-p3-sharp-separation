#!/usr/bin/env bash
set -euo pipefail

export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OMP_NUM_THREADS=1

ROOT="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT"

TMPDIR_RUN="$(mktemp -d)"
trap 'rm -rf "$TMPDIR_RUN"' EXIT

echo "=== [1/4] Primary zero-float exact-arithmetic verifier (isolated -I -B -OO) ==="
env -i PATH="$PATH" PYTHONDONTWRITEBYTECODE=1 python3 -I -B -OO src/verify_all.py --write-json "$TMPDIR_RUN/cert_summary.json"
diff -u data/cert_summary.json "$TMPDIR_RUN/cert_summary.json"
echo "BYTE_IDENTICAL_SUMMARY=PASS"

echo "=== [2/4] Independent cross-verifier & AST zero-float/zero-assert audit ==="
env -i PATH="$PATH" PYTHONDONTWRITEBYTECODE=1 python3 -I -B -OO src/independent_check.py "$TMPDIR_RUN/cert_summary.json" src/verify_all.py

echo "=== [3/4] Flag-invariance replay check (default flags, -B) ==="
env -i PATH="$PATH" PYTHONDONTWRITEBYTECODE=1 python3 -B src/verify_all.py --write-json "$TMPDIR_RUN/cert_summary_2.json" > /dev/null
diff -u "$TMPDIR_RUN/cert_summary.json" "$TMPDIR_RUN/cert_summary_2.json"
echo "REPLAY_FLAGS_INVARIANT=PASS"

echo "=== [4/4] 16-case adversarial tamper suite ==="
env -i PATH="$PATH" PYTHONDONTWRITEBYTECODE=1 python3 -I -B -OO src/verify_all.py --tamper
