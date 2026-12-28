#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT_DIR"

echo "=== BrightBurrow Labs D05 Deterministic Offline Verification ==="
echo "[1/4] Recomputing Phase 1 calibration & verifying 0.00e+00 drift..."
uv run --with scipy --with numpy --with pandas --with scikit-learn --with statsmodels --with pyarrow \
  python3 scripts/recompute_calibration.py

echo "[2/4] Verifying 20-variant shortlist, 15-mer peptides, 3D RSA, gnomAD v4, 0-prior-art & fact_sheet invariants..."
uv run --with pandas --with pyarrow \
  python3 scripts/verify_shortlist_integrity.py

echo "[3/4] Regenerating deterministic 300 DPI PNG + vector PDF figures (SOURCE_DATE_EPOCH=1766908800)..."
SOURCE_DATE_EPOCH=1766908800 uv run --with matplotlib --with numpy --with pandas --with pyarrow \
  python3 scripts/generate_figures.py

echo "[4/4] Verifying SHA256SUMS.txt across frozen data, scripts, figures, dossiers, and paper..."
shasum -a 256 -c SHA256SUMS.txt

echo "=== ALL CHECKS PASSED (D05) ==="
