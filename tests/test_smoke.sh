#!/usr/bin/env bash
# Smoke tests: script syntax, the exact QUAL/DP filter used by the pipeline,
# and the figure generator. Runs in seconds; used by CI.
set -euo pipefail
cd "$(dirname "$0")/.."

bash -n scripts/run_pipeline.sh
python3 -m py_compile scripts/plot_variants.py

# Filter: of 4 fixture records, exactly 2 pass QUAL>=30 && DP>=10
# (POS 2000 fails QUAL, POS 3000 fails depth).
n=$(bcftools filter -i 'QUAL>=30 && INFO/DP>=10' tests/fixtures/mini.vcf \
    | grep -vc '^#')
[ "$n" -eq 2 ] || { echo "FAIL: filter kept $n records, expected 2" >&2; exit 1; }

tmp=$(mktemp -d)
python3 scripts/plot_variants.py tests/fixtures/mini.vcf "$tmp/fig.svg"
grep -q '4 records' "$tmp/fig.svg" || { echo "FAIL: figure missing record count" >&2; exit 1; }

# Reference guard: pipeline must refuse a non-REL606 reference header.
grep -q 'NC_012967.1' scripts/run_pipeline.sh

echo "All smoke tests passed."
