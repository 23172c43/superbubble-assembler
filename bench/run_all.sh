#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

OUT_DIR="${1:-bench/out}"
K="${K:-31}"
LENGTH="${LENGTH:-12000}"
COVERAGE="${COVERAGE:-30}"
SEED="${SEED:-42}"

rm -rf "$OUT_DIR"
mkdir -p "$OUT_DIR"

echo "==> Step 1: Simulating diploid genome and reads..."
python3 -m bench.simulate \
  --out-dir "$OUT_DIR" \
  --length "$LENGTH" \
  --coverage "$COVERAGE" \
  --seed "$SEED"

METRICS_TSV="$OUT_DIR/metrics.tsv"

for MODE in A B C; do
  echo "==> Step 2 ($MODE): Running assembler (mode=$MODE, k=$K)..."
  CTG_FA="$OUT_DIR/ctg_${MODE}.fa"
  STATS_JSON="$OUT_DIR/stats_${MODE}.json"
  EVAL_JSON="$OUT_DIR/eval_${MODE}.json"

  python3 -m assembler.cli \
    --mode "$MODE" \
    --k "$K" \
    "$OUT_DIR/reads.fq" \
    -o "$CTG_FA" \
    --stats-json "$STATS_JSON"

  echo "==> Step 3 ($MODE): Evaluating contigs..."
  python3 -m bench.evaluate \
    --contigs "$CTG_FA" \
    --hap1 "$OUT_DIR/hap1.fa" \
    --hap2 "$OUT_DIR/hap2.fa" \
    --truth "$OUT_DIR/truth_variants.tsv" \
    --label "Mode_${MODE}" \
    --json-out "$EVAL_JSON" \
    --tsv-append "$METRICS_TSV"
done

echo "==> Step 4: Generating comparison plots..."
python3 -m bench.plots --metrics "$METRICS_TSV" --out-dir "$OUT_DIR"

echo ""
echo "==> Summary metrics ($METRICS_TSV):"
column -t -s $'\t' "$METRICS_TSV" || cat "$METRICS_TSV"
