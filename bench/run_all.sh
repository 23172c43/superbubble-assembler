#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

BASE_OUT="${1:-bench/out}"
K="${K:-31}"
LENGTH="${LENGTH:-12000}"
COVERAGE="${COVERAGE:-36}"
SEED="${SEED:-42}"
SCENARIOS="${SCENARIOS:-diploid repeats metagenome}"

rm -rf "$BASE_OUT"
mkdir -p "$BASE_OUT"

for SCENARIO in $SCENARIOS; do
  OUT_DIR="$BASE_OUT/$SCENARIO"
  mkdir -p "$OUT_DIR"

  echo "============================================================"
  echo "==> Scenario: $SCENARIO"
  echo "============================================================"

  python3 -m bench.simulate \
    --scenario "$SCENARIO" \
    --out-dir "$OUT_DIR" \
    --length "$LENGTH" \
    --coverage "$COVERAGE" \
    --seed "$SEED"

  METRICS_TSV="$OUT_DIR/metrics.tsv"

  for MODE in A B C D; do
    CTG_FA="$OUT_DIR/ctg_${MODE}.fa"
    STATS_JSON="$OUT_DIR/stats_${MODE}.json"
    EVAL_JSON="$OUT_DIR/eval_${MODE}.json"

    python3 -m assembler.cli \
      --mode "$MODE" \
      --k "$K" \
      "$OUT_DIR/reads.fq" \
      -o "$CTG_FA" \
      --stats-json "$STATS_JSON"

    python3 -m bench.evaluate \
      --contigs "$CTG_FA" \
      --hap1 "$OUT_DIR/hap1.fa" \
      --hap2 "$OUT_DIR/hap2.fa" \
      --truth "$OUT_DIR/truth_variants.tsv" \
      --label "Mode_${MODE}" \
      --stats-json "$STATS_JSON" \
      --json-out "$EVAL_JSON" \
      --tsv-append "$METRICS_TSV"
  done

  python3 -m bench.plots \
    --metrics "$METRICS_TSV" \
    --out-dir "$OUT_DIR" \
    --title "Superbubble Assembler Benchmark ($SCENARIO)"

  echo ""
  echo "==> Summary metrics ($METRICS_TSV):"
  column -t -s $'\t' "$METRICS_TSV" || cat "$METRICS_TSV"
  echo ""
done
