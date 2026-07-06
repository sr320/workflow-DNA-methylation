#!/usr/bin/env bash
# =============================================================================
# validate_config.sh  —  Pre-flight check before running bismark_wgbs.sh
#
# Usage:  bash validate_config.sh --config config.env
# =============================================================================
set -euo pipefail

CONFIG=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --config) CONFIG="$2"; shift 2 ;;
    *) echo "Usage: $0 --config <config.env>"; exit 1 ;;
  esac
done

[[ -z "$CONFIG" ]] && { echo "ERROR: --config required"; exit 1; }
[[ -f "$CONFIG" ]] || { echo "ERROR: $CONFIG not found"; exit 1; }

# shellcheck source=/dev/null
source "$CONFIG"

# Load the tool environment exactly as the pipeline does
if declare -f load_environment >/dev/null; then
  echo "Loading tool environment via load_environment()..."
  load_environment || echo "  (load_environment returned non-zero — check module/conda names)"
fi

ok=0; fail=0

check() {
  local label="$1" result="$2" msg="$3"
  if [[ "$result" == "pass" ]]; then
    echo "  ✔  $label"
    ok=$((ok + 1))
  else
    echo "  ✘  $label — $msg"
    fail=$((fail + 1))
  fi
}

echo ""
echo "=== Roberts Lab WGBS pipeline — config validation ==="
echo "    Config: $CONFIG"
echo ""

echo "--- Required paths ---"
[[ -d "$GENOME_FOLDER" ]]       && check "GENOME_FOLDER exists"   pass "" \
                                || check "GENOME_FOLDER exists"   fail "$GENOME_FOLDER not found"
[[ -d "$READS_DIR" ]]           && check "READS_DIR exists"       pass "" \
                                || check "READS_DIR exists"       fail "$READS_DIR not found"

echo ""
echo "--- Bismark tools (from BISMARK_DIR or PATH) ---"
# Resolve bismark the same way the pipeline does
if [[ -n "${BISMARK_DIR:-}" ]]; then
  bismark_cmd="${BISMARK_DIR%/}/bismark"
  [[ -x "$bismark_cmd" ]] && check "bismark ($bismark_cmd)" pass "" \
                          || check "bismark"                fail "$bismark_cmd not executable"
else
  command -v bismark &>/dev/null && check "bismark (PATH: $(command -v bismark))" pass "" \
                                 || check "bismark on PATH" fail "not found — set BISMARK_DIR or fix load_environment()"
fi
# bowtie2 only needs to be findable by bismark; warn if neither set nor on PATH
if [[ -n "${BOWTIE2_DIR:-}" ]]; then
  [[ -x "${BOWTIE2_DIR%/}/bowtie2" ]] && check "bowtie2 (${BOWTIE2_DIR})" pass "" \
                                      || check "bowtie2"                  fail "${BOWTIE2_DIR}/bowtie2 not executable"
else
  command -v bowtie2 &>/dev/null && check "bowtie2 (PATH)" pass "" \
                                 || check "bowtie2 (optional if bismark finds it)" fail "not on PATH"
fi

echo ""
echo "--- External tools ---"
for tool in trim_galore fastqc; do
  command -v "$tool" &>/dev/null \
    && check "$tool in PATH" pass "" \
    || check "$tool in PATH" fail "not found (install via conda or pip)"
done
if command -v multiqc &>/dev/null; then
  check "multiqc in PATH (optional)" pass ""
else
  echo "  ℹ  multiqc not found (optional) — stage 8 (multiqc) will be skipped"
fi

echo ""
echo "--- Read files ---"
r1_count=$(find "${READS_DIR}" -name "${R1_PATTERN:-*_R1*.fastq.gz}" -type f 2>/dev/null | wc -l)
if [[ $r1_count -gt 0 ]]; then
  check "R1 files found (${r1_count})" pass ""
  # Check R2 pairing
  pair_fail=0
  while IFS= read -r r1; do
    r2="${r1/${R1_TAG:-_R1}/${R2_TAG:-_R2}}"
    [[ -f "$r2" ]] || { echo "  ✘  R2 missing for: $(basename "$r1")"; pair_fail=$((pair_fail + 1)); fail=$((fail + 1)); }
  done < <(find "${READS_DIR}" -name "${R1_PATTERN:-*_R1*.fastq.gz}" -type f | sort)
  [[ $pair_fail -eq 0 ]] && check "All R1/R2 pairs matched" pass ""
else
  check "R1 files found" fail "0 files matching '${R1_PATTERN:-*_R1*.fastq.gz}' in ${READS_DIR}"
fi

echo ""
echo "--- Genome index ---"
if [[ -d "${GENOME_FOLDER}/Bisulfite_Genome" ]]; then
  check "Bisulfite_Genome index exists" pass ""
else
  echo "  ℹ  Bisulfite_Genome not found — run with --stages genome_prep first"
fi

echo ""
echo "=== Summary: ${ok} passed, ${fail} failed ==="
echo ""
[[ $fail -eq 0 ]] && echo "All checks passed. Ready to run bismark_wgbs.sh." && exit 0
echo "Fix the issues above before running the pipeline." && exit 1
