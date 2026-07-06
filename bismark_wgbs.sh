#!/usr/bin/env bash
# =============================================================================
# bismark_wgbs.sh  —  Roberts Lab WGBS pipeline
#
# Stages:
#   1. genome_prep   – bismark_genome_preparation
#   2. trim          – Trim Galore (paired-end)
#   3. align         – bismark alignment
#   4. dedup         – deduplicate_bismark  (skip with --no-dedup for RRBS)
#   5. extract       – bismark_methylation_extractor → bedGraph/coverage
#   6. coverage2cyt  – per-CpG cytosine report (merged CpG, zero-based)
#   7. report        – bismark2report + bismark2summary
#   8. multiqc       – aggregate QC (optional, requires multiqc)
#
# Usage:
#   bismark_wgbs.sh --config config.env [--stages all|1,3,5] [--dry-run]
#
# See config.env.template for all tuneable parameters.
# =============================================================================
set -euo pipefail
IFS=$'\n\t'

# ── helpers ──────────────────────────────────────────────────────────────────
log()  { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" >&2; }
die()  { log "ERROR: $*"; exit 1; }
warn() { log "WARN:  $*"; }

usage() {
cat <<EOF
Usage: $(basename "$0") --config <config.env> [options]

Required:
  --config <file>   Path to config.env (copy and edit config.env.template)

Options:
  --stages <list>   Comma-separated stage names or numbers to run
                    Names: genome_prep,trim,align,dedup,extract,cov2cyt,report,multiqc
                    Numbers: 1-8   (default: all except genome_prep)
  --no-dedup        Skip deduplication (use for RRBS / amplicon / target-enrich)
  --dry-run         Print commands without executing
  --help            Show this help

Examples:
  # Full run from trimming through reports (typical WGBS):
  $(basename "$0") --config config.env

  # Only re-run extraction and cytosine report on existing BAMs:
  $(basename "$0") --config config.env --stages extract,cov2cyt

  # Build genome index only:
  $(basename "$0") --config config.env --stages genome_prep
EOF
exit 0
}

# ── defaults ─────────────────────────────────────────────────────────────────
CONFIG=""
RUN_STAGES="trim,align,dedup,extract,cov2cyt,report"
NO_DEDUP=0
DRY_RUN=0

# ── parse args ────────────────────────────────────────────────────────────────
while [[ $# -gt 0 ]]; do
  case "$1" in
    --config)    CONFIG="$2"; shift 2 ;;
    --stages)    RUN_STAGES="$2"; shift 2 ;;
    --no-dedup)  NO_DEDUP=1; shift ;;
    --dry-run)   DRY_RUN=1; shift ;;
    --help|-h)   usage ;;
    *) die "Unknown argument: $1" ;;
  esac
done

[[ -z "$CONFIG" ]] && die "--config is required. See config.env.template."
[[ -f "$CONFIG" ]] || die "Config file not found: $CONFIG"

# shellcheck source=/dev/null
source "$CONFIG"

# ── Load the tool environment (module / conda / PATH) ──────────────────────────
if declare -f load_environment >/dev/null; then
  log "Loading tool environment via load_environment()"
  load_environment
fi

# ── Resolve tool binaries ──────────────────────────────────────────────────────
# BISMARK_DIR / BOWTIE2_DIR may be empty → use binaries from PATH.
if [[ -n "${BISMARK_DIR:-}" ]]; then
  BISMARK_BIN="${BISMARK_DIR%/}/"
else
  BISMARK_BIN=""
fi
# Optional bowtie2 path flag for bismark commands
BOWTIE2_FLAG=()
ALIGNER_FLAG=()
if [[ -n "${BOWTIE2_DIR:-}" ]]; then
  BOWTIE2_FLAG=(--path_to_bowtie "${BOWTIE2_DIR}")
  ALIGNER_FLAG=(--path_to_aligner "${BOWTIE2_DIR}")
fi

# Expand stage aliases (numbers → names)
RUN_STAGES="${RUN_STAGES//1/genome_prep}"
RUN_STAGES="${RUN_STAGES//2/trim}"
RUN_STAGES="${RUN_STAGES//3/align}"
RUN_STAGES="${RUN_STAGES//4/dedup}"
RUN_STAGES="${RUN_STAGES//5/extract}"
RUN_STAGES="${RUN_STAGES//6/cov2cyt}"
RUN_STAGES="${RUN_STAGES//7/report}"
RUN_STAGES="${RUN_STAGES//8/multiqc}"
[[ "$RUN_STAGES" == "all" ]] && RUN_STAGES="genome_prep,trim,align,dedup,extract,cov2cyt,report,multiqc"

should_run() { [[ ",$RUN_STAGES," == *",$1,"* ]]; }

# ── validate required variables ───────────────────────────────────────────────
for var in GENOME_FOLDER READS_DIR OUTPUT_DIR; do
  [[ -z "${!var:-}" ]] && die "Required variable $var not set in $CONFIG"
done
# BISMARK_DIR / BOWTIE2_DIR are optional (empty = use PATH). Verify bismark is
# actually reachable now that the environment has been loaded.
if [[ -n "${BISMARK_BIN}" ]]; then
  [[ -x "${BISMARK_BIN}bismark" ]] || die "bismark not found at ${BISMARK_BIN}bismark"
else
  command -v bismark >/dev/null || die "bismark not on PATH. Set BISMARK_DIR in $CONFIG, or fix load_environment()."
fi

mkdir -p "$OUTPUT_DIR"/{trim,align,dedup,extract,cov2cyt,reports,logs}

# ── dry-run wrapper ───────────────────────────────────────────────────────────
run() {
  if [[ $DRY_RUN -eq 1 ]]; then
    echo "[DRY-RUN] $*"
  else
    log "CMD: $*"
    "$@"
  fi
}

# =============================================================================
# STAGE 1 — genome_prep
# =============================================================================
stage_genome_prep() {
  log "=== Stage 1: bismark_genome_preparation ==="
  [[ -d "${GENOME_FOLDER}/Bisulfite_Genome" ]] && \
    warn "Bisulfite_Genome already exists — skipping. Delete it to force re-prep." && return

  run "${BISMARK_BIN}bismark_genome_preparation" \
    --verbose \
    --parallel "${GENOME_PREP_CORES:-28}" \
    "${ALIGNER_FLAG[@]}" \
    "${GENOME_FOLDER}"
}

# =============================================================================
# STAGE 2 — trim (Trim Galore, paired-end)
# =============================================================================
stage_trim() {
  log "=== Stage 2: Trim Galore ==="
  command -v trim_galore &>/dev/null || die "trim_galore not found in PATH"
  command -v fastqc      &>/dev/null || warn "fastqc not found — --fastqc flag will fail silently"

  local r1_files
  mapfile -t r1_files < <(find "${READS_DIR}" -name "${R1_PATTERN:-*_R1*.fastq.gz}" -type f | sort)
  [[ ${#r1_files[@]} -eq 0 ]] && die "No R1 files found in ${READS_DIR} matching pattern '${R1_PATTERN:-*_R1*.fastq.gz}'"

  for r1 in "${r1_files[@]}"; do
    local r2="${r1/${R1_TAG:-_R1}/${R2_TAG:-_R2}}"
    [[ -f "$r2" ]] || die "R2 not found for $r1 (expected $r2)"
    run trim_galore \
      --paired \
      --cores "${TRIM_CORES:-4}" \
      --fastqc \
      --output_dir "${OUTPUT_DIR}/trim" \
      "$r1" "$r2"
  done
}

# =============================================================================
# STAGE 3 — align
# =============================================================================
stage_align() {
  log "=== Stage 3: bismark alignment ==="
  local trimdir="${OUTPUT_DIR}/trim"
  local outdir="${OUTPUT_DIR}/align"

  mapfile -t r1_vals < <(find "${trimdir}" -name "${TRIM_R1_SUFFIX:-*_R1_001_val_1.fq.gz}" -type f | sort)
  [[ ${#r1_vals[@]} -eq 0 ]] && die "No trimmed R1 files found in ${trimdir}. Run stage: trim first."

  for r1 in "${r1_vals[@]}"; do
    local base
    base=$(basename "$r1" "${TRIM_R1_SUFFIX:-_R1_001_val_1.fq.gz}")
    local r2="${trimdir}/${base}${TRIM_R2_SUFFIX:-_R2_001_val_2.fq.gz}"
    [[ -f "$r2" ]] || die "Trimmed R2 not found: $r2"

    run "${BISMARK_BIN}bismark" \
      "${BOWTIE2_FLAG[@]}" \
      --genome "${GENOME_FOLDER}" \
      -p "${ALIGN_CORES:-4}" \
      ${BISMARK_SCORE_MIN:+--score_min "${BISMARK_SCORE_MIN}"} \
      ${NON_DIRECTIONAL:+--non_directional} \
      -1 "$r1" \
      -2 "$r2" \
      -o "${outdir}"
  done
}

# =============================================================================
# STAGE 4 — dedup
# =============================================================================
stage_dedup() {
  if [[ $NO_DEDUP -eq 1 ]]; then
    warn "Skipping deduplication (--no-dedup). Symlinking BAMs instead."
    for bam in "${OUTPUT_DIR}/align/"*.bam; do
      ln -sf "$(realpath "$bam")" "${OUTPUT_DIR}/dedup/$(basename "${bam%.bam}").deduplicated.bam"
    done
    return
  fi

  log "=== Stage 4: deduplicate_bismark ==="
  mapfile -t bams < <(find "${OUTPUT_DIR}/align" -name "*.bam" -type f | sort)
  [[ ${#bams[@]} -eq 0 ]] && die "No BAM files found in ${OUTPUT_DIR}/align"

  pushd "${OUTPUT_DIR}/dedup" > /dev/null
  for bam in "${bams[@]}"; do
    run "${BISMARK_BIN}deduplicate_bismark" \
      --bam \
      --paired \
      "$bam"
  done
  popd > /dev/null
}

# =============================================================================
# STAGE 5 — methylation extract
# =============================================================================
stage_extract() {
  log "=== Stage 5: bismark_methylation_extractor ==="
  mapfile -t bams < <(find "${OUTPUT_DIR}/dedup" -name "*deduplicated.bam" -type f | sort)
  [[ ${#bams[@]} -eq 0 ]] && die "No deduplicated BAMs in ${OUTPUT_DIR}/dedup. Run stage: dedup first."

  pushd "${OUTPUT_DIR}/extract" > /dev/null
  run "${BISMARK_BIN}bismark_methylation_extractor" \
    --bedGraph \
    --counts \
    --scaffolds \
    --multicore "${EXTRACT_CORES:-14}" \
    --buffer_size "${EXTRACT_BUFFER:-75%}" \
    ${EXTRACT_COMPREHENSIVE:+--comprehensive} \
    ${MERGE_NON_CPG:+--merge_non_CpG} \
    "${bams[@]}"
  popd > /dev/null
}

# =============================================================================
# STAGE 6 — coverage2cytosine
# =============================================================================
stage_cov2cyt() {
  log "=== Stage 6: coverage2cytosine (merged CpG report) ==="
  mapfile -t covs < <(find "${OUTPUT_DIR}/extract" -name "*deduplicated.bismark.cov.gz" -type f | sort)
  [[ ${#covs[@]} -eq 0 ]] && die "No .bismark.cov.gz files in ${OUTPUT_DIR}/extract"

  for cov in "${covs[@]}"; do
    local base
    base=$(basename "$cov" "${COV_SUFFIX:-_trimmed_bismark_bt2.deduplicated.bismark.cov.gz}")
    run "${BISMARK_BIN}coverage2cytosine" \
      --genome_folder "${GENOME_FOLDER}" \
      -o "${base}" \
      --merge_CpG \
      --zero_based \
      "$cov"
    # Move output into cov2cyt dir
    [[ $DRY_RUN -eq 0 ]] && mv -f "${base}"*.cov "${OUTPUT_DIR}/cov2cyt/" 2>/dev/null || true
  done
}

# =============================================================================
# STAGE 7 — report
# =============================================================================
stage_report() {
  log "=== Stage 7: bismark2report + bismark2summary ==="
  pushd "${OUTPUT_DIR}/reports" > /dev/null
  # Link align logs so bismark2report can find them
  find "${OUTPUT_DIR}/align" -name "*_report.txt" -exec ln -sf {} . \; 2>/dev/null || true

  run "${BISMARK_BIN}bismark2report"
  run "${BISMARK_BIN}bismark2summary"
  popd > /dev/null
}

# =============================================================================
# STAGE 8 — multiqc (optional)
# =============================================================================
stage_multiqc() {
  log "=== Stage 8: MultiQC ==="
  if ! command -v multiqc &>/dev/null; then
    warn "multiqc not found in PATH — skipping"
    return
  fi
  run multiqc \
    "${OUTPUT_DIR}" \
    -o "${OUTPUT_DIR}/reports" \
    --filename multiqc_report \
    --force
}

# =============================================================================
# MAIN — dispatch stages
# =============================================================================
log "Starting WGBS pipeline — stages: ${RUN_STAGES}"
log "Config: ${CONFIG}"
log "Output: ${OUTPUT_DIR}"

should_run genome_prep && stage_genome_prep
should_run trim        && stage_trim
should_run align       && stage_align
should_run dedup       && stage_dedup
should_run extract     && stage_extract
should_run cov2cyt     && stage_cov2cyt
should_run report      && stage_report
should_run multiqc     && stage_multiqc

log "Pipeline complete."
