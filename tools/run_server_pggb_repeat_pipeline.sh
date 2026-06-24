#!/usr/bin/env bash
set -euo pipefail

# Server wrapper for the PGGB -> pggb-preserving repeat-aware pipeline.
#
# Two supported modes:
#   1. FASTA mode: collect sample FASTA records, run pggb, then build the hybrid
#      repeat-aware graph.
#   2. GFA mode: set SOURCE_GFA to an existing pggb GFA and skip pggb.
#
# Typical server examples:
#
#   # Build pggb from your own full-sequence FASTA files.
#   INPUT_FASTA_DIRS=/data/me/IRF2BPL/sample_seqs \
#   OUT_DIR=/data/me/IRF2BPL/pggb_repeat_outputs \
#   RUN_NAME=my_samples_20260624 \
#   AUTO_REPEAT_WINDOW=1 \
#   bash tools/run_server_pggb_repeat_pipeline.sh
#
#   # Reuse an existing pggb GFA from the project data directory.
#   SOURCE_GFA=/data/me/IRF2BPL/pggb/IRF2BPL.HPRC.fa.3034e58.11fba48.904d69e.smooth.final.gfa \
#   OUT_DIR=/data/me/IRF2BPL/outputs/server_hybrid_from_gfa \
#   RUN_NAME=HPRC_fixed_250_360 \
#   REPEAT_START=250 REPEAT_END=360 \
#   bash tools/run_server_pggb_repeat_pipeline.sh
#
# Important environment variables:
#   SOURCE_GFA=/path/to/pggb.smooth.final.gfa       # skip pggb, use existing GFA
#   INPUT_FASTA_DIRS=/dir/a,/dir/b                  # FASTA mode input roots
#   FASTA_LIST=/path/to/fastas.txt                  # optional one FASTA path per line
#   EXTRA_DIRS=/path/to/more_fastas                 # appended to FASTA roots
#   INCLUDE_REPEAT_DIR=0                            # 1 also adds REPEAT_DIR in FASTA mode
#   OUT_DIR=/path/to/output_root
#   RUN_NAME=all_samples_20260624
#   THREADS=48
#   REPEAT_START=250
#   REPEAT_END=360
#   REPEAT_REGIONS=/path/to/repeat_regions.tsv      # sample/path,start,end
#   AUTO_REPEAT_WINDOW=0                            # 1/true to detect per path
#   AUTO_MIN_REPEAT_UNITS=8
#   AUTO_MAX_INTERRUPT_BP=6
#   MOTIFS="CAG CAA GCG GCC"                        # optional override
#   MIN_CORE_SUPPORT=0.5
#   MIN_ALT_SUPPORT=2
#   FILTER_LOW_SUPPORT=0                            # off preserves every path
#   SHOW_PRIVATE_EVENTS=0
#   SORT_BY=total,CAG,path-pattern,sample-name
#   PGGB_SEGMENT_LENGTH=200
#   PGGB_BLOCK_LENGTH=500
#   PGGB_IDENTITY=90
#   PRECHECK_ONLY=0                                 # 1 validates inputs then exits

die() {
  echo "ERROR: $*" >&2
  exit 1
}

warn() {
  echo "WARN: $*" >&2
}

enabled() {
  case "${1:-}" in
    1|true|TRUE|yes|YES|on|ON) return 0 ;;
    *) return 1 ;;
  esac
}

require_command() {
  command -v "$1" >/dev/null 2>&1 || die "Required command not found: $1"
}

append_csv_dirs() {
  local csv="${1:-}"
  [[ -z "${csv}" ]] && return 0
  local item
  IFS=',' read -r -a _csv_items <<< "${csv}"
  for item in "${_csv_items[@]}"; do
    [[ -n "${item}" ]] && INPUT_DIRS+=("${item}")
  done
}

validate_gfa() {
  local gfa="$1"
  [[ -s "${gfa}" ]] || die "GFA does not exist or is empty: ${gfa}"
  local counts segments paths
  counts="$(awk 'BEGIN{s=0;p=0} $1=="S"{s++} $1=="P" || $1=="W"{p++} END{print s "\t" p}' "${gfa}")"
  segments="${counts%%$'\t'*}"
  paths="${counts##*$'\t'}"
  [[ "${segments}" -gt 0 ]] || die "GFA has no S segment lines: ${gfa}"
  [[ "${paths}" -gt 1 ]] || die "GFA needs at least two P/W paths for comparison; found ${paths}: ${gfa}"
  echo "${segments}"$'\t'"${paths}"
}

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
PROJECT_DATA_DIR_NAME="${PROJECT_DATA_DIR_NAME:-$'\346\225\260\346\215\256'}"
DATA_DIR="${DATA_DIR:-${REPO_DIR}/${PROJECT_DATA_DIR_NAME}}"

SOURCE_GFA="${SOURCE_GFA:-${INPUT_GFA:-}}"
INPUT_FASTA_DIRS="${INPUT_FASTA_DIRS:-}"
FASTA_LIST="${FASTA_LIST:-}"
REPEAT_DIR="${REPEAT_DIR:-${REPO_DIR}/IRF2BPL/sample_repeats}"
SEQ_DIR="${SEQ_DIR:-${REPO_DIR}/IRF2BPL/sample_seqs}"
OUT_DIR="${OUT_DIR:-${REPO_DIR}/outputs/pggb_repeat_pipeline}"
EXTRA_DIRS="${EXTRA_DIRS:-}"
INCLUDE_REPEAT_DIR="${INCLUDE_REPEAT_DIR:-0}"
RUN_NAME="${RUN_NAME:-$(date +%Y%m%d_%H%M%S)}"
THREADS="${THREADS:-48}"
REPEAT_START="${REPEAT_START:-250}"
REPEAT_END="${REPEAT_END:-360}"
REPEAT_REGIONS="${REPEAT_REGIONS:-}"
AUTO_REPEAT_WINDOW="${AUTO_REPEAT_WINDOW:-0}"
AUTO_MIN_REPEAT_UNITS="${AUTO_MIN_REPEAT_UNITS:-8}"
AUTO_MAX_INTERRUPT_BP="${AUTO_MAX_INTERRUPT_BP:-6}"
MOTIFS="${MOTIFS:-}"
MIN_CORE_SUPPORT="${MIN_CORE_SUPPORT:-0.5}"
MIN_ALT_SUPPORT="${MIN_ALT_SUPPORT:-2}"
FILTER_LOW_SUPPORT="${FILTER_LOW_SUPPORT:-0}"
SHOW_PRIVATE_EVENTS="${SHOW_PRIVATE_EVENTS:-0}"
SORT_BY="${SORT_BY:-total,CAG,path-pattern,sample-name}"
PGGB_SEGMENT_LENGTH="${PGGB_SEGMENT_LENGTH:-200}"
PGGB_BLOCK_LENGTH="${PGGB_BLOCK_LENGTH:-500}"
PGGB_IDENTITY="${PGGB_IDENTITY:-90}"
PRECHECK_ONLY="${PRECHECK_ONLY:-0}"

RUN_DIR="${OUT_DIR}/${RUN_NAME}"
COMBINED_FASTA="${RUN_DIR}/all_samples.fa"
MANIFEST="${RUN_DIR}/input_manifest.tsv"
RUN_MANIFEST="${RUN_DIR}/run_manifest.tsv"
PGGB_OUT="${RUN_DIR}/pggb"
HYBRID_OUT="${RUN_DIR}/repeat_aware_hybrid"

mkdir -p "${RUN_DIR}" "${HYBRID_OUT}"

require_command awk
require_command sort
require_command python

if [[ -n "${REPEAT_REGIONS}" ]]; then
  [[ -s "${REPEAT_REGIONS}" ]] || die "REPEAT_REGIONS does not exist or is empty: ${REPEAT_REGIONS}"
fi

printf "key\tvalue\n" > "${RUN_MANIFEST}"
{
  printf "repo_dir\t%s\n" "${REPO_DIR}"
  printf "data_dir\t%s\n" "${DATA_DIR}"
  printf "run_dir\t%s\n" "${RUN_DIR}"
  printf "source_gfa\t%s\n" "${SOURCE_GFA:-}"
  printf "input_fasta_dirs\t%s\n" "${INPUT_FASTA_DIRS:-}"
  printf "repeat_dir\t%s\n" "${REPEAT_DIR}"
  printf "seq_dir\t%s\n" "${SEQ_DIR}"
  printf "extra_dirs\t%s\n" "${EXTRA_DIRS:-}"
  printf "include_repeat_dir\t%s\n" "${INCLUDE_REPEAT_DIR}"
  printf "fasta_list\t%s\n" "${FASTA_LIST:-}"
  printf "repeat_start\t%s\n" "${REPEAT_START}"
  printf "repeat_end\t%s\n" "${REPEAT_END}"
  printf "repeat_regions\t%s\n" "${REPEAT_REGIONS:-}"
  printf "auto_repeat_window\t%s\n" "${AUTO_REPEAT_WINDOW}"
  printf "auto_min_repeat_units\t%s\n" "${AUTO_MIN_REPEAT_UNITS}"
  printf "auto_max_interrupt_bp\t%s\n" "${AUTO_MAX_INTERRUPT_BP}"
  printf "motifs\t%s\n" "${MOTIFS:-default}"
  printf "min_core_support\t%s\n" "${MIN_CORE_SUPPORT}"
  printf "min_alt_support\t%s\n" "${MIN_ALT_SUPPORT}"
  printf "filter_low_support\t%s\n" "${FILTER_LOW_SUPPORT}"
  printf "show_private_events\t%s\n" "${SHOW_PRIVATE_EVENTS}"
  printf "sort_by\t%s\n" "${SORT_BY}"
} >> "${RUN_MANIFEST}"

FINAL_GFA=""
if [[ -n "${SOURCE_GFA}" ]]; then
  echo "[1/3] Validating existing PGGB GFA: ${SOURCE_GFA}"
  read -r GFA_SEGMENTS GFA_PATHS < <(validate_gfa "${SOURCE_GFA}")
  FINAL_GFA="${SOURCE_GFA}"
  {
    printf "source_mode\texisting_gfa\n"
    printf "gfa_segments\t%s\n" "${GFA_SEGMENTS}"
    printf "gfa_paths\t%s\n" "${GFA_PATHS}"
  } >> "${RUN_MANIFEST}"
else
  echo "[1/4] Collecting FASTA files"
  require_command find
  require_command grep
  require_command sed
  if ! enabled "${PRECHECK_ONLY}"; then
    require_command samtools
    require_command pggb
  fi

  INPUT_DIRS=()
  if [[ -n "${INPUT_FASTA_DIRS}" ]]; then
    append_csv_dirs "${INPUT_FASTA_DIRS}"
  else
    INPUT_DIRS=("${SEQ_DIR}")
    if enabled "${INCLUDE_REPEAT_DIR}"; then
      INPUT_DIRS+=("${REPEAT_DIR}")
    fi
  fi
  append_csv_dirs "${EXTRA_DIRS}"

  VALID_INPUT_DIRS=()
  for input_dir in "${INPUT_DIRS[@]}"; do
    if [[ -d "${input_dir}" ]]; then
      VALID_INPUT_DIRS+=("${input_dir}")
    else
      warn "Skipping missing FASTA input directory: ${input_dir}"
    fi
  done
  [[ "${#VALID_INPUT_DIRS[@]}" -gt 0 || -n "${FASTA_LIST}" ]] || die "No FASTA input directories exist. Set INPUT_FASTA_DIRS or SOURCE_GFA."

  FASTA_FILES=()
  if [[ "${#VALID_INPUT_DIRS[@]}" -gt 0 ]]; then
    mapfile -t FASTA_FILES < <(
      find "${VALID_INPUT_DIRS[@]}" -type f \( \
        -name '*.fa' -o -name '*.fasta' -o -name '*.fna' -o \
        -name '*.fa.gz' -o -name '*.fasta.gz' -o -name '*.fna.gz' \
      \) | sort
    )
  fi
  if [[ -n "${FASTA_LIST}" ]]; then
    [[ -s "${FASTA_LIST}" ]] || die "FASTA_LIST does not exist or is empty: ${FASTA_LIST}"
    while IFS= read -r listed_fasta; do
      [[ -z "${listed_fasta}" || "${listed_fasta}" =~ ^# ]] && continue
      FASTA_FILES+=("${listed_fasta}")
    done < "${FASTA_LIST}"
  fi

  [[ "${#FASTA_FILES[@]}" -gt 0 ]] || die "No FASTA files found."
  for fasta in "${FASTA_FILES[@]}"; do
    [[ -s "${fasta}" ]] || die "FASTA does not exist or is empty: ${fasta}"
  done

  echo "[2/4] Writing combined FASTA and record manifest"
  : > "${COMBINED_FASTA}"
  printf "source_file\tsample_prefix\tsource_header\tpath_name\tlength\tn_count\tambiguous_count\n" > "${MANIFEST}"

  for fasta in "${FASTA_FILES[@]}"; do
    sample="$(basename "${fasta}")"
    sample="${sample%.gz}"
    sample="${sample%.fasta}"
    sample="${sample%.fa}"
    sample="${sample%.fna}"
    sample="$(printf '%s' "${sample}" | sed 's/[^A-Za-z0-9_.-]/_/g')"

    if [[ "${fasta}" == *.gz ]]; then
      require_command gzip
      reader=(gzip -dc "${fasta}")
    else
      reader=(cat "${fasta}")
    fi

    "${reader[@]}" | awk \
      -v sample="${sample}" \
      -v src="${fasta}" \
      -v combined="${COMBINED_FASTA}" \
      -v manifest="${MANIFEST}" '
        function flush_record() {
          if (raw_header == "") {
            return
          }
          safe_header = raw_header
          gsub(/[^A-Za-z0-9_.:-]+/, "_", safe_header)
          path_name = sample "__" safe_header
          n_count = seq
          ambiguous = seq
          gsub(/[^N]/, "", n_count)
          gsub(/[ACGTN]/, "", ambiguous)
          print ">" path_name >> combined
          print seq >> combined
          printf "%s\t%s\t%s\t%s\t%d\t%d\t%d\n", src, sample, raw_header, path_name, length(seq), length(n_count), length(ambiguous) >> manifest
        }
        /^>/ {
          flush_record()
          raw_header = $0
          sub(/^>/, "", raw_header)
          seq = ""
          next
        }
        {
          line = toupper($0)
          gsub(/[[:space:]]/, "", line)
          seq = seq line
        }
        END {
          flush_record()
        }
      '
  done

  SAMPLE_COUNT="$(grep -c '^>' "${COMBINED_FASTA}")"
  [[ "${SAMPLE_COUNT}" -ge 2 ]] || die "Need at least two FASTA records for pggb; found ${SAMPLE_COUNT}"

  DUPLICATE_PATHS="$(awk -F '\t' 'NR>1{print $4}' "${MANIFEST}" | sort | uniq -d | head -n 5 || true)"
  [[ -z "${DUPLICATE_PATHS}" ]] || die "Duplicate normalized FASTA path names found. First duplicates: ${DUPLICATE_PATHS}"

  ZERO_LENGTH="$(awk -F '\t' 'NR>1 && $5 == 0 {print $4; exit}' "${MANIFEST}")"
  [[ -z "${ZERO_LENGTH}" ]] || die "Zero-length FASTA record after normalization: ${ZERO_LENGTH}"

  AMBIGUOUS_COUNT="$(awk -F '\t' 'NR>1{s+=$7} END{print s+0}' "${MANIFEST}")"
  if [[ "${AMBIGUOUS_COUNT}" -gt 0 ]]; then
    warn "Combined FASTA contains ${AMBIGUOUS_COUNT} non-ACGTN characters after uppercasing. Check ${MANIFEST}."
  fi

  awk -F '\t' '
    NR == 1 {next}
    {
      records += 1
      bases += $5
      if (min == "" || $5 < min) min = $5
      if ($5 > max) max = $5
    }
    END {
      printf "fasta_records\t%d\n", records
      printf "fasta_total_bases\t%d\n", bases
      printf "fasta_min_length\t%d\n", min
      printf "fasta_max_length\t%d\n", max
    }
  ' "${MANIFEST}" >> "${RUN_MANIFEST}"

  if enabled "${PRECHECK_ONLY}"; then
    echo "Precheck complete. Manifest: ${MANIFEST}"
    echo "Run manifest: ${RUN_MANIFEST}"
    exit 0
  fi

  echo "[2.5/4] Indexing combined FASTA"
  samtools faidx "${COMBINED_FASTA}"

  echo "[3/4] Running pggb on ${SAMPLE_COUNT} sequences"
  mkdir -p "${PGGB_OUT}"
  pggb \
    -i "${COMBINED_FASTA}" \
    -o "${PGGB_OUT}" \
    -n "${SAMPLE_COUNT}" \
    -t "${THREADS}" \
    -s "${PGGB_SEGMENT_LENGTH}" \
    -l "${PGGB_BLOCK_LENGTH}" \
    -p "${PGGB_IDENTITY}"

  FINAL_GFA="$(find "${PGGB_OUT}" -type f -name '*.smooth.final.gfa' | sort | tail -n 1)"
  if [[ -z "${FINAL_GFA}" ]]; then
    FINAL_GFA="$(find "${PGGB_OUT}" -type f -name '*.gfa' | sort | tail -n 1)"
  fi
  [[ -n "${FINAL_GFA}" ]] || die "Could not find pggb GFA under ${PGGB_OUT}"
  read -r GFA_SEGMENTS GFA_PATHS < <(validate_gfa "${FINAL_GFA}")
  {
    printf "source_mode\tfasta_pggb\n"
    printf "combined_fasta\t%s\n" "${COMBINED_FASTA}"
    printf "pggb_gfa\t%s\n" "${FINAL_GFA}"
    printf "gfa_segments\t%s\n" "${GFA_SEGMENTS}"
    printf "gfa_paths\t%s\n" "${GFA_PATHS}"
  } >> "${RUN_MANIFEST}"
fi

if enabled "${PRECHECK_ONLY}"; then
  echo "Precheck complete. Existing GFA is usable: ${FINAL_GFA}"
  echo "Run manifest: ${RUN_MANIFEST}"
  exit 0
fi

echo "[final] Building pggb-preserving repeat-aware graph from ${FINAL_GFA}"
HYBRID_ARGS=(
  --gfa "${FINAL_GFA}"
  --out-dir "${HYBRID_OUT}"
  --repeat-start "${REPEAT_START}"
  --repeat-end "${REPEAT_END}"
  --min-core-support "${MIN_CORE_SUPPORT}"
  --min-alt-support "${MIN_ALT_SUPPORT}"
  --sort-by "${SORT_BY}"
)
if [[ -n "${REPEAT_REGIONS}" ]]; then
  HYBRID_ARGS+=(--repeat-regions "${REPEAT_REGIONS}")
fi
if enabled "${AUTO_REPEAT_WINDOW}"; then
  HYBRID_ARGS+=(
    --auto-repeat-window
    --auto-min-repeat-units "${AUTO_MIN_REPEAT_UNITS}"
    --auto-max-interrupt-bp "${AUTO_MAX_INTERRUPT_BP}"
  )
fi
if [[ -n "${MOTIFS}" ]]; then
  read -r -a MOTIF_ARRAY <<< "${MOTIFS}"
  HYBRID_ARGS+=(--motifs "${MOTIF_ARRAY[@]}")
fi
if enabled "${FILTER_LOW_SUPPORT}"; then
  HYBRID_ARGS+=(--filter-low-support)
fi
if enabled "${SHOW_PRIVATE_EVENTS}"; then
  HYBRID_ARGS+=(--show-private-events)
fi

python "${REPO_DIR}/tools/build_hybrid_repeat_graph.py" "${HYBRID_ARGS[@]}"

{
  printf "hybrid_out\t%s\n" "${HYBRID_OUT}"
  printf "hybrid_gfa\t%s\n" "${HYBRID_OUT}/hybrid_repeat_aware_graph.gfa"
  printf "hybrid_summary\t%s\n" "${HYBRID_OUT}/hybrid_repeat_summary.txt"
  printf "repeat_intervals\t%s\n" "${HYBRID_OUT}/repeat_region_intervals.tsv"
  printf "copy_counts\t%s\n" "${HYBRID_OUT}/repeat_region_copy_counts.tsv"
} >> "${RUN_MANIFEST}"

echo "Done."
echo "run directory: ${RUN_DIR}"
echo "run manifest: ${RUN_MANIFEST}"
echo "pggb GFA: ${FINAL_GFA}"
echo "repeat-aware outputs: ${HYBRID_OUT}"
