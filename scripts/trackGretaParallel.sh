#!/usr/bin/env bash
#
# Process-parallel wrapper for trackGreta (pass 2).
# Splits entry ranges across independent trackGreta jobs, then merges with hadd.
#
# Example (two-pass):
#   ./readGreta -f <data> -rootFile out.root
#   ./scripts/trackGretaParallel.sh -j 8 \
#       -i out.root -o tracked.root -trackingChat tracking/greta_readGreta.chat
#
# Each worker runs: trackGreta -j 1 ... -entryMin A -entryMax B
# (OpenMP inside trackGreta stays off; use this script instead of trackGreta -j N.)

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"

IN_FILE=""
OUT_FILE=""
CHAT_FILE=""
TREE_NAME="gdata"
N_WORKERS=0
ENTRY_MIN=""
ENTRY_MAX=""
CHUNK_DIR=""
KEEP_CHUNKS=0
DRY_RUN=0
TRACKGRETA="${TRACKGRETA:-${REPO_ROOT}/trackGreta}"

usage() {
  cat <<'EOF'
Usage: trackGretaParallel.sh -j <N> -i <mode2.root> -o <tracked.root> -trackingChat <chat>

  -j N              Number of parallel processes (required)
  -i <file>         Input ROOT file (gdata tree with g2Out branch from readGreta)
  -o <file>         Merged output ROOT file
  -trackingChat     Tracking parameter file
  -tree <name>      TTree name (default: gdata)
  -entryMin N       First entry to process (default: 0)
  -entryMax M       Last entry inclusive (default: last in tree)
  -chunkDir <dir>   Directory for chunk ROOT files (default: beside -o)
  -keepChunks       Do not delete chunk files after successful merge
  -trackGreta <exe> Path to trackGreta (default: $REPO_ROOT/trackGreta)
  -dry-run          Print worker commands without running them
  -h, --help        This message

Requires: trackGreta and hadd on PATH or under the repo; run scons trackGreta first.
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    -j) N_WORKERS="$2"; shift 2 ;;
    -i) IN_FILE="$2"; shift 2 ;;
    -o) OUT_FILE="$2"; shift 2 ;;
    -trackingChat) CHAT_FILE="$2"; shift 2 ;;
    -tree) TREE_NAME="$2"; shift 2 ;;
    -entryMin) ENTRY_MIN="$2"; shift 2 ;;
    -entryMax) ENTRY_MAX="$2"; shift 2 ;;
    -chunkDir) CHUNK_DIR="$2"; shift 2 ;;
    -keepChunks) KEEP_CHUNKS=1; shift ;;
    -trackGreta) TRACKGRETA="$2"; shift 2 ;;
    -dry-run) DRY_RUN=1; shift ;;
    -h|--help) usage; exit 0 ;;
    *)
      echo "trackGretaParallel.sh: unknown option: $1" >&2
      usage >&2
      exit 1
      ;;
  esac
done

if [[ -z "${IN_FILE}" || -z "${OUT_FILE}" || -z "${CHAT_FILE}" || "${N_WORKERS}" -lt 1 ]]; then
  echo "trackGretaParallel.sh: -j, -i, -o, and -trackingChat are required." >&2
  usage >&2
  exit 1
fi

if [[ ! -x "${TRACKGRETA}" ]]; then
  echo "trackGretaParallel.sh: trackGreta not found or not executable: ${TRACKGRETA}" >&2
  echo "  Build with: cd ${REPO_ROOT} && scons trackGreta" >&2
  exit 1
fi

if ! command -v hadd >/dev/null 2>&1; then
  echo "trackGretaParallel.sh: hadd not found (need ROOT in PATH)." >&2
  exit 1
fi

# Run from repo root so libGRETA / dictionary load matches readGreta and trackGreta.
cd "${REPO_ROOT}"

if [[ ! -f "${IN_FILE}" ]]; then
  # Allow paths relative to invocation directory.
  if [[ -f "${OLDPWD}/${IN_FILE}" ]]; then
    IN_FILE="$(cd "${OLDPWD}" && cd "$(dirname "${IN_FILE}")" && pwd)/$(basename "${IN_FILE}")"
  else
    echo "trackGretaParallel.sh: input file not found: ${IN_FILE}" >&2
    exit 1
  fi
fi

OUT_FILE="$(cd "$(dirname "${OUT_FILE}")" && pwd)/$(basename "${OUT_FILE}")"

if [[ -z "${CHUNK_DIR}" ]]; then
  CHUNK_DIR="$(dirname "${OUT_FILE}")/${OUT_FILE##*/}.chunks"
else
  CHUNK_DIR="$(mkdir -p "${CHUNK_DIR}" && cd "${CHUNK_DIR}" && pwd)"
fi

N_ENTRIES="$("${TRACKGRETA}" -i "${IN_FILE}" -tree "${TREE_NAME}" -queryEntries)"
if [[ -z "${N_ENTRIES}" || "${N_ENTRIES}" -le 0 ]]; then
  echo "trackGretaParallel.sh: could not read entry count from ${IN_FILE}" >&2
  exit 1
fi

START=0
STOP=$((N_ENTRIES - 1))
[[ -n "${ENTRY_MIN}" ]] && START="${ENTRY_MIN}"
[[ -n "${ENTRY_MAX}" ]] && STOP="${ENTRY_MAX}"

if [[ "${START}" -lt 0 || "${START}" -ge "${N_ENTRIES}" ]]; then
  echo "trackGretaParallel.sh: entryMin ${START} out of range [0, $((N_ENTRIES - 1))]" >&2
  exit 1
fi
if [[ "${STOP}" -ge "${N_ENTRIES}" ]]; then
  STOP=$((N_ENTRIES - 1))
fi
if [[ "${STOP}" -lt "${START}" ]]; then
  echo "trackGretaParallel.sh: entryMax ${STOP} < entryMin ${START}" >&2
  exit 1
fi

TOTAL=$((STOP - START + 1))
if [[ "${N_WORKERS}" -gt "${TOTAL}" ]]; then
  N_WORKERS="${TOTAL}"
fi

mkdir -p "${CHUNK_DIR}"

echo "trackGretaParallel.sh: ${TOTAL} entries [${START}..${STOP}], ${N_WORKERS} workers"
echo "  input:  ${IN_FILE}"
echo "  output: ${OUT_FILE}"
echo "  chunks: ${CHUNK_DIR}"

# Avoid nested OpenMP if trackGreta was built with libomp.
export OMP_NUM_THREADS=1

CHUNK_FILES=()
PIDS=()
WORKER=0
POS=${START}

while [[ "${WORKER}" -lt "${N_WORKERS}" ]]; do
  REM=$((STOP - POS + 1))
  LEFT=$((N_WORKERS - WORKER))
  CHUNK=$(( (REM + LEFT - 1) / LEFT ))
  EMIN=${POS}
  EMAX=$((POS + CHUNK - 1))
  [[ "${EMAX}" -gt "${STOP}" ]] && EMAX=${STOP}

  CHUNK_OUT="${CHUNK_DIR}/chunk_${WORKER}_$(printf '%06d' "${EMIN}")_$(printf '%06d' "${EMAX}").root"
  CHUNK_FILES+=("${CHUNK_OUT}")

  CMD=(
    "${TRACKGRETA}" -j 1
    -i "${IN_FILE}"
    -o "${CHUNK_OUT}"
    -trackingChat "${CHAT_FILE}"
    -tree "${TREE_NAME}"
    -entryMin "${EMIN}"
    -entryMax "${EMAX}"
  )

  echo "  worker ${WORKER}: entries ${EMIN}..${EMAX} -> ${CHUNK_OUT}"

  if [[ "${DRY_RUN}" -eq 0 ]]; then
    "${CMD[@]}" >"${CHUNK_OUT}.log" 2>&1 &
    PIDS+=($!)
  fi

  POS=$((EMAX + 1))
  WORKER=$((WORKER + 1))
done

if [[ "${DRY_RUN}" -eq 1 ]]; then
  echo "dry-run: skipping execution and merge."
  exit 0
fi

FAIL=0
for i in "${!PIDS[@]}"; do
  if ! wait "${PIDS[$i]}"; then
    echo "trackGretaParallel.sh: worker ${i} failed (see ${CHUNK_FILES[$i]}.log)" >&2
    FAIL=1
  fi
done

if [[ "${FAIL}" -ne 0 ]]; then
  echo "trackGretaParallel.sh: one or more workers failed; chunk files kept in ${CHUNK_DIR}" >&2
  exit 1
fi

echo "trackGretaParallel.sh: merging ${#CHUNK_FILES[@]} chunks with hadd ..."
rm -f "${OUT_FILE}"
hadd -f "${OUT_FILE}" "${CHUNK_FILES[@]}"

if [[ "${KEEP_CHUNKS}" -eq 0 ]]; then
  for f in "${CHUNK_FILES[@]}"; do
    rm -f "${f}" "${f}.log"
  done
  rmdir "${CHUNK_DIR}" 2>/dev/null || true
else
  echo "trackGretaParallel.sh: chunk files kept in ${CHUNK_DIR}"
fi

echo "trackGretaParallel.sh: done -> ${OUT_FILE}"
