#!/usr/bin/env bash
set -euo pipefail
NAME=${1:?usage: run_cask.sh <name> <rect|tri> <full|column|one|half>}
SHAPE=${2:?}; LOADING=${3:?}
EXE=${EXE:-./muotomo}
JOBS=${JOBS:-1}
NCHUNK=${NCHUNK:-4}
N_TOTAL=${N_TOTAL:-100000}
SOURCE=${SOURCE:-ecomug}
GUN_P=${GUN_P:-10}
if [ "${SOURCE}" = "gun" ]; then
  SRC_CMDS="/muo/source/type gun
/muo/gun/momentum ${GUN_P} GeV
/muo/gun/charge -1
/muo/gun/spread 4 m
/muo/gun/height 3.06 m"
else
  SRC_CMDS="/muo/source/type ecomug
/muo/ecomug/skySize 4 m
/muo/ecomug/height 3.06 m"
fi
ANALYSIS=${ANALYSIS:-$(dirname "$0")/../analysis}
N=$(( N_TOTAL / NCHUNK ))
ALL=$(seq -s ' ' 0 $(( NCHUNK - 1 )))
for k in ${CHUNKS:-$ALL}; do
  cat > "${NAME}_c${k}.mac" << EOM
/run/verbose 0
/muo/det/scene cask
/muo/det/caskLoading ${LOADING}
/muo/det/barShape ${SHAPE}
/muo/det/target 1
${SRC_CMDS}
/muo/ecomug/seed $((2026 + k))
/random/setSeeds $((101 + k)) $((202 + k))
/muo/output/file ${NAME}_c${k}
/run/initialize
/run/beamOn ${N}
EOM
done
for k in ${CHUNKS:-$ALL}; do echo "${NAME}_c${k}.mac"; done |
  xargs -P "${JOBS}" -I{} sh -c '"$0" "$1" > "${1%.mac}.log" 2>&1' "${EXE}" {}
PARTS=$(for k in $ALL; do echo -n "${NAME}_c${k} "; done)
if for k in $ALL; do [ -f "${NAME}_c${k}_info.csv" ] || exit 1; done; then
  python3 "${ANALYSIS}/merge_runs.py" "${NAME}" ${PARTS}
else
  echo "Not all ${NCHUNK} chunks present yet - run the remaining CHUNKS."
fi
