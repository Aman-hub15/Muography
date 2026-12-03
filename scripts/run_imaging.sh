#!/usr/bin/env bash
set -euo pipefail
NAME=${1:?usage: run_imaging.sh <name> <rect|tri>}
SHAPE=${2:?usage: run_imaging.sh <name> <rect|tri>}
EXE=${EXE:-./muotomo}
JOBS=${JOBS:-4}
ANALYSIS=${ANALYSIS:-$(dirname "$0")/../analysis}
N=41750
for k in ${CHUNKS:-0 1 2 3}; do
  cat > "${NAME}_c${k}.mac" << EOM
/run/verbose 0
/muo/det/barShape ${SHAPE}
/muo/det/target 1
/muo/source/type ecomug
/muo/ecomug/seed $((2026 + k))
/random/setSeeds $((101 + k)) $((202 + k))
/muo/output/file ${NAME}_c${k}
/run/initialize
/run/beamOn ${N}
EOM
done
for k in ${CHUNKS:-0 1 2 3}; do echo "${NAME}_c${k}.mac"; done |
  xargs -P "${JOBS}" -I{} sh -c '"$0" "$1" > "${1%.mac}.log" 2>&1' "${EXE}" {}
grep -h "exposure" "${NAME}"_c*.log
if ls "${NAME}"_c{0,1,2,3}_info.csv > /dev/null 2>&1; then
  python3 "${ANALYSIS}/merge_runs.py" "${NAME}" "${NAME}"_c0 "${NAME}"_c1 "${NAME}"_c2 "${NAME}"_c3
else
  echo "Not all 4 chunks present yet - run the remaining CHUNKS; merging happens once all exist."
fi
