#!/usr/bin/env bash
set -euo pipefail
export N_TOTAL=${N_TOTAL:-1000000}
export SOURCE=${SOURCE:-ecomug}
export GUN_P=${GUN_P:-10}
export ANALYSIS=${ANALYSIS:-$(dirname "$0")/../analysis}
CALIB_N=${CALIB_N:-50000}
A=${ANALYSIS}
if [ "${SOURCE}" = "gun" ]; then PREFIX="cask_gun${GUN_P}"; else PREFIX="cask"; fi

for det in rect tri; do
  set -- $det
  if [ "${SOURCE}" = "gun" ]; then
    SRC="/muo/source/type gun
/muo/gun/momentum ${GUN_P} GeV
/muo/gun/charge -1
/muo/gun/spread 4 m
/muo/gun/height 3.06 m
/random/setSeeds 7 8"
  else
    SRC="/muo/source/type ecomug
/muo/ecomug/skySize 4 m
/muo/ecomug/height 3.06 m
/muo/ecomug/seed 1001"
  fi
  cat > "calib_${PREFIX}_$1.mac" << EOM
/run/verbose 0
/muo/det/scene cask
/muo/det/barShape $1
/muo/det/target 0
${SRC}
/muo/output/file calib_${PREFIX}_$1
/run/initialize
/run/beamOn ${CALIB_N}
EOM
  ./muotomo "calib_${PREFIX}_$1.mac" > "calib_${PREFIX}_$1.log" 2>&1
done

for l in full column one half; do
  ./run_cask.sh "${PREFIX}_rect_${l}" rect "${l}"
  ./run_cask.sh "${PREFIX}_tri_${l}"  tri  "${l}"
done
for r in "calib_${PREFIX}_rect" "calib_${PREFIX}_tri" ${PREFIX}_rect_{full,column,one,half} ${PREFIX}_tri_{full,column,one,half}; do
  python3 "$A/reconstruct.py" "$r"
done
python3 "$A/cask_study.py" --prefix "${PREFIX}"
