#!/bin/bash
# usage: loop.sh CONFIG.json OUT [ITERS]  -- iterate search.py, adding the violation points of each round to the t grid
CFG=$1; OUT=$2; IT=${3:-4}
cd "$(dirname "$0")"
for k in $(seq 1 $IT); do
  if [ -f $OUT.pkl.extra.npy ]; then EX=$OUT.pkl.extra.npy; else EX=""; fi
  EXTRA=$EX python3 search.py $CFG $OUT.pkl > ${OUT}_$k.log 2>&1
  grep -h "status\|dense check" ${OUT}_$k.log | cut -c1-160
  grep -q " 0 local violations" ${OUT}_$k.log && break
done
