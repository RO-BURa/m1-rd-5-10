#!/bin/bash
# usage: loop2.sh TAG CONFIG [ITERS]  -- iterate search.py, adding the violation points of each round; keeps per-iteration pkl copies
TAG=$1; CFG=$2; IT=${3:-5}
cd "$(dirname "$0")"
for it in $(seq 1 $IT); do
  if [ -f $TAG.pkl.extra.npy ]; then EX=$TAG.pkl.extra.npy; else EX=""; fi
  EXTRA=$EX timeout 30000 python3 search.py $CFG $TAG.pkl > ${TAG}_$it.log 2>&1
  cp $TAG.pkl ${TAG}_it$it.pkl 2>/dev/null
  grep -h "status\|dense check" ${TAG}_$it.log | cut -c1-160
  grep -q " 0 local violations" ${TAG}_$it.log && break
done
