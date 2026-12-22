# usage: loop.sh TAG CONFIG   -- iterate search.py adding violation points
TAG=$1; CFG=$2
for it in 1 2 3 4 5; do
  if [ -f $TAG.pkl.extra.npy ]; then EX=$TAG.pkl.extra.npy; else EX=""; fi
  EXTRA=$EX timeout 7000 python3 search.py $CFG $TAG.pkl > ${TAG}_$it.log 2>&1
  grep -h "status\|dense check\|bound" ${TAG}_$it.log | cut -c1-200
  grep -q " 0 local violations" ${TAG}_$it.log && break
done
