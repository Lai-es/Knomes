# Time and memory vs. number of genomes for Mash (k=21, s=1000, one thread) and fastANI (4 threads)
# Subsets are nested (10 is part of 25, 25 is part of 50, ...) and drawn once with a fixed seed.
# Usage: bash run_scaling.sh SET   (SET = mixed or similar; reads data/SET_files.txt)
SET=${1:-mixed}
SIZES="10 25 50 100"
REPEATS=3
OUT=results/scaling/$SET
mkdir -p $OUT sketches data
python - "$SET" <<'PY'
import random, sys
name = sys.argv[1]
files = [line.strip() for line in open(f"data/{name}_files.txt") if line.strip()]
random.Random(42).shuffle(files)
for n in (10, 25, 50, 100):
    with open(f"data/{name}_subset_n{n}.txt", "w") as out:
        out.write("\n".join(files[:n]) + "\n")
PY
for n in $SIZES; do
  for r in $(seq 1 $REPEATS); do
    echo "Mash $SET n=$n run $r"
    /usr/bin/time -l mash sketch -p 1 -k 21 -s 1000 -l data/${SET}_subset_n${n}.txt -o sketches/scaling_${SET}_n${n} 2> $OUT/mash_sketch_n${n}_run${r}.txt
    /usr/bin/time -l mash dist -p 1 sketches/scaling_${SET}_n${n}.msh sketches/scaling_${SET}_n${n}.msh 2> $OUT/mash_dist_n${n}_run${r}.txt > /dev/null
  done
  echo "fastANI $SET n=$n"
  /usr/bin/time -l fastANI --ql data/${SET}_subset_n${n}.txt --rl data/${SET}_subset_n${n}.txt -t 4 -o /dev/null 2> $OUT/fastani_n${n}_run1.txt > /dev/null
done
echo "Scaling done"
