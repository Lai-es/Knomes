# Mash on one genome set for k in {15,21,31} and s in {100,1000,10000}, single thread
# Usage: bash run_mash.sh SET   (SET = mixed or similar; reads data/SET_files.txt)
SET=${1:-mixed}
mkdir -p results/mash results/time/$SET sketches
for k in 15 21 31; do
  for s in 100 1000 10000; do
    echo "Mash $SET k=$k s=$s"
    /usr/bin/time -l mash sketch -p 1 -k $k -s $s -l data/${SET}_files.txt -o sketches/${SET}_k${k}_s${s} 2> results/time/$SET/mash_sketch_k${k}_s${s}.txt
    /usr/bin/time -l mash dist -p 1 sketches/${SET}_k${k}_s${s}.msh sketches/${SET}_k${k}_s${s}.msh 2> results/time/$SET/mash_dist_k${k}_s${s}.txt \
      | perl -pe 's#\S*/(GCF_\d+\.\d+)\S*#$1#g' > results/mash/${SET}_k${k}_s${s}.tsv
  done
done
echo "Mash done"
