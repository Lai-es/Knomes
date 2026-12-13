# Mash on the mixed set for k in {15,21,31} and s in {100,1000,10000}, single thread
mkdir -p results/mash results/time sketches
for k in 15 21 31; do
  for s in 100 1000 10000; do
    echo "Mash k=$k s=$s"
    /usr/bin/time -l mash sketch -p 1 -k $k -s $s -l data/mixed_files.txt -o sketches/mixed_k${k}_s${s} 2> results/time/mash_sketch_k${k}_s${s}.txt
    /usr/bin/time -l mash dist -p 1 sketches/mixed_k${k}_s${s}.msh sketches/mixed_k${k}_s${s}.msh 2> results/time/mash_dist_k${k}_s${s}.txt \
      | perl -pe 's#\S*/(GCF_\d+\.\d+)\S*#$1#g' > results/mash/mixed_k${k}_s${s}.tsv
  done
done
echo "Mash done"
