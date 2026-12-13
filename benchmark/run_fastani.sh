# fastANI all-vs-all on the mixed set
mkdir -p results/fastani results/time
/usr/bin/time -l fastANI --ql data/mixed_files.txt --rl data/mixed_files.txt -t 4 -o results/fastani/mixed_raw.txt 2> results/time/fastani.txt
perl -pe 's#\S*/(GCF_\d+\.\d+)\S*#$1#g' results/fastani/mixed_raw.txt > results/fastani/mixed.tsv
rm results/fastani/mixed_raw.txt
echo "fastANI done: $(wc -l < results/fastani/mixed.tsv) pairs"
