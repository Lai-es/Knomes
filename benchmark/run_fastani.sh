# fastANI all-vs-all on one genome set
# Usage: bash run_fastani.sh SET   (SET = mixed or similar; reads data/SET_files.txt)
SET=${1:-mixed}
mkdir -p results/fastani results/time/$SET
/usr/bin/time -l fastANI --ql data/${SET}_files.txt --rl data/${SET}_files.txt -t 4 -o results/fastani/${SET}_raw.txt 2> results/time/$SET/fastani.txt
perl -pe 's#\S*/(GCF_\d+\.\d+)\S*#$1#g' results/fastani/${SET}_raw.txt > results/fastani/${SET}.tsv
rm results/fastani/${SET}_raw.txt
echo "fastANI done: $(wc -l < results/fastani/${SET}.tsv) pairs"
