# Downloads all genomes listed in mixed_set.tsv into data/mixed
mkdir -p data
cut -f1 mixed_set.tsv | tail -n +2 > data/accessions.txt
datasets download genome accession --inputfile data/accessions.txt --include genome --filename data/mixed.zip
unzip -o -q data/mixed.zip -d data/mixed
find "$PWD/data/mixed" -name "*.fna" | sort > data/mixed_files.txt
echo "Genome files: $(wc -l < data/mixed_files.txt)"
