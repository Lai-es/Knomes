# Unpacks the closely related set shared by Leo Lou Siggelkow (other Topic 4 group)
# and writes similar_set.tsv (accession, species, genus, taxid) and data/similar_files.txt
# Usage: bash prepare_similar_set.sh PATH/TO/selected_100_similar_genomes.zip
ZIP=${1:-$HOME/Downloads/selected_100_similar_genomes.zip}
mkdir -p data similar_set_info
unzip -o -q "$ZIP" -d data
SRC=data/selected_100_genomes
cp $SRC/selected_accessions.txt $SRC/taxonomy.txt $SRC/taxonomy_tree.nwk $SRC/taxonomy_to_tree.py $SRC/assembly_data_report.jsonl similar_set_info/
python - <<'PY'
import json
lineage = {}
for line in open("similar_set_info/taxonomy.txt"):
    fields = line.rstrip("\n").split("\t")
    lineage[fields[0]] = fields[-1].split(";")
with open("similar_set.tsv", "w") as out:
    out.write("accession\tspecies\tgenus\ttaxid\n")
    for line in open("similar_set_info/assembly_data_report.jsonl"):
        record = json.loads(line)
        taxid = str(record["organism"]["taxId"])
        species, genus = lineage[taxid][-1], lineage[taxid][-2]
        out.write(f"{record['accession']}\t{species}\t{genus}\t{taxid}\n")
PY
find "$PWD/$SRC/fasta" -name "*.fna" | sort > data/similar_files.txt
echo "Genomes in similar_set.tsv: $(( $(wc -l < similar_set.tsv) - 1 )), FASTA files: $(wc -l < data/similar_files.txt)"
