# Gets the closely related set shared by Leo Lou Siggelkow (other Topic 4 group) from his GitHub
# repository and writes similar_set.tsv (accession, species, genus, taxid) and data/similar_files.txt
# Usage: bash prepare_similar_set.sh
REPO=data/leo_repo
SRC=$REPO/fixed_sim_set
mkdir -p data
if [ ! -d "$REPO" ]; then
  # download only the 100 selected genomes and the taxonomy files, not the full NCBI download
  git clone -q --depth 1 --filter=blob:none --sparse https://github.com/laselio/genome-comparator "$REPO"
  git -C "$REPO" sparse-checkout set --no-cone '/fixed_sim_set/selected_100_genomes/' '/fixed_sim_set/*.nwk' '/fixed_sim_set/*.py'
else
  git -C "$REPO" pull -q
fi
rm -rf similar_set_info/*.txt similar_set_info/*.jsonl similar_set_info/*.nwk similar_set_info/*.py
mkdir -p similar_set_info
cp $SRC/selected_100_genomes/selected_accessions.txt $SRC/selected_100_genomes/taxons.txt \
   $SRC/selected_100_genomes/assembly_data_report.jsonl \
   $SRC/taxonomy_tree.nwk $SRC/taxonomy_to_tree.py $SRC/random_sample.py similar_set_info/
echo "Source: https://github.com/laselio/genome-comparator, folder fixed_sim_set, commit $(git -C "$REPO" rev-parse --short HEAD)" > similar_set_info/SOURCE.txt
python - <<'PY'
import json

# taxid -> lineage (TaxonKit); its last entry can be a species, a serovar or a strain
lineage = {}
for line in open("similar_set_info/taxons.txt"):
    fields = line.rstrip("\n").split("\t")
    lineage[fields[0]] = fields[-1].split(";")


def species_and_genus(organism_name, lin):
    """Genus = first word of the NCBI organism name; species = first lineage entry below the
    genus that is a 'Genus species' name (skipping 'complex' and 'group' levels)."""
    words = organism_name.replace("[", "").replace("]", "").split()
    genus = words[1] if words[0] == "Candidatus" else words[0]
    if genus in lin:
        for name in lin[lin.index(genus) + 1:]:
            if name.startswith(genus + " ") and not name.endswith((" complex", " group")):
                return " ".join(name.split()[:2]), genus
        return genus + " sp.", genus
    return " ".join(words[:2]), genus


with open("similar_set.tsv", "w") as out:
    out.write("accession\tspecies\tgenus\ttaxid\n")
    for line in open("similar_set_info/assembly_data_report.jsonl"):
        record = json.loads(line)
        taxid = str(record["organism"]["taxId"])
        species, genus = species_and_genus(record["organism"]["organismName"], lineage[taxid])
        out.write(f"{record['accession']}\t{species}\t{genus}\t{taxid}\n")
PY
find "$PWD/$SRC/selected_100_genomes" -name "*.fna" | sort > data/similar_files.txt
echo "Genomes in similar_set.tsv: $(( $(wc -l < similar_set.tsv) - 1 )), FASTA files: $(wc -l < data/similar_files.txt)"
echo "Species: $(cut -f2 similar_set.tsv | tail -n +2 | sort -u | wc -l), genera: $(cut -f3 similar_set.tsv | tail -n +2 | sort -u | wc -l)"
