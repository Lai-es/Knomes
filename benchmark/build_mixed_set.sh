# Picks up to 5 complete RefSeq genomes per species and writes mixed_set.tsv
printf "accession\tspecies\tgenus\ttaxid\n" > mixed_set.tsv
while read -r sp; do
  genus=${sp%% *}
  echo "Searching: $sp"
  datasets summary genome taxon "$sp" --assembly-source RefSeq --assembly-level complete \
      --exclude-atypical --limit 5 --as-json-lines \
    | dataformat tsv genome --fields accession,organism-tax-id --elide-header \
    | awk -v s="$sp" -v g="$genus" 'BEGIN{OFS="\t"} {print $1, s, g, $2}' >> mixed_set.tsv
done < species_mixed.txt
echo "Genomes selected: $(( $(wc -l < mixed_set.tsv) - 1 ))"
