# Picks up to 5 complete RefSeq genomes per species, each from a different strain, and writes mixed_set.tsv
printf "accession\tspecies\tgenus\ttaxid\tstrain\n" > mixed_set.tsv
while read -r sp; do
  genus=${sp%% *}
  echo "Searching: $sp"
  datasets summary genome taxon "$sp" --assembly-source RefSeq --assembly-level complete \
      --exclude-atypical --limit 50 --as-json-lines \
    | dataformat tsv genome --fields accession,organism-tax-id,organism-infraspecific-strain --elide-header \
    | awk -F'\t' -v s="$sp" -v g="$genus" 'BEGIN{OFS="\t"} $3 != "" && !seen[$3]++ && n < 5 {n++; print $1, s, g, $2, $3}' >> mixed_set.tsv
done < species_mixed.txt
echo "Genomes selected: $(( $(wc -l < mixed_set.tsv) - 1 ))"
