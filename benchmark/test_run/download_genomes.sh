for sp in "Escherichia coli" "Salmonella enterica" "Staphylococcus aureus" "Bacillus subtilis" "Pseudomonas aeruginosa" "Listeria monocytogenes"; do
  name=$(echo $sp | tr ' ' '_')
  datasets download genome taxon "$sp" --reference --assembly-source RefSeq --include genome --filename $name.zip
  unzip -o -q $name.zip -d $name
done
find . -name "*.fna" > genomes.txt
