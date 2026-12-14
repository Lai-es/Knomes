# Closely related genome set (shared by the other Topic 4 group)

Prepared and shared by Leo Lou Siggelkow (other group of Topic 4), 10 Dec 2026.

- 100 complete RefSeq genomes, randomly sampled from the family Enterobacteriaceae
  (248 genomes found, 149 after filtering for assembly type "whole genome", 100 sampled)
- Taxonomy from NCBI via TaxonKit (Shen 2016)
- 86 species in 27 genera; about 27 genomes are small insect endosymbionts (under 1.5 Mb)

Files here (the FASTA files are not in the repository, 384 MB):

| File | Content |
|---|---|
| `selected_accessions.txt` | the 100 accessions |
| `assembly_data_report.jsonl` | NCBI assembly metadata |
| `taxonomy.txt` | TaxonKit lineage per taxid |
| `taxonomy_tree.nwk` | Newick tree built from the NCBI taxonomy (reference for the tree comparison) |
| `taxonomy_to_tree.py` | Leo's script that builds `taxonomy_tree.nwk` |

To use the set: get `selected_100_similar_genomes.zip` from Leo, then run
`bash prepare_similar_set.sh PATH/TO/selected_100_similar_genomes.zip`.
This writes `similar_set.tsv` (accession, species, genus, taxid) and `data/similar_files.txt`.
