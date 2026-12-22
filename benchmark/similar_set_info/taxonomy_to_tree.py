from Bio import Phylo
from Bio.Phylo.Newick import Tree, Clade
import json

# authors: Leo Lou Siggelkow with AI Assitents Copilot 365 and Open Code / Big Pickle

def lineage_to_tree(taxonkit_file, output_file="taxonomy_tree.nwk"):
    root = Clade(name="root")

    # taxid -> (accession, species)
    taxid_lookup = {}
    with open("assembly_data_report.jsonl") as f:
        for line in f:
            record = json.loads(line)

            accession = record["accession"]
            organism = record["organism"]
            tid = str(organism["taxId"])
            species = organism["organismName"]

            taxid_lookup.setdefault(tid, (accession, species))

    with open(taxonkit_file) as f:
        for line in f:
            fields = line.rstrip().split("\t")

            # TaxonKit output:
            # taxid \t full_lineage \t formatted_lineage
            taxid = fields[0]
            lineage = fields[-1]

            taxa = []
            for x in lineage.split(";"):
                cleaned = x.strip()
                if cleaned:
                    taxa.append(cleaned)

            current = root
            for i, taxon in enumerate(taxa):
                is_leaf = i == len(taxa) - 1

                if is_leaf:
                    info = taxid_lookup.get(taxid)
                    # Use accession and species as a Newick-safe leaf label.
                    if info:
                        name = info[0] + ", " + info[1].replace("[", "").replace("]", "")
                    else:

                        name = taxon
                else:
                    name = taxon

                # Add taxa to tree
                child = next((c for c in current.clades if c.name == name), None)
                if child is None:
                    child = Clade(name=name)
                    current.clades.append(child)

                current = child

    # turn root into Phylo Tree
    tree = Tree(root=root)

    # write to file
    Phylo.write(tree, output_file, "newick")
    return tree


tree = lineage_to_tree("taxonomy.txt")
Phylo.draw_ascii(tree)