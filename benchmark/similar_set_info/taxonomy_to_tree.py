from Bio import Phylo
from Bio.Phylo.Newick import Tree, Clade
import json
from pathlib import Path

# authors: Leo Lou Siggelkow with AI Assitents Copilot 365 and Open Code / Big Pickle


def _build_accession_lookup(dataset_dir: Path) -> dict[str, tuple[str, str, str]]:
    """Return taxid -> (accession, organismName, strain_or_empty)."""
    report = dataset_dir / "ncbi_dataset" / "ncbi_dataset" / "data" / "assembly_data_report.jsonl"
    lookup: dict[str, tuple[str, str, str]] = {}
    if not report.exists():
        return lookup
    with open(report) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            try:
                record = json.loads(line)
            except json.JSONDecodeError:
                continue
            accession = record.get("accession")
            org = record.get("organism") or {}
            tid = str(org.get("taxId", ""))
            organism_name = org.get("organismName", "") or ""
            infra = org.get("infraspecificNames") or {}
            strain = infra.get("strain") or infra.get("isolate") or ""
            if tid and accession:
                lookup[tid] = (accession, organism_name, strain)
    return lookup


def _leaf_label(taxid: str, acc_lookup: dict[str, tuple[str, str, str]], fallback_name: str) -> str:
    info = acc_lookup.get(taxid)
    if info:
        accession, organism_name, strain = info
        parts = [accession]
        if organism_name:
            name = organism_name
            if strain and strain not in organism_name:
                name = f"{organism_name} (strain {strain})"
            parts.append(name)
        elif fallback_name:
            parts.append(fallback_name)
        label = " | ".join(parts)
    else:
        label = fallback_name or taxid
    # Newick-safe: replace characters that commonly break parsing
    for ch in [",", "(", ")", ":", ";", "'", '"']:
        label = label.replace(ch, "_")
    return label


def lineage_to_tree(output_file="taxonomy_tree.nwk", taxons_file=None):
    base = Path(__file__).resolve().parent


    taxons_file = base / "selected_100_genomes" /"taxons.txt"

    acc_lookup = _build_accession_lookup(base)

    root = Clade(name="root")

    taxons_file = Path(taxons_file)

    with open(taxons_file) as f:
        for line in f:
            line = line.rstrip("\n")
            if not line.strip():
                continue
            fields = line.split("\t")

            # Expect: taxid \t ... \t lineage (or formatted lineage). Use last column as lineage.
            taxid = fields[0].strip()
            lineage = fields[-1] if fields else ""

            taxa = []
            for x in lineage.split(";"):
                cleaned = x.strip()
                if cleaned:
                    taxa.append(cleaned)

            if not taxa:
                continue

            current = root
            for i, taxon in enumerate(taxa):
                is_leaf = i == len(taxa) - 1

                if is_leaf:
                    name = _leaf_label(taxid, acc_lookup, taxon)
                else:
                    name = taxon

                # Newick-safe internal node names too
                safe_name = name
                for ch in [",", "(", ")", ":", ";", "'", '"']:
                    safe_name = safe_name.replace(ch, "_")

                child = next((c for c in current.clades if c.name == safe_name), None)
                if child is None:
                    child = Clade(name=safe_name)
                    current.clades.append(child)

                current = child

    tree = Tree(root=root)
    Phylo.write(tree, output_file, "newick")
    return tree


if __name__ == "__main__":
    tree = lineage_to_tree()
    try:
        Phylo.draw_ascii(tree)
    except Exception:
        pass
