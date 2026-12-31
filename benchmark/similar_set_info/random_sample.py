import json
import shutil
from collections import defaultdict
from pathlib import Path

# authors: Leo Lou Siggelkow with AI Assitent Copilot 365

# Paths (relative to this script so it works regardless of CWD)
BASE = Path(__file__).resolve().parent
report_file = BASE / "ncbi_dataset" / "ncbi_dataset" / "data" / "assembly_data_report.jsonl"
genome_dir = BASE / "ncbi_dataset" / "ncbi_dataset" / "data" # FASTAs live in <data>/<accession>/*_genomic.fna
output_dir = BASE / "selected_100_genomes"

# Exclusions: copy all complete genomes except these (22 genomes total, leaving 100).
# Explicit accessions to exclude.
EXCLUDE_ACCESSIONS = {
    "GCF_000164865.1",  # [Enterobacter] lignolyticus SCF1
}

# Per-species exclusion rules: remove N genomes whose organism name starts with the key.
# Counts are applied deterministically (sorted accession order) so results are reproducible.
# Cronobacter (15 total -> keep 12, kick out 3)
# Enterobacter (26 total -> keep 12, kick out 14)
# Klebsiella (16 total -> keep 12, kick out 4)
EXCLUDE_BY_SPECIES = {
    "Cronobacter dublinensis": 3,       # remove 3 of 5
    "Enterobacter hormaechei": 3,       # remove 3 of 6
    "Enterobacter cloacae": 2,          # remove 2 of 4
    "Enterobacter huaxiensis": 1,
    "Enterobacter kobei": 1,
    "Enterobacter asburiae": 2,
    "Enterobacter oligotrophicus": 1,
    "Enterobacter roggenkampii": 2,
    "Klebsiella variicola": 2,          # remove 2 of 4
    "Klebsiella aerogenes": 1,          # remove 1 of 3
    "Klebsiella quasivariicola": 1,
    "Enterobacter ludwigii": 2
}

output_dir.mkdir(exist_ok=True)

# Read all complete-genome assemblies and group by organism name for rule matching.
assemblies = []  # (accession, organism_name)
by_species = defaultdict(list)
with open(report_file) as f:
    for line in f:
        record = json.loads(line)
        if record["assemblyInfo"]["assemblyLevel"] == "Complete Genome":
            acc = record["accession"]
            name = record.get("organism", {}).get("organismName", "")
            assemblies.append((acc, name))
            by_species[name].append(acc)

print(f"Complete genomes in report: {len(assemblies)}")

# Build exclusion set from explicit accessions and per-species rules.
excluded = set(EXCLUDE_ACCESSIONS)

for species_prefix, remove_n in EXCLUDE_BY_SPECIES.items():
    matches = sorted(
        acc for acc, name in assemblies if name.lower().startswith(species_prefix.lower())
    )
    to_exclude = matches[:remove_n]
    if len(matches) < remove_n:
        print(
            f"Warning: wanted to exclude {remove_n} '{species_prefix}' but only found "
            f"{len(matches)} ({matches}); excluding all found."
        )
    excluded.update(to_exclude)
    print(f"Exclude {len(to_exclude)}/{len(matches)} '{species_prefix}': {to_exclude}")

# Keep everything except the excluded accessions.
selected = [acc for acc, _name in assemblies if acc not in excluded]
excluded_present = [acc for acc, _name in assemblies if acc in excluded]

print(f"Excluded {len(excluded_present)} genomes.")
print(f"Selected {len(selected)} genomes.")

# Save chosen accessions
with open(output_dir / "selected_accessions.txt", "w") as f:
    f.write("\n".join(selected))

# Copy matching FASTA files
missing = []
for acc in selected:
    matches = list(genome_dir.rglob(f"*{acc}*_genomic.fna"))
    if not matches:
        missing.append(acc)
        continue

    for fasta in matches:
        shutil.copy2(fasta, output_dir / fasta.name)

if missing:
    print(
        f"Warning: no FASTA found for {len(missing)} accessions "
        f"(first few: {missing[:5]})"
    )

with open(report_file) as fin, open(output_dir / "assembly_data_report.jsonl", "w") as fout:
    taxids = set()
    for line in fin:
        record = json.loads(line)
        if record["accession"] in selected:
            fout.write(line)
            try:
                taxid = record["organism"]["taxId"]
                taxids.add(str(taxid))
            except KeyError:
                continue

    with open(output_dir / "taxids.txt", "w") as out:
        for taxid in sorted(taxids, key=int):
            out.write(f"{taxid}\n")

    print(f"Wrote {len(taxids)} TaxIDs to taxids.txt")
