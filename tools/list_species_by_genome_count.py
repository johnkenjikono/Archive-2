"""
List bacterial species by how many genomes the pipeline could download for them, as a batch CSV.

A genome is counted the way pipeline.get_random_accessions counts it: a GenBank assembly at
assembly level Chromosome or Complete Genome, one per assembly (GCA_x and GCF_x are one). Assemblies
are counted under the species they belong to in NCBI Taxonomy, strains and subspecies included, which
is what `datasets summary genome taxon "<species>"` returns for the species name.

Left out, as in species_100to199.csv and species_200plus.csv:
  - names that are not a named species: "uncultured ...", "... bacterium", "... sp.", Candidatus
  - species whose genus has no other named species with a genome of any assembly level on NCBI,
    because the outgroup is a genome of another species of the genus (--keep-no-congener keeps them)

A species kept only because a congener has a draft genome gets a note saying so: fill_outgroups.py
and the pipeline's automatic outgroup look at chromosome/complete genomes only and will find none.

Writes the columns Species Name, Genomes, Notes, Outgroup, most genomes first, with the outgroup
blank: fill it with `python fill_outgroups.py <csv>` or leave it for the pipeline to choose.

  python tools/list_species_by_genome_count.py --min 50 --max 99 -o species_50to99_fresh.csv

Needs the NCBI `datasets` CLI on PATH (or --datasets). No API key. Takes a few minutes: it reads the
summary of every bacterial chromosome/complete assembly (about 110,000 in December 2026).
"""
import argparse
import csv
import json
import subprocess
import sys
import tempfile
from collections import Counter

BACTERIA = "2"  # NCBI taxid


def is_named_species(name):
    words = name.split()
    low = name.lower()
    return (len(words) >= 2 and words[0][0].isupper()
            and "uncultured" not in low and "candidatus" not in low and "unclassified" not in low
            and words[-1] != "bacterium" and "sp." not in words and "endosymbiont" not in low)


def assembly_taxids(datasets):
    """{assembly id without GCA_/GCF_: organism taxid} for every assembly the pipeline's filter accepts."""
    cmd = [datasets, "summary", "genome", "taxon", BACTERIA,
           "--assembly-level", "chromosome,complete", "--assembly-source", "genbank", "--as-json-lines"]
    found = {}
    with subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True) as proc:
        for line in proc.stdout:
            try:
                record = json.loads(line)
            except json.JSONDecodeError:
                continue
            accession = record.get("accession")
            taxid = record.get("organism", {}).get("tax_id")
            if accession and taxid:
                found[accession[4:]] = str(taxid)
    if proc.returncode != 0:
        sys.exit(f"datasets summary genome failed (exit {proc.returncode}); the list would be incomplete")
    return found


def species_of(taxids, datasets):
    """{taxid: (species taxid, species name, genus name)} for the taxids that sit in a species."""
    with tempfile.NamedTemporaryFile("w", suffix=".txt") as f:
        f.write("\n".join(sorted(taxids)) + "\n")
        f.flush()
        out = subprocess.run([datasets, "summary", "taxonomy", "taxon", "--inputfile", f.name, "--as-json-lines"],
                             check=True, capture_output=True, text=True).stdout
    species = {}
    for line in out.splitlines():
        try:
            record = json.loads(line)
        except json.JSONDecodeError:
            continue
        cls = record.get("taxonomy", {}).get("classification", {})
        if "species" in cls:
            for query in record.get("query", []):
                species[query] = (cls["species"]["id"], cls["species"]["name"], cls.get("genus", {}).get("name", ""))
    return species


def other_named_species(genus, species_name, datasets):
    """Named species of *genus* other than *species_name* that have a genome of any level on NCBI."""
    out = subprocess.run([datasets, "summary", "genome", "taxon", genus, "--as-json-lines"],
                         check=True, capture_output=True, text=True).stdout
    names = set()
    for line in out.splitlines():
        try:
            name = json.loads(line).get("organism", {}).get("organism_name", "")
        except json.JSONDecodeError:
            continue
        binomial = " ".join(name.split()[:2])
        if is_named_species(name) and name.split()[0] == genus and binomial != species_name:
            names.add(binomial)
    return sorted(names)


def main():
    parser = argparse.ArgumentParser(description="List bacterial species by number of chromosome/complete GenBank genomes.")
    parser.add_argument("--min", type=int, required=True, help="Fewest genomes a listed species may have")
    parser.add_argument("--max", type=int, help="Most genomes a listed species may have (default: no limit)")
    parser.add_argument("-o", "--output", required=True, help="CSV to write")
    parser.add_argument("--datasets", default="datasets", help="Path of the NCBI datasets CLI")
    parser.add_argument("--keep-no-congener", action="store_true",
                        help="Keep species whose genus has no other named species with a genome")
    args = parser.parse_args()

    assemblies = assembly_taxids(args.datasets)
    species = species_of(set(assemblies.values()), args.datasets)
    counts = Counter(species[t] for t in assemblies.values() if t in species)
    print(f"{len(assemblies)} assemblies, {len(counts)} species", file=sys.stderr)

    named_per_genus = Counter(genus for (_, name, genus) in counts if genus and is_named_species(name))
    rows = []
    for (taxid, name, genus), n in counts.items():
        if n < args.min or (args.max is not None and n > args.max):
            continue
        if not is_named_species(name):
            print(f"left out, not a named species: {name} ({n})", file=sys.stderr)
            continue
        notes = f"NCBI taxid {taxid}"
        if named_per_genus[genus] < 2:  # no congener among the chromosome/complete assemblies: look at drafts
            others = other_named_species(genus, name, args.datasets) if genus else []
            if others:
                notes += ("; no other species of the genus has a chromosome/complete genome, so the outgroup"
                          f" must be given by hand (draft genomes: {', '.join(others)})")
            elif args.keep_no_congener:
                notes += "; no other named species of the genus has a genome, so there is no outgroup in the genus"
            else:
                print(f"left out, no other named species of the genus has a genome: {name} ({n})", file=sys.stderr)
                continue
        rows.append((name, n, notes, ""))
    rows.sort(key=lambda r: (-r[1], r[0]))

    with open(args.output, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["Species Name", "Genomes", "Notes", "Outgroup"])
        writer.writerows(rows)
    print(f"Wrote {len(rows)} species to {args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
