import contextlib
import csv
import glob
import os
import random
import re
import time
from Bio.SeqIO.FastaIO import SimpleFastaParser

# Any feature key: Panaroo writes "feature"; Roary also writes "misc_feature" for group_* genes.
_FEATURE_RE = re.compile(r"^FT   (\S+)\s+(\d+)\.\.(\d+)")
_LABEL_RE = re.compile(r"^FT\s+/label=(.+)$")
# The whole core alignment as one more level, the largest: every gene subset can be compared against the
# complete core genome, and the species' demarcation is taken from it.
FULL_CORE_NAME = "full_core_genome"
# The gene numbers the lab asked for and how many random subsets are drawn at each. (The rarefaction of the
# lab's Bacillus paper, Wang et al., Figure 4, used 1, 3, 7, 20, 100, 200, 400 and 700 genes, with 500
# subsets each.) A level with more genes than the species has is left out.
DEFAULT_GENE_COUNTS = (1, 3, 7, 20, 100, 500)
DEFAULT_REPLICATES = 100
# Written by plan_rarefaction: every genome's name with one alignment column, the outgroup first. On one
# fixed tree EcoSim reads from the sequence file only the outgroup's name and the alignment length, and the
# length is set for each replicate, so no replicate needs an alignment of its own.
NAMES_FASTA = "genome_names.fasta"


class NothingToDraw(ValueError):
    """The settings leave the rarefaction nothing to run: no gene number that can be drawn, and no whole core genome."""


def load_gene_coordinates(header_embl):
    """
    Parse a Panaroo/Roary core_alignment_header.embl into [(label, start, end), ...].

    Coordinates are 0-based, end-exclusive slices into the concatenated
    core_gene_alignment.aln, one entry per core gene, in alignment order.
    """
    genes = []
    current = None
    with open(header_embl) as handle:
        for line in handle:
            feature = _FEATURE_RE.match(line)
            if feature:
                if current:
                    genes.append(tuple(current))
                current = [f"gene_{len(genes) + 1}", int(feature.group(2)) - 1, int(feature.group(3))]
                continue
            label = _LABEL_RE.match(line)
            if label and current:
                current[0] = label.group(1).strip()
    if current:
        genes.append(tuple(current))
    return genes


def find_gene_header(alignment_path):
    """
    Locate the gene-coordinate header Panaroo wrote next to a core alignment:
    core_gene_alignment.aln -> core_alignment_header.embl,
    core_gene_alignment_filtered.aln -> core_alignment_filtered_header.embl.
    """
    folder = os.path.dirname(os.path.abspath(alignment_path))
    name = "core_alignment_filtered_header.embl" if "filtered" in os.path.basename(alignment_path) \
        else "core_alignment_header.embl"
    candidate = os.path.join(folder, name)
    return candidate if os.path.exists(candidate) else None


def _read_alignment(input_fasta):
    """[(id, sequence), ...] of an aligned FASTA; ValueError if it is empty or not aligned."""
    # Plain (id, str) pairs: slicing str is far cheaper than Bio.Seq in the inner loop.
    with open(input_fasta) as handle:
        sequences = [(title.split(None, 1)[0], seq) for title, seq in SimpleFastaParser(handle)]
    if not sequences:
        raise ValueError("Input FASTA file is empty or not found.")
    seq_len = len(sequences[0][1])
    if any(len(seq) != seq_len for _, seq in sequences):
        raise ValueError("Not all sequences are the same length. Please align them first.")
    return sequences


def check_genes_tile(genes, seq_len, gene_header):
    """ValueError unless the genes of a header ([(label, start, end), ...]) tile an alignment of seq_len columns
    exactly. Anything else means a header from another run, or an entry format the parser does not understand."""
    ends = [0] + [end for _, _, end in genes[:-1]]
    if not genes or any(start != prev for (_, start, _), prev in zip(genes, ends)) or genes[-1][2] != seq_len:
        raise ValueError(
            f"Genes in {os.path.basename(gene_header)} do not tile the {seq_len} bp alignment; "
            "the header must come from the same Panaroo run as the alignment."
        )


def _draws(sequences, gene_header, gene_counts, trials_per_count, random_seed, skip_absent_genes, each_gene):
    """(the pool of genes that is sampled, [(name, gene_count, trial, [indices into the pool]), ...]).

    Each replicate holds gene_count distinct genes (drawn without replacement); replicates are drawn
    independently of one another, all from one random stream, so a seed gives the same subsets again.
    """
    if not gene_header or not os.path.exists(gene_header):
        raise FileNotFoundError(
            "Gene coordinate file not found. Rarefaction samples real core genes and needs the "
            "core_alignment_header.embl that Panaroo writes next to core_gene_alignment.aln."
        )
    seq_len = len(sequences[0][1])
    genes = load_gene_coordinates(gene_header)
    if not genes:
        raise ValueError(f"No gene features found in {gene_header}")
    check_genes_tile(genes, seq_len, gene_header)
    print(f"Loaded {len(genes)} core genes from {os.path.basename(gene_header)}")

    if skip_absent_genes:
        present = [g for g in genes if all(seq[g[1]:g[2]].strip("-") for _, seq in sequences)]
        if len(present) < len(genes):
            print(f"Skipping {len(genes) - len(present)} gene(s) that are all gaps in at least one genome; "
                  f"sampling from {len(present)}.")
        genes = present

    # Panaroo concatenates core genes in os.listdir() order, which depends on the
    # filesystem, so sort by name to make a seed pick the same genes on any machine.
    genes.sort(key=lambda g: g[0])

    rng = random.Random(random_seed)
    draws = []
    # A gene number given twice is drawn once: its replicates are named after it, and a second set would
    # take the names of the first.
    for gene_count in dict.fromkeys(gene_counts):
        if gene_count > len(genes):
            print(f"⚠️  Skipping g={gene_count}: only {len(genes)} core genes available.")
            continue
        if each_gene and gene_count == 1:
            chosen_sets = [[i] for i in range(len(genes))]
            print(f"g=1: one replicate per core gene ({len(chosen_sets)} replicates).")
        else:
            chosen_sets = [sorted(rng.sample(range(len(genes)), gene_count)) for _ in range(trials_per_count)]
        draws.extend((f"sim_species_g{gene_count}_t{trial}", gene_count, trial, chosen)
                     for trial, chosen in enumerate(chosen_sets, start=1))
    return genes, draws


def _write_manifest(manifest_path, genes, draws, gene_header, seq_len, include_full):
    """rarefaction_genes.csv: the genes of every replicate, and the whole alignment as the last row."""
    manifest = [[name, gene_count, trial, sum(genes[i][2] - genes[i][1] for i in chosen),
                 ";".join(genes[i][0] for i in chosen), len(genes)]
                for name, gene_count, trial, chosen in draws]
    if include_full:
        all_genes = load_gene_coordinates(gene_header)
        manifest.append([FULL_CORE_NAME, len(all_genes), "", seq_len, "all", len(all_genes)])
    # sampled_from: how many genes each row's genes were drawn from. For the replicates that is
    # the pool left after skip_absent_genes, usually well below the alignment's gene count, and
    # the plots state it; it was otherwise only printed above.
    os.makedirs(os.path.dirname(os.path.abspath(manifest_path)), exist_ok=True)
    # Whole or not at all: step 8 runs what the list holds, and a step 7 that is stopped while it writes
    # must not leave the first part of a list, which reads like a shorter one.
    unfinished = f"{manifest_path}.tmp"
    try:
        with open(unfinished, "w", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(["file", "gene_count", "trial", "alignment_bp", "genes", "sampled_from"])
            writer.writerows(manifest)
        os.replace(unfinished, manifest_path)
    except BaseException:
        with contextlib.suppress(OSError):
            os.remove(unfinished)
        raise
    return manifest


def _size(count):
    """A number of bytes in words: about 12.1 GB, about 480 MB, under 1 MB."""
    if count < 1e6:
        return "under 1 MB"
    return f"about {count / 1e9:.1f} GB" if count >= 999.5e6 else f"about {round(count / 1e6)} MB"


def _something_to_run(genes, draws, gene_counts, include_full):
    """NothingToDraw when the settings leave nothing to run; raised before anything is written."""
    if not draws and not include_full:
        raise NothingToDraw(
            f"there is nothing for the rarefaction to run: every gene number asked for "
            f"({', '.join(str(count) for count in dict.fromkeys(gene_counts))}) is above the {len(genes)} core "
            "genes that can be drawn from, and the whole core genome is left out (--no-full-core). Lower "
            "--gene-counts or drop --no-full-core.")


def write_genome_names(sequence_ids, output_folder):
    """<output_folder>/genome_names.fasta (NAMES_FASTA): the genomes in this order, the outgroup first."""
    path = os.path.join(output_folder, NAMES_FASTA)
    with open(path, "w") as f_out:
        for seq_id in sequence_ids:
            f_out.write(f">{seq_id}\nA\n")
    return path


def _names_in(fasta):
    with open(fasta) as handle:
        return [title.split(None, 1)[0] for title, _ in SimpleFastaParser(handle)]


def _names_of_a_replicate(folder):
    """The genomes of a folder whose step 7 wrote a FASTA per replicate; None when it holds no such FASTA.
    Each of those holds the same genomes in the same order, so the smallest is read."""
    fastas = [path for path in glob.glob(os.path.join(glob.escape(str(folder)), "*.fasta"))
              if os.path.basename(path) != NAMES_FASTA and os.path.getsize(path) > 0]
    if not fastas:
        return None
    return _names_in(min(fastas, key=lambda path: (os.path.getsize(path), path))) or None


def genome_names_from_replicates(folder):
    """
    Write genome_names.fasta in a folder whose step 7 wrote a FASTA per replicate (create_rarefaction_fastas:
    with --per-replicate-trees, and in every run from before the rarefaction ran on lengths alone). Each of
    those holds the same genomes in the same order, so the smallest is read. Returns the path, or None when
    the folder holds no such FASTA.
    """
    names = _names_of_a_replicate(folder)
    return write_genome_names(names, folder) if names else None


def rarefaction_genome_names(folder):
    """The genomes step 7 set this folder's rarefaction up for, the outgroup first: those of genome_names.fasta,
    or of a replicate's FASTA where step 7 wrote one per replicate. None when the folder holds neither."""
    listed = os.path.join(str(folder), NAMES_FASTA)
    return (_names_in(listed) if os.path.exists(listed) else None) or _names_of_a_replicate(folder)


def create_rarefaction_fastas(input_fasta,
                              output_folder="rarefaction_fastas",
                              gene_header=None,
                              gene_counts=None,
                              trials_per_count=DEFAULT_REPLICATES,
                              random_seed=42,
                              manifest_path=None,
                              skip_absent_genes=True,
                              each_gene=False,
                              include_full=True,
                              before_writing=None,
                              on_timed=None):
    """
    Build rarefaction replicates by sampling whole core genes, not fixed-width
    windows: each sim_species_g{N}_t{T}.fasta concatenates N distinct genes
    (drawn without replacement) using the boundaries in gene_header.

    Used when every replicate gets a tree of its own (--per-replicate-trees), which needs its sequences.
    On one fixed tree no replicate needs a FASTA: see plan_rarefaction.

    Panaroo pads a core gene with '-' in genomes that lack it. With
    skip_absent_genes, genes that are all gaps in any genome (outgroup included)
    are not sampled, so a small replicate never holds blank genomes that would
    look identical to EcoSim or leave the root without data.

    With each_gene, the 1-gene level uses every core gene once (one replicate per
    gene) instead of trials_per_count random genes, so genes can be compared.
    With include_full, the whole alignment is also written as
    full_core_genome.fasta (every core gene, gaps included).

    The genes used by every replicate are written to manifest_path
    (default: <output_folder>/rarefaction_genes.csv).

    before_writing: called once the draws are settled and before anything is written. A caller that clears
    the output folder of an earlier run does it there, so that a call that cannot draw (no header, nothing
    to run: NothingToDraw) leaves that run's files as they were.

    on_timed(name, seconds) is called for each file written, with the time writing it took
    (steps/timing.py sums these per gene count).
    """
    if gene_counts is None:
        gene_counts = list(DEFAULT_GENE_COUNTS)
    sequences = _read_alignment(input_fasta)
    genes, draws = _draws(sequences, gene_header, gene_counts, trials_per_count, random_seed,
                          skip_absent_genes, each_gene)
    _something_to_run(genes, draws, gene_counts, include_full)
    if before_writing:
        before_writing()
    os.makedirs(output_folder, exist_ok=True)
    # Every replicate is a copy of its genes for every genome: with the default gene numbers and replicates
    # that is some 60,000 gene copies a genome, many times the alignment itself. Said before it is written.
    columns = sum(genes[i][2] - genes[i][1] for _, _, _, chosen in draws for i in chosen)
    files = len(draws) + bool(include_full)
    print(f"Writing {files} FASTA file{'' if files == 1 else 's'}, "
          f"{_size(len(sequences) * (columns + (len(sequences[0][1]) if include_full else 0)))} in all "
          "(fewer replicates or gene numbers make it less).")

    for name, _, _, chosen in draws:
        began = time.perf_counter()
        with open(os.path.join(output_folder, f"{name}.fasta"), "w") as f_out:
            for seq_id, seq in sequences:
                combined = ''.join(seq[genes[i][1]:genes[i][2]] for i in chosen)
                f_out.write(f">{seq_id}\n{combined}\n")
        if on_timed:
            on_timed(name, time.perf_counter() - began)

    if include_full:
        # Same sequences as the input, so step 7b can reuse the step-5 tree for it.
        began = time.perf_counter()
        with open(os.path.join(output_folder, f"{FULL_CORE_NAME}.fasta"), "w") as f_out:
            for seq_id, seq in sequences:
                f_out.write(f">{seq_id}\n{seq}\n")
        if on_timed:
            on_timed(FULL_CORE_NAME, time.perf_counter() - began)

    manifest_path = manifest_path or os.path.join(output_folder, "rarefaction_genes.csv")
    manifest = _write_manifest(manifest_path, genes, draws, gene_header, len(sequences[0][1]), include_full)
    print(f"✅ Done. Generated {len(manifest)} FASTA files in '{output_folder}' (genes listed in {manifest_path}).")


def plan_rarefaction(input_fasta,
                     output_folder="rarefaction_fastas",
                     gene_header=None,
                     gene_counts=None,
                     trials_per_count=DEFAULT_REPLICATES,
                     random_seed=42,
                     manifest_path=None,
                     skip_absent_genes=True,
                     each_gene=False,
                     include_full=True,
                     before_writing=None):
    """
    Draw the rarefaction replicates for a run in which every replicate uses one fixed tree.

    The same draws as create_rarefaction_fastas, and the same manifest, but no FASTA per replicate: on a
    fixed tree a replicate differs from another, for EcoSim, only in the length of its genes' alignment,
    which the manifest states (alignment_bp). Writes the manifest and <output_folder>/genome_names.fasta
    (NAMES_FASTA). Returns the manifest's rows. before_writing: as for create_rarefaction_fastas.
    """
    if gene_counts is None:
        gene_counts = list(DEFAULT_GENE_COUNTS)
    sequences = _read_alignment(input_fasta)
    genes, draws = _draws(sequences, gene_header, gene_counts, trials_per_count, random_seed,
                          skip_absent_genes, each_gene)
    _something_to_run(genes, draws, gene_counts, include_full)
    if before_writing:
        before_writing()
    os.makedirs(output_folder, exist_ok=True)
    write_genome_names([seq_id for seq_id, _ in sequences], output_folder)
    manifest_path = manifest_path or os.path.join(output_folder, "rarefaction_genes.csv")
    manifest = _write_manifest(manifest_path, genes, draws, gene_header, len(sequences[0][1]), include_full)
    levels = sorted({row[1] for row in manifest if row[0] != FULL_CORE_NAME})
    print(f"✅ Done. Drew {len(draws)} gene subsets at {len(levels)} gene number(s) "
          f"({', '.join(map(str, levels))}){' and the whole core genome' if include_full else ''} "
          f"(genes listed in {manifest_path}).")
    return manifest


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Create gene-level rarefaction FASTAs from a Panaroo core alignment")
    parser.add_argument("input_fasta", help="core_gene_alignment.aln (or a sorted/deduplicated copy)")
    parser.add_argument("--gene-header", default=None,
                        help="core_alignment_header.embl (default: next to the alignment)")
    parser.add_argument("--output-folder", default="rarefaction_fastas")
    parser.add_argument("--gene-counts", type=int, nargs="+", default=None)
    parser.add_argument("--trials", type=int, default=DEFAULT_REPLICATES)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--keep-absent-genes", action="store_true",
                        help="Also sample genes that are all gaps in some genome")
    parser.add_argument("--each-gene", action="store_true",
                        help="At the 1-gene level, use every core gene once instead of random trials")
    parser.add_argument("--no-full-core", action="store_true",
                        help="Don't also write the whole alignment as full_core_genome.fasta")
    args = parser.parse_args()

    create_rarefaction_fastas(
        input_fasta=args.input_fasta,
        output_folder=args.output_folder,
        gene_header=args.gene_header or find_gene_header(args.input_fasta),
        gene_counts=args.gene_counts,
        trials_per_count=args.trials,
        random_seed=args.seed,
        skip_absent_genes=not args.keep_absent_genes,
        each_gene=args.each_gene,
        include_full=not args.no_full_core,
    )
