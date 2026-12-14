"""Run from the repo root: python -m unittest steps.test_rarefaction_pipeline"""
import contextlib
import csv
import io
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import pipeline
from steps import delimitation, rarefaction_counts, visualize_ecotypes
from steps.ecosim_steps import EcoSimStepsError, replicate_project
from steps.outputs import DEFAULT_KEEP
from steps.parsing import FULL_CORE_XML, parse_ecosim_xml
from steps.rarefaction import NAMES_FASTA
from steps.rarefaction_counts import (BOOTSTRAP_COLUMNS, BOOTSTRAP_TABLE, COUNT_COLUMNS, COUNTS_TABLE, MADE_FROM,
                                      STORE, read_store, write_store)
from steps.test_rarefaction_counts import FakeEcoSimSteps, fake_ecosim

# The rarefaction on one tree (steps 7 to 10 of pipeline.run_tree_pipeline) in a folder as steps 4 to 6 leave
# it, with a stand-in for EcoSim.
#
# Ten core genes in the alignment's order, each another power of two long: the length of a gene subset then
# names its genes, and the number of ones in its binary form is how many they are. 1,023 bp in all.
GENES = {"rpoB": 64, "group_7": 1, "gyrA": 256, "atpD": 8, "dnaK": 512, "recA": 2, "group_12": 32, "pgi": 4,
         "tuf": 128, "ftsZ": 16}
WHOLE = sum(GENES.values())
INGROUP = [f"g{number}" for number in range(1, 9)]
GENOMES = ["outgroup", *INGROUP]
TREE = ("(outgroup:1,(((g1:0.01,g2:0.01):0.01,(g3:0.01,g4:0.01):0.01):0.05,"
        "((g5:0.01,g6:0.01):0.01,(g7:0.01,g8:0.01):0.01):0.05):0.1);\n")
# The same tree as step 5 keeps it for step 9, with the tree builder's support value on every inner branch.
SUPPORT_TREE = ("(outgroup:1,(((g1:0.01,g2:0.01)0.91:0.01,(g3:0.01,g4:0.01)0.82:0.01)0.95:0.05,"
                "((g5:0.01,g6:0.01)0.73:0.01,(g7:0.01,g8:0.01)0.64:0.01)0.99:0.05)1.00:0.1);\n")
MANIFEST = "rarefaction_genes.csv"
# Step 9's tables of the species' result. The third is made from SUPPORT_TREE.
RESULT_TABLES = ("ecotype_summary.csv", "ecotype_membership.csv", "ecotype_tree_support.csv")


def gene_columns():
    """{gene: (its first column, the column after its last)} in the alignment, counted from 0."""
    columns, start = {}, 0
    for gene, length in GENES.items():
        columns[gene] = (start, start + length)
        start += length
    return columns


COLUMNS = gene_columns()


def header():
    """core_alignment_header.embl as Panaroo writes it."""
    return "".join(f"FT   feature         {start + 1}..{end}\nFT                   /label={gene}.aln\n"
                   for gene, (start, end) in COLUMNS.items())


def alignment(lacking=("group_12",)):
    """The core alignment. The outgroup lacks group_12, so that gene is never drawn and nine are left to draw
    from (lacking: the genes it lacks, where they are others). The ingroup differs in one column, in tuf,
    where g5 to g8 have a C: MED finds two nodes in a gene subset that holds tuf and one in any other."""
    outgroup = ["T"] * WHOLE
    for gene in lacking:
        outgroup[slice(*COLUMNS[gene])] = "-" * GENES[gene]
    records = [("outgroup", "".join(outgroup))]
    for number, name in enumerate(INGROUP, start=1):
        sequence = ["A"] * WHOLE
        if number > 4:
            sequence[COLUMNS["tuf"][0] + 5] = "C"
        records.append((name, "".join(sequence)))
    return "".join(f">{name}\n{sequence}\n" for name, sequence in records)


def genes_of(length):
    """How many genes an alignment of this length holds."""
    return bin(length).count("1")


def clades(count):
    """The ingroup as so many clades of TREE: what the stand-in EcoSim demarcates."""
    sizes = {1: [8], 2: [4, 4], 3: [4, 2, 2], 4: [2, 2, 2, 2], 8: [1] * 8}[count]
    return [INGROUP[sum(sizes[:i]):sum(sizes[:i + 1])] for i in range(len(sizes))]


class InTurn:
    """The answers of the stand-in EcoSim (the ecotypes argument of fake_ecosim): for each number of genes,
    the numbers of ecotypes of its runs one after the other, the last one for every run after that. None is
    a run that fails. A run of a gene number that is not listed is an error of the test (KeyError).
    The order of the runs is that of the plan as long as they run one at a time (threads=1)."""

    def __init__(self, answers):
        self.left = {genes: list(counts) for genes, counts in answers.items()}

    def __call__(self, length, names):
        counts = self.left[genes_of(length)]
        count = counts.pop(0) if len(counts) > 1 else counts[0]
        return None if count is None else clades(count)


class CutShort(Exception):
    """Whatever ends a run of the pipeline before its time: a crash, a full disk, the power."""


def until(runs, answers):
    """As answers for so many runs of EcoSim; the run after them ends the pipeline's run."""
    left = [runs]

    def ecotypes(length, names):
        if not left[0]:
            raise CutShort()
        left[0] -= 1
        return answers(length, names)
    return ecotypes


class UnreadableTree(FakeEcoSimSteps):
    """An EcoSim that cannot read the tree it is given: it says ten lines and gets as far as no replicate."""

    def prepare(self, fasta, tree, output, threads=1, timeout=None):
        self.prepared.append((Path(fasta), Path(tree)))
        return False, "".join(f"EcoSim's line {number}\n" for number in range(1, 11))


class NoFitFor(FakeEcoSimSteps):
    """An EcoSim whose hill climb finds no fit for the replicates named (it ends at zero likelihood). EcoSim
    saves a result for such a replicate and demarcates its ecotypes all the same."""

    def __init__(self, ecotypes, unfitted):
        super().__init__(ecotypes)
        self.unfitted = set(unfitted)

    def run(self, mode, project, output, threads=1, timeout=None):
        if mode == "fit":  # one at a time (threads=1), so the likelihood is that of this run
            self.likelihood = "0" if Path(project).name[:-len("_project.xml")] in self.unfitted else "0.0150"
        return super().run(mode, project, output, threads, timeout)


# What seed 42 draws at 1, 3 and 7 genes, four subsets of each, from the nine genes that every genome has.
# Python's seeded random stream is the same on every machine: if this changes, a run can no longer be
# repeated from the seed in its record.
SEED_42 = {
    "sim_species_g1_t1": "dnaK", "sim_species_g1_t2": "atpD", "sim_species_g1_t3": "gyrA",
    "sim_species_g1_t4": "group_7",
    "sim_species_g3_t1": "ftsZ group_7 pgi", "sim_species_g3_t2": "dnaK gyrA tuf",
    "sim_species_g3_t3": "atpD recA rpoB", "sim_species_g3_t4": "dnaK group_7 tuf",
    "sim_species_g7_t1": "atpD dnaK group_7 gyrA recA rpoB tuf",
    "sim_species_g7_t2": "atpD dnaK group_7 gyrA recA rpoB tuf",
    "sim_species_g7_t3": "atpD dnaK ftsZ gyrA recA rpoB tuf",
    "sim_species_g7_t4": "atpD dnaK ftsZ gyrA pgi recA rpoB",
}


def replicates_of(draws, whole=4):
    """The replicates of a run in the order they are run and stored, each as (file, level, number of genes,
    trial, alignment length): the drawn subsets, then so many runs of the whole core genome."""
    plan = []
    for file, genes in draws.items():
        genes = genes.split()
        plan.append((file, str(len(genes)), len(genes), int(file.rsplit("_t", 1)[1]),
                     sum(GENES[gene] for gene in genes)))
    return plan + [(f"full_core_genome_t{trial}", "all", len(GENES), trial, WHOLE) for trial in range(1, whole + 1)]


REPLICATES = replicates_of(SEED_42)
DRAWN = REPLICATES[:12]
# The numbers of ecotypes the stand-in EcoSim gives in most tests: by the number of genes, run after run.
ANSWERS = {1: [8, 8, 4, 8], 3: [4, 3, 4, 2], 7: [2, 3, 3, 3], 10: [3, 2, 3, 3]}
COUNTS = [count for genes in (1, 3, 7, 10) for count in ANSWERS[genes]]
# With those, three runs of the whole core genome give the modal 3 ecotypes (the first, third and fourth),
# and seed 42 picks the fourth: g1-g4, g5-g6 and g7-g8 are the species' ecotypes.
CHOSEN = "full_core_genome_t4"
# Against those three: the adjusted Rand index of the ingroup cut into 8, 4, 3 and 2 clades, and the share
# of the three that are among the clades (worked out by hand).
AGREEMENT = {8: ("0.0000", "0.0000"), 4: ("0.5882", "0.6667"), 3: ("1.0000", "1.0000"), 2: ("0.6957", "0.3333")}
# The same number of ecotypes at every run of a gene number.
STEADY = {1: [8], 3: [4], 7: [2], 10: [3]}
STEADY_COUNTS = [8] * 4 + [4] * 4 + [2] * 4 + [3] * 4


def stored_row(replicate, count, chosen=False, fit="each"):
    """A replicate's line of the store when the stand-in EcoSim fitted it anew (count None: no result)."""
    file, level, genes, trial, length = replicate
    row = {"method": "ecosim", "file": file, "level": level, "gene_count": genes, "trial": trial,
           "alignment_bp": length, "fit": fit, "ecotype_count": count, "criterion": None, "likelihood": None,
           "fit_ok": None, "npop": None, "omega": None, "sigma": None, "ecotypes": None, "chosen": chosen}
    if count is not None:
        row.update(criterion="1.50x", likelihood="0.0150", fit_ok=True, npop=str(count), omega="0.5",
                   sigma="0.25", ecotypes=clades(count))
    return row


def stored_rows(counts, chosen, replicates=REPLICATES):
    return [stored_row(replicate, count, chosen=replicate[0] == chosen) for replicate, count in zip(replicates, counts)]


def counted(row):
    """The line of rarefaction_counts.csv for a line of the store: nothing where the store has no value."""
    return {column: "" if row.get(column) is None else str(row[column]) for column in COUNT_COLUMNS}


def fits(replicates):
    """The stand-in EcoSim's record of these replicates fitted anew, one run each."""
    return [("fit", f"{file}_project.xml", length) for file, _, _, _, length in replicates]


def noting(done):
    """A step_done for run_tree_pipeline that notes in `done` the number of each step it is told of. (Step 8
    is told with what it settled at run time, as keywords: Step7Test reads those.)"""
    return lambda step, **settled: done.append(step)


# What step 8 says on stderr, and stops with, when no replicate of the largest gene number gave a result.
NO_RESULT_FOR_THE_MOST_GENES = (
    "Error: EcoSim gave no result for the largest gene number, which the species' demarcation is chosen from "
    "(the lines above say why). The inputs and the replicates that did finish are kept: --start-step 8 goes on "
    "from them, and runs every replicate again if EcoSim or its helper programs were changed in between.\n")


class RarefactionFolder(unittest.TestCase):
    """A species folder as steps 4 to 6 leave it, and the later steps run in it."""
    folder = "species"

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name) / self.folder
        panaroo = self.base / "output_roary" / "results"
        panaroo.mkdir(parents=True)
        self.alignment = panaroo / "core_gene_alignment.aln"
        self.alignment.write_text(alignment())
        self.header = panaroo / "core_alignment_header.embl"
        self.header.write_text(header())
        temp = self.base / "pipeline_temp_core_gene_alignment"
        self.sorted_fasta = temp / "tree_rdy_fastas" / "core_gene_alignment_sorted.fasta"
        self.sorted_fasta.parent.mkdir(parents=True)
        self.sorted_fasta.write_text(alignment())
        self.unrooted = temp / "trees_final" / "core_gene_alignment_sorted_tree.nwk"
        self.unrooted.parent.mkdir()
        self.unrooted.write_text(TREE)
        self.rooted = self.base / "rerooted_trees" / "core_gene_alignment.nwk"
        self.rooted.parent.mkdir()
        self.rooted.write_text(TREE)
        self.jar = Path(tmp.name) / "ecosim.jar"
        self.jar.write_text("")
        self.out = self.base / "ecosim_output_core_gene_alignment"
        self.inputs = self.base / "rarefaction_fastas_core_gene_alignment"
        self.checkpoint = self.inputs / "ecosim_runs" / "replicates_so_far.jsonl.gz"

    def run_steps(self, start=7, stop=8, **options):
        """Steps start to stop of the pipeline, at gene numbers 1, 3 and 7 with four replicates of each, one at
        a time, unless the options say otherwise. Returns (exit code or None, what it printed, its stderr)."""
        options = {"gene_counts": [1, 3, 7], "replicates": 4, "threads": 1, **options}
        out, err = io.StringIO(), io.StringIO()
        code = None
        with mock.patch.object(pipeline, "ECOSIM_JAR", str(self.jar)), \
                contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            try:
                pipeline.run_tree_pipeline(str(self.alignment), start, "outgroup", str(self.base), stop_step=stop,
                                           **options)
            except SystemExit as stopped:
                code = stopped.code
        return code, out.getvalue(), err.getvalue()

    def run_to(self, stop=8, answers=ANSWERS, **options):
        """Steps 7 to stop with the stand-in EcoSim, which must end well and without a warning.
        Returns (the stand-in, what the run printed)."""
        with fake_ecosim(InTurn(answers)) as ecosim:
            code, out, err = self.run_steps(7, stop, **options)
        self.assertIsNone(code, out + err)
        self.assertEqual(err, "")
        return ecosim, out

    def table(self, name):
        with open(self.out / name, newline="") as handle:
            return list(csv.DictReader(handle))

    def stored(self, method="ecosim"):
        return [row for row in read_store(self.out / STORE) if row["method"] == method]

    def chosen(self):
        return [row["file"] for row in read_store(self.out / STORE) if row.get("chosen")]

    @staticmethod
    def names_in(folder):
        return sorted(path.name for path in folder.iterdir())

    def finished_run(self, **options):
        """Steps 7 to 9 with the stand-in EcoSim in a folder that holds step 5's tree with its support values,
        so that step 9 leaves every table of the species' result: it reads ecotype_tree_support.csv off that tree."""
        self.out.mkdir(exist_ok=True)
        (self.out / "full_core_tree_support.nwk").write_text(SUPPORT_TREE)
        self.run_to(stop=9, **options)
        self.assertEqual([name for name in RESULT_TABLES if not (self.out / name).exists()], [])

    # What the analyses after step 10 make of a run's ecotypes: the tables of --niche, --ani and --gene-content.
    # Only those analyses write them again.
    MADE_OF_THE_ECOTYPES = ("ecotype_niche_association.csv", "ecotype_x_host.csv", "ecotype_x_niche.csv",
                            "ecotype_x_country.csv", "method_niche_association.csv", "method_niche_crosstab.csv",
                            "ecotype_ani.csv", "gene_ecotype_association.csv", "ecotype_unique_genes.csv")

    def finished_run_with_its_analyses(self):
        """Steps 7 to 10 with the stand-in EcoSim and the rarefaction inputs kept, then what the analyses after
        step 10 leave, written here by hand, and the files of steps 4 to 6 as those steps leave them when they
        are run again (a run that finishes has deleted them). Returns (the files that describe the ecotypes of
        that run, files beside them that do not)."""
        self.out.mkdir(exist_ok=True)
        (self.out / "full_core_tree_support.nwk").write_text(SUPPORT_TREE)
        with fake_ecosim(InTurn(ANSWERS)):
            code, out, err = self.run_steps(7, 10, keep=DEFAULT_KEEP | {"rarefaction"})
        self.assertIsNone(code, out + err)
        for name in self.MADE_OF_THE_ECOTYPES:
            (self.out / name).write_text("of the run before\n")
        describes = [self.out / name for name in (FULL_CORE_XML, STORE, COUNTS_TABLE, *RESULT_TABLES,
                                                  "rarefaction_comparison.csv", "rarefaction_by_gene_count.csv",
                                                  "ecotype_support.csv", *self.MADE_OF_THE_ECOTYPES)]
        describes += [path for path in (self.out / "ecotype_plots").iterdir()]
        self.assertGreater(len(describes), 19)  # there are figures among them
        self.assertEqual([path.name for path in describes if not path.exists()], [])
        # Step 2's ANI of the genomes, their labels, the clone map, and what GMYC, MED and AdaptML wrote: none
        # of them is a table of this run's ecotypes, or the method replaces it itself.
        stays = [self.base / "fastani.tsv", self.out / "genome_metadata.csv", self.out / "clone_groups.csv",
                 self.out / "gmyc_membership.csv", self.out / "adaptml_habitats.csv",
                 self.base / "med_output_core_gene_alignment" / "ecotype_membership.csv"]
        for path in stays:
            path.parent.mkdir(exist_ok=True)
            # The clone map is read by step 9: it has its header, and no clone.
            path.write_text("representative,member\n" if path.name == "clone_groups.csv" else "not of the ecotypes\n")
        stays.append(self.out / "full_core_tree_support.nwk")
        for path, held in ((self.sorted_fasta, alignment()), (self.unrooted, TREE)):
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(held)
        return describes, stays

    @staticmethod
    def losing(path, answers=ANSWERS):
        """The stand-in EcoSim's answers (see InTurn) from an EcoSim whose first replicate finds this file gone:
        lost after the checks at the start of the run, which found it, and before the methods that read it."""
        in_turn = InTurn(answers)

        def ecotypes(length, names):
            path.unlink(missing_ok=True)
            return in_turn(length, names)
        return ecotypes

    def cut_short(self, runs=14, **options):
        """Steps 7 and 8 with the stand-in EcoSim, which gives the STEADY answers and is cut short in its run
        after so many: after 14, in the third run of the whole core genome. What a rerun at step 8 goes on from
        is then in self.checkpoint."""
        with fake_ecosim(until(runs, InTurn(STEADY))), self.assertRaises(CutShort):
            self.run_steps(7, 8, **options)

    def files(self):
        """Every file in the species folder with what it holds."""
        return {str(path.relative_to(self.base)): path.read_bytes() for path in self.base.rglob("*") if path.is_file()}

    def assert_untouched(self, before):
        """Asserts that the species folder holds the files that files() listed as `before`, each as it was, and
        no other."""
        after = self.files()
        self.assertEqual(sorted(before.keys() - after.keys()), [], "removed")
        self.assertEqual(sorted(after.keys() - before.keys()), [], "added")
        self.assertEqual(sorted(name for name in before if after[name] != before[name]), [], "written over")


class Step7Test(RarefactionFolder):
    def test_step_7_lists_the_subsets_the_seed_draws_with_their_genes_and_lengths(self):
        code, out, err = self.run_steps(7, 7)
        self.assertIsNone(code, err)
        expected = [{"file": file, "gene_count": str(genes), "trial": str(trial), "alignment_bp": str(length),
                     "genes": ";".join(f"{gene}.aln" for gene in SEED_42[file].split()), "sampled_from": "9"}
                    for file, _, genes, trial, length in DRAWN]
        expected.append({"file": "full_core_genome", "gene_count": "10", "trial": "", "alignment_bp": "1023",
                         "genes": "all", "sampled_from": "10"})
        self.assertEqual(self.table(MANIFEST), expected)
        self.assertIn("Drew 12 gene subsets at 3 gene number(s) (1, 3, 7) and the whole core genome", out)

    def test_step_7_writes_the_names_of_the_genomes_and_no_alignment_of_a_replicate(self):
        self.run_steps(7, 7)
        self.assertEqual(self.names_in(self.inputs), [NAMES_FASTA])
        self.assertEqual((self.inputs / NAMES_FASTA).read_text(), "".join(f">{name}\nA\n" for name in GENOMES))

    def test_a_gene_that_a_genome_lacks_is_never_drawn(self):
        code, out, err = self.run_steps(7, 7, gene_counts=[1, 9], replicates=100, seed=3)
        self.assertIsNone(code, err)
        drawn = [row for row in self.table(MANIFEST) if row["file"] != "full_core_genome"]
        self.assertEqual(len(drawn), 200)
        # A hundred draws of one gene find every gene there is to draw: all but the one the outgroup lacks.
        self.assertEqual({row["genes"] for row in drawn if row["gene_count"] == "1"},
                         {f"{gene}.aln" for gene in GENES if gene != "group_12"})
        # Nine genes are all of them, so every such replicate is the same 991 bp.
        self.assertEqual({row["alignment_bp"] for row in drawn if row["gene_count"] == "9"},
                         {str(WHOLE - GENES["group_12"])})
        self.assertEqual({row["sampled_from"] for row in drawn}, {"9"})
        self.assertIn("Skipping 1 gene(s) that are all gaps in at least one genome; sampling from 9.", out)
        # The whole core genome is the alignment as it is, with that gene.
        self.assertEqual(self.table(MANIFEST)[-1], {"file": "full_core_genome", "gene_count": "10", "trial": "",
                                                    "alignment_bp": "1023", "genes": "all", "sampled_from": "10"})

    def test_every_subset_holds_as_many_different_genes_as_its_gene_number_and_states_their_length(self):
        code, _, err = self.run_steps(7, 7, gene_counts=[2, 5, 8], replicates=25, seed=7)
        self.assertIsNone(code, err)
        drawn = [row for row in self.table(MANIFEST) if row["file"] != "full_core_genome"]
        self.assertEqual([row["file"] for row in drawn],
                         [f"sim_species_g{genes}_t{trial}" for genes in (2, 5, 8) for trial in range(1, 26)])
        for row in drawn:
            genes = [gene[:-len(".aln")] for gene in row["genes"].split(";")]
            self.assertEqual(len(set(genes)), int(row["gene_count"]), row)
            self.assertEqual(int(row["alignment_bp"]), sum(GENES[gene] for gene in genes), row)
        # The replicates of a gene number are draws of their own, not one draw repeated.
        self.assertGreater(len({row["genes"] for row in drawn if row["gene_count"] == "2"}), 10)

    def test_a_gene_number_above_the_genes_there_are_is_left_out(self):
        with fake_ecosim() as ecosim:
            code, out, err = self.run_steps(7, 8, gene_counts=[3, 20])
        self.assertIsNone(code, err)
        self.assertIn("Skipping g=20: only 9 core genes available.", out)
        self.assertEqual([row["file"] for row in self.table(MANIFEST)],
                         [f"sim_species_g3_t{trial}" for trial in range(1, 5)] + ["full_core_genome"])
        self.assertEqual([row["level"] for row in self.stored()], ["3"] * 4 + ["all"] * 4)
        self.assertEqual(len(ecosim.runs), 4 + 4 + 1)

    def test_each_gene_runs_every_gene_once_at_its_own_length_at_the_one_gene_level(self):
        with fake_ecosim() as ecosim:
            code, _, err = self.run_steps(7, 8, gene_counts=[1, 3], replicates=2, each_gene=True)
        self.assertIsNone(code, err)
        every_gene = sorted(gene for gene in GENES if gene != "group_12")
        one_gene = [row for row in self.table(MANIFEST) if row["gene_count"] == "1"]
        self.assertEqual([(row["file"], row["genes"], int(row["alignment_bp"])) for row in one_gene],
                         [(f"sim_species_g1_t{trial}", f"{gene}.aln", GENES[gene])
                          for trial, gene in enumerate(every_gene, start=1)])
        self.assertEqual(ecosim.runs[:9], [("fit", f"sim_species_g1_t{trial}_project.xml", GENES[gene])
                                           for trial, gene in enumerate(every_gene, start=1)])
        # Then the two draws of three genes, the two runs of the whole core genome and the intervals.
        self.assertEqual([(mode, length) for mode, _, length in ecosim.runs[11:]],
                         [("fit", WHOLE), ("fit", WHOLE), ("intervals", WHOLE)])
        self.assertEqual(len(ecosim.runs), 9 + 2 + 2 + 1)

    def test_step_7_removes_the_result_and_the_replicates_of_the_draws_before(self):
        self.run_to(stop=9)
        code, _, err = self.run_steps(7, 7, gene_counts=[3], replicates=2)
        self.assertIsNone(code, err)
        for name in (FULL_CORE_XML, STORE, COUNTS_TABLE):
            self.assertFalse((self.out / name).exists(), name)
        self.assertEqual([row["file"] for row in self.table(MANIFEST)],
                         ["sim_species_g3_t1", "sim_species_g3_t2", "full_core_genome"])

    def test_step_7_removes_all_that_describes_the_ecotypes_of_the_run_before(self):
        # Once its draws are written, the result in the folder is that of other draws, and so are the summary,
        # the tables and the figures that were made of it. Left there, they would pass at step 9 for the
        # results of a step 8 that has not run yet.
        for tree in ({}, {"shared_tree": False}):  # on the one tree, and with a tree per replicate
            with self.subTest(**tree):
                describes, stays = self.finished_run_with_its_analyses()
                before = {path: path.read_bytes() for path in stays}
                with mock.patch.object(pipeline, "make_trees_batch", side_effect=PerReplicateTreesTest.build_trees), \
                        mock.patch.object(pipeline, "reroot_tree_by_first_fasta",
                                          side_effect=PerReplicateTreesTest.reroot):
                    code, out, err = self.run_steps(7, 7, **tree)
                self.assertIsNone(code, out + err)
                self.assertEqual([str(path.relative_to(self.out)) for path in describes if path.exists()], [])
                self.assertFalse((self.out / "ecotype_plots").exists())
                self.assertEqual({path: path.read_bytes() for path in stays if path.exists()}, before)
                self.assertEqual(len(self.table(MANIFEST)), 13)  # and the new draws are listed

    def test_a_step_7_that_fails_leaves_the_results_of_the_draws_before(self):
        self.run_to(stop=9)
        before = {name: (self.out / name).read_bytes() for name in (FULL_CORE_XML, STORE, COUNTS_TABLE, MANIFEST)}
        self.header.write_text(header().replace("1..64", "1..60"))  # the genes no longer tile the alignment
        try:
            failed = self.run_steps(7, 7)[0] == 1
        except ValueError:
            failed = True
        self.assertTrue(failed)
        self.assertEqual({name: (self.out / name).read_bytes() for name in before if (self.out / name).exists()},
                         before)

    NOTHING_TO_DRAW = ("Error: there is nothing for the rarefaction to run: every gene number asked for (20, 50) is "
                       "above the 9 core genes that can be drawn from, and the whole core genome is left out "
                       "(--no-full-core). Lower --gene-counts or drop --no-full-core.\n")

    def draw_nothing(self, **options):
        """A start at step 7 that asks for 20 and 50 genes, of the nine there are to draw from, and not for the
        whole core genome: it ends in the error above, at step 7. Returns what it printed."""
        done = []
        with fake_ecosim() as ecosim:
            code, out, err = self.run_steps(7, 9, gene_counts=[20, 50, 20], full_core=False, step_done=noting(done),
                                            **options)
        self.assertEqual(code, 1, out + err)
        self.assertEqual(err, self.NOTHING_TO_DRAW)
        self.assertEqual((ecosim.prepared, done), ([], []))  # the run did not go on to step 8
        return out

    def test_a_step_7_that_can_draw_nothing_stops_with_an_error_and_leaves_the_run_before_as_it_was(self):
        # The inputs of the run before, kept on request, and its results: step 7 clears both to make room for
        # its draws, and here it has none.
        self.finished_run(keep=DEFAULT_KEEP | {"rarefaction"})
        before = self.files()
        self.assertIn(str((self.inputs / NAMES_FASTA).relative_to(self.base)), before)
        for tree in ({}, {"shared_tree": False}):  # on the one tree, and with a tree per replicate
            with self.subTest(**tree), mock.patch.object(pipeline, "make_trees_batch") as tree_builder:
                out = self.draw_nothing(**tree)
                self.assertIn("Skipping g=20: only 9 core genes available.", out)
                self.assertIn("Skipping g=50: only 9 core genes available.", out)
                tree_builder.assert_not_called()
                self.assert_untouched(before)

    def test_a_step_7_that_can_draw_nothing_leaves_what_an_interrupted_step_8_goes_on_from(self):
        self.cut_short()
        before = self.files()
        self.assertIn(str(self.checkpoint.relative_to(self.base)), before)
        self.draw_nothing()
        self.assert_untouched(before)
        # So a rerun at step 8 still goes on from the fourteen replicates that were done.
        with fake_ecosim(InTurn({10: [3]})) as ecosim:
            code, out, err = self.run_steps(8, 8)
        self.assertIsNone(code, out + err)
        self.assertIn("Going on from an interrupted run: 14 replicate(s) are already done.\n", out)
        self.assertEqual(ecosim.runs, fits(REPLICATES[14:]) + [("intervals", "full_core_genome_t1_results.xml", WHOLE)])

    def fails_at_step_7(self):
        """True if a start at step 7 ends in an error: exit status 1, or the exception of a draw that failed."""
        with fake_ecosim() as ecosim:
            try:
                failed = self.run_steps(7, 8)[0] == 1
            except (OSError, ValueError):
                failed = True
        self.assertEqual(ecosim.prepared, [])
        return failed

    def test_a_step_7_without_the_gene_coordinates_leaves_what_an_interrupted_step_8_goes_on_from(self):
        self.cut_short()
        self.header.unlink()
        before = self.files()
        with fake_ecosim() as ecosim:
            code, out, _ = self.run_steps(7, 8)
        self.assertEqual(code, 1)
        self.assertIn(f" Error: no core_alignment_header.embl next to '{self.alignment}'.\n", out)
        self.assertEqual(ecosim.prepared, [])
        self.assert_untouched(before)

    def test_a_step_7_whose_gene_coordinates_do_not_fit_leaves_what_an_interrupted_step_8_goes_on_from(self):
        # As for the results above: step 7 makes room for its draws only once they are settled.
        self.cut_short()
        self.header.write_text(header().replace("1..64", "1..60"))  # the genes no longer tile the alignment
        before = self.files()
        self.assertTrue(self.fails_at_step_7())
        self.assert_untouched(before)

    def test_gene_coordinates_that_are_gone_by_the_time_step_7_reads_them_leave_it_too(self):
        # The run looks for them when it starts. Step 7 reads them, after the tree steps of a run that began
        # earlier, and those can take hours.
        self.cut_short()
        before = self.files()
        with mock.patch.object(pipeline, "find_gene_header", return_value=str(self.header.with_name("gone.embl"))):
            self.assertTrue(self.fails_at_step_7())
        self.assert_untouched(before)

    def test_the_run_record_is_told_of_steps_7_and_8_once_each_is_done(self):
        done = []
        self.run_to(step_done=noting(done))
        self.assertEqual(done, [7, 8])

    def test_step_8_tells_the_run_record_which_tree_the_replicates_were_run_on(self):
        # Its options do not say: a start at step 8 with neither tree option takes the mode it finds the folder
        # in, and without --rarefaction-fit the fit of the replicates an interrupted run left (else each).
        told = []
        self.run_to(stop=7)
        with fake_ecosim(InTurn(ANSWERS)):
            code, out, err = self.run_steps(8, 8, step_done=lambda step, **settled: told.append((step, settled)))
        self.assertIsNone(code, out + err)
        self.assertEqual(told, [(8, {"shared_tree": True, "rarefaction_fit": "each"})])


class Step8Test(RarefactionFolder):
    def test_every_subset_is_fitted_once_at_its_length_and_the_whole_core_genome_as_often_as_a_gene_number(self):
        ecosim, _ = self.run_to()
        self.assertEqual(ecosim.runs, fits(REPLICATES) + [("intervals", f"{CHOSEN}_results.xml", WHOLE)])

    def test_ecosim_reads_the_one_rooted_tree_and_the_names_of_the_genomes_once(self):
        ecosim, _ = self.run_to()
        self.assertEqual(ecosim.prepared, [(self.inputs / NAMES_FASTA, self.rooted)])

    def test_the_log_says_how_far_the_replicates_are_and_what_every_gene_number_gave(self):
        _, out = self.run_to()
        self.assertIn("16 EcoSim replicates on the full core-genome tree (each fitted anew and demarcated; no "
                      "confidence intervals), 1 at a time:\n", out)
        said = [(int(done), int(total)) for done, total in re.findall(r"  (\d+) of (\d+) replicates done\n", out)]
        self.assertEqual({total for _, total in said}, {16})
        self.assertEqual([done for done, _ in said], sorted({done for done, _ in said}))
        self.assertEqual(said[-1], (16, 16))
        # In the order they are run: the fewest genes first.
        levels = ["  1 gene: 4 replicates, ecotypes 8 x3, 4 x1; mode 8\n",
                  "  3 genes: 4 replicates, ecotypes 4 x2, 2 x1, 3 x1; mode 4\n",
                  "  7 genes: 4 replicates, ecotypes 3 x3, 2 x1; mode 3\n",
                  "  whole core genome (10 genes): 4 replicates, ecotypes 3 x3, 2 x1; mode 3\n"]
        places = [out.find(line) for line in levels]
        self.assertNotIn(-1, places, out)
        self.assertEqual(places, sorted(places))

    def test_the_species_demarcation_is_a_modal_run_of_the_whole_core_genome_saved_with_its_intervals(self):
        _, out = self.run_to()
        self.assertIn("The species' demarcation: full_core_genome_t4, picked at random (seed 42) among the "
                      "replicates of the largest gene number that gave its modal number of ecotypes, 3 (3 of 4 "
                      "replicates). Saved with its confidence intervals as full_core_genome_results.xml.\n", out)
        result = parse_ecosim_xml(self.out / FULL_CORE_XML)
        self.assertEqual([ecotype["members"] for ecotype in result["ecotypes"]], clades(3))
        self.assertEqual(result["npop_ci"], ("1", "9"))
        self.assertEqual((result["npop"], result["likelihood"], result["criterion"], result["outgroup"]),
                         ("3", "0.0150", "1.50x", "outgroup"))
        # It is a run of the whole alignment on the one tree.
        self.assertIn(f'length="{WHOLE}"', (self.out / FULL_CORE_XML).read_text())
        self.assertEqual(result["tree"], TREE.strip())

    def test_of_two_numbers_of_ecotypes_that_tie_the_smaller_one_is_the_modal_one(self):
        _, out = self.run_to(answers={**STEADY, 10: [3, 2, 3, 2]})
        self.assertIn("  whole core genome (10 genes): 4 replicates, ecotypes 2 x2, 3 x2; mode 2\n", out)
        # The second and the fourth run gave 2 ecotypes, and seed 42 picks the first of the two.
        self.assertIn("The species' demarcation: full_core_genome_t2, picked at random (seed 42) among the "
                      "replicates of the largest gene number that gave its modal number of ecotypes, 2 (2 of 4 "
                      "replicates).", out)
        self.assertEqual(self.chosen(), ["full_core_genome_t2"])
        result = parse_ecosim_xml(self.out / FULL_CORE_XML)
        self.assertEqual([ecotype["members"] for ecotype in result["ecotypes"]], clades(2))

    def test_the_store_holds_every_replicate_with_its_ecotypes_and_marks_the_chosen_one(self):
        self.run_to()
        self.assertEqual(read_store(self.out / STORE), stored_rows(COUNTS, CHOSEN))

    def test_step_8_leaves_the_species_result_and_the_store_and_no_file_of_a_replicate(self):
        self.run_to()
        self.assertEqual(self.names_in(self.out), sorted([FULL_CORE_XML, STORE, MANIFEST]))

    def test_the_inputs_and_ecosims_work_files_are_removed_and_the_rooted_tree_stays(self):
        self.run_to()
        self.assertFalse(self.inputs.exists())
        self.assertEqual(self.rooted.read_text(), TREE)

    def test_inputs_that_are_kept_are_left_without_ecosims_work_files(self):
        self.run_to(keep=DEFAULT_KEEP | {"rarefaction"})
        self.assertEqual(self.names_in(self.inputs), [NAMES_FASTA])

    def test_a_rooted_tree_that_is_not_kept_is_removed_after_step_8(self):
        self.run_to(keep=DEFAULT_KEEP - {"rerooted_tree"})
        self.assertFalse(self.rooted.exists())
        self.assertTrue((self.out / FULL_CORE_XML).exists())

    def test_rarefaction_fit_once_fits_the_whole_core_genome_once_and_reruns_only_the_demarcation(self):
        ecosim, out = self.run_to(answers=STEADY, rarefaction_fit="once")
        rest = DRAWN + REPLICATES[13:]
        self.assertEqual(ecosim.runs,
                         [("fit", "full_core_genome_t1_project.xml", WHOLE)]
                         + [("demarcation", f"{file}_project.xml", length) for file, _, _, _, length in rest]
                         + [("intervals", "full_core_genome_t1_results.xml", WHOLE)])
        self.assertIn("16 EcoSim replicates on the full core-genome tree (one fit; each replicate reruns the "
                      "demarcation), 1 at a time:\n", out)
        self.assertIn("One fit for every replicate (full_core_genome_t1): npop 3, omega 0.5, sigma 0.25 at "
                      "1,023 bp.\n", out)
        rows = self.stored()
        self.assertEqual([(row["file"], row["ecotype_count"], row["fit"]) for row in rows],
                         [(replicate[0], count, "once") for replicate, count in zip(REPLICATES, STEADY_COUNTS)])
        for row in rows:
            # The one fit's rates count substitutions over the replicate's own length.
            self.assertEqual(row["npop"], "3", row["file"])
            self.assertAlmostEqual(float(row["omega"]) * row["alignment_bp"], 0.5 * WHOLE, msg=row["file"])
            self.assertAlmostEqual(float(row["sigma"]) * row["alignment_bp"], 0.25 * WHOLE, msg=row["file"])
        self.assertEqual(self.chosen(), ["full_core_genome_t1"])  # seed 42's pick of four that agree

    def test_fit_once_without_the_whole_core_genome_fits_the_first_replicate_of_the_most_genes(self):
        ecosim, _ = self.run_to(answers=STEADY, rarefaction_fit="once", full_core=False)
        self.assertEqual(ecosim.runs,
                         [("fit", "sim_species_g7_t1_project.xml", 971)]
                         + [("demarcation", f"{file}_project.xml", length) for file, _, _, _, length in DRAWN
                            if file != "sim_species_g7_t1"]
                         + [("intervals", "sim_species_g7_t1_results.xml", 971)])
        self.assertEqual([row["ecotype_count"] for row in self.stored()], STEADY_COUNTS[:12])

    def test_without_the_whole_core_genome_the_species_result_is_a_modal_replicate_of_the_most_genes(self):
        ecosim, out = self.run_to(full_core=False)
        self.assertNotIn("full_core_genome", [row["file"] for row in self.table(MANIFEST)])
        # Three of the four 7-gene replicates give 3 ecotypes, and seed 42 picks the last of them.
        self.assertEqual(ecosim.runs, fits(DRAWN) + [("intervals", "sim_species_g7_t4_results.xml", 862)])
        self.assertIn("The species' demarcation: sim_species_g7_t4, picked at random (seed 42) among the "
                      "replicates of the largest gene number that gave its modal number of ecotypes, 3 (3 of 4 "
                      "replicates). Saved with its confidence intervals as sim_species_g7_t4_results.xml.\n", out)
        self.assertEqual(self.names_in(self.out), sorted(["sim_species_g7_t4_results.xml", STORE, MANIFEST]))
        self.assertEqual(read_store(self.out / STORE), stored_rows(COUNTS, "sim_species_g7_t4", DRAWN))
        result = parse_ecosim_xml(self.out / "sim_species_g7_t4_results.xml")
        self.assertEqual([ecotype["members"] for ecotype in result["ecotypes"]], clades(3))
        self.assertEqual(result["npop_ci"], ("1", "9"))

    def test_several_replicates_at_a_time_are_stored_in_the_order_of_the_plan(self):
        by_genes = {1: 8, 3: 4, 7: 2, 10: 3}
        with fake_ecosim(lambda length, names: clades(by_genes[genes_of(length)])) as ecosim:
            code, out, err = self.run_steps(7, 8, threads=3)
        self.assertIsNone(code, err)
        self.assertIn("confidence intervals), 3 at a time:\n", out)
        self.assertCountEqual(ecosim.runs[:-1], fits(REPLICATES))
        self.assertEqual(ecosim.runs[-1], ("intervals", "full_core_genome_t1_results.xml", WHOLE))
        self.assertEqual(read_store(self.out / STORE), stored_rows(STEADY_COUNTS, "full_core_genome_t1"))

    def test_a_folder_with_an_alignment_per_replicate_is_run_on_the_one_tree_at_the_listed_lengths(self):
        self.run_steps(7, 7)
        # As a step 7 from before the rarefaction ran on lengths alone left the folder, and as a step 7 for a
        # tree per replicate still does: no list of names, an alignment per replicate.
        (self.inputs / NAMES_FASTA).unlink()
        for file, length in [(file, length) for file, _, _, _, length in DRAWN] + [("full_core_genome", WHOLE)]:
            (self.inputs / f"{file}.fasta").write_text("".join(f">{name}\n{'A' * length}\n" for name in GENOMES))
        with fake_ecosim(InTurn(ANSWERS)) as ecosim:
            code, out, err = self.run_steps(8, 8, keep=DEFAULT_KEEP | {"rarefaction"})
        self.assertIsNone(code, err)
        self.assertIn("The rarefaction inputs in this folder are a FASTA per replicate.", out)
        self.assertEqual(ecosim.prepared, [(self.inputs / NAMES_FASTA, self.rooted)])
        self.assertEqual((self.inputs / NAMES_FASTA).read_text(), "".join(f">{name}\nA\n" for name in GENOMES))
        self.assertEqual(ecosim.runs, fits(REPLICATES) + [("intervals", f"{CHOSEN}_results.xml", WHOLE)])
        self.assertEqual(read_store(self.out / STORE), stored_rows(COUNTS, CHOSEN))


class Step8RerunTest(RarefactionFolder):
    """Replicates without a result, and the rerun that goes on from the ones that have one."""

    # EcoSim fails on every run of the whole core genome, which the species' demarcation is chosen from.
    WHOLE_CORE_FAILS = {**STEADY, 10: [None]}

    def test_a_replicate_that_fails_is_run_again_and_counts_once_it_gives_a_result(self):
        ecosim, _ = self.run_to(answers={**STEADY, 3: [None, None, 4]})
        self.assertEqual(ecosim.runs[4:8], [("fit", "sim_species_g3_t1_project.xml", 21)] * 3
                         + [("fit", "sim_species_g3_t2_project.xml", 896)])
        self.assertEqual(len(ecosim.runs), 16 + 2 + 1)
        self.assertEqual(read_store(self.out / STORE), stored_rows(STEADY_COUNTS, "full_core_genome_t1"))

    def test_a_replicate_that_fails_every_try_is_stored_without_a_count_and_the_step_goes_on(self):
        with fake_ecosim(InTurn({**STEADY, 1: [8, None, None, None, 8]})) as ecosim:
            code, out, err = self.run_steps(7, 8)
        self.assertIsNone(code, out + err)
        self.assertEqual(err, "Warning: 1 of 16 replicates gave no result in 3 tries each. The numbers of ecotypes "
                              "are those of the others.\n")
        self.assertEqual(ecosim.runs[:5], [("fit", "sim_species_g1_t1_project.xml", 512)]
                         + [("fit", "sim_species_g1_t2_project.xml", 8)] * 3
                         + [("fit", "sim_species_g1_t3_project.xml", 256)])
        self.assertIn("  1 gene: 3 replicates, ecotypes 8 x3; mode 8; 1 without a result\n", out)
        counts = [8, None, 8, 8] + STEADY_COUNTS[4:]
        self.assertEqual(read_store(self.out / STORE), stored_rows(counts, "full_core_genome_t1"))
        self.assertEqual(self.names_in(self.out), sorted([FULL_CORE_XML, STORE, MANIFEST]))
        self.assertFalse(self.inputs.exists())

    def test_without_a_result_for_the_most_genes_the_step_stops_and_keeps_what_a_rerun_needs(self):
        done = []
        with fake_ecosim(InTurn(self.WHOLE_CORE_FAILS)) as ecosim:
            # Nothing is kept on request: the inputs and the tree stay because the rerun reads them.
            code, out, err = self.run_steps(7, 8, keep=set(), step_done=noting(done))
        self.assertEqual(code, 1)
        self.assertIn("  whole core genome (10 genes): no replicate of 4 gave a result\n", out)
        # An error line on stderr, like the two other stops of step 8, and after what EcoSim said of the
        # replicates that failed. It does not send the user to a rerun that would end the same way.
        self.assertEqual(err, NO_RESULT_FOR_THE_MOST_GENES)
        self.assertNotIn("EcoSim gave no result for the largest gene number", out)
        self.assertIn("    full_core_genome_t1 gave no result", out)
        self.assertNotIn("keeping inputs for a rerun", out + err)
        # Each run of the whole core genome was tried three times, and no result was there to give intervals.
        self.assertEqual(ecosim.runs, fits(DRAWN) + [run for run in fits(REPLICATES[12:]) for _ in range(3)])
        self.assertEqual((self.inputs / NAMES_FASTA).read_text(), "".join(f">{name}\nA\n" for name in GENOMES))
        self.assertEqual(self.rooted.read_text(), TREE)
        self.assertEqual(self.names_in(self.out), [MANIFEST])
        # What a rerun goes on from: the twelve replicates that have a result.
        self.assertEqual([(row["file"], row["ecotype_count"]) for row in read_store(self.checkpoint)],
                         list(zip([replicate[0] for replicate in REPLICATES], STEADY_COUNTS[:12] + [None] * 4)))
        self.assertEqual(done, [7])  # step 8 has not done its work

    def test_a_step_8_without_a_result_leaves_no_result_of_the_run_before(self):
        keep = DEFAULT_KEEP | {"rarefaction"}
        self.run_to(stop=9, keep=keep)
        with fake_ecosim(InTurn(self.WHOLE_CORE_FAILS)):
            code, _, _ = self.run_steps(8, 9, keep=keep)
        self.assertEqual(code, 1)
        for name in (FULL_CORE_XML, STORE, COUNTS_TABLE, "rarefaction_comparison.csv",
                     "rarefaction_by_gene_count.csv", "ecotype_support.csv", BOOTSTRAP_TABLE):
            self.assertFalse((self.out / name).exists(), name)
        self.assertEqual(list(self.out.glob("*.xml")), [])

    def test_a_step_8_without_a_result_leaves_no_table_of_the_species_result_of_the_run_before(self):
        # Step 9 makes these three from the species' result. Left in the folder, they are the ecotypes of a
        # result that is gone, and the summary among them tells a start at step 9 that the run has finished.
        keep = DEFAULT_KEEP | {"rarefaction"}
        for why, ecosim in (("no result for the whole core genome", FakeEcoSimSteps(InTurn(self.WHOLE_CORE_FAILS))),
                            ("a tree that EcoSim cannot read", UnreadableTree())):
            with self.subTest(why):
                self.finished_run(keep=keep)
                self.assertEqual(self.table("ecotype_tree_support.csv"),
                                 [{"ecotype": "1", "size": "4", "is_clade": "True", "sh_support": "0.950"},
                                  {"ecotype": "2", "size": "2", "is_clade": "True", "sh_support": "0.730"},
                                  {"ecotype": "3", "size": "2", "is_clade": "True", "sh_support": "0.640"}])
                with mock.patch.object(rarefaction_counts, "EcoSimSteps", return_value=ecosim):
                    code, _, _ = self.run_steps(8, 8, keep=keep)
                self.assertEqual(code, 1)
                self.assertEqual([name for name in RESULT_TABLES if (self.out / name).exists()], [])
                # So step 9 does not go on from here as in a folder whose run has finished.
                code, _, err = self.run_steps(9, 10, keep=keep)
                self.assertEqual(code, 1)
                self.assertIn("step 8 has not finished. Run it with --start-step 8.\n", err)

    def test_step_8_removes_the_result_of_the_run_before_and_its_tables_before_it_runs_a_replicate(self):
        # Not once it has a result to put in their place: a step 8 that is cut short has none.
        keep = DEFAULT_KEEP | {"rarefaction"}
        self.finished_run(keep=keep)
        with fake_ecosim(until(0, InTurn(STEADY))) as ecosim, self.assertRaises(CutShort):
            self.run_steps(8, 8, keep=keep)
        self.assertEqual(len(ecosim.prepared), 1)  # it was cut short in the first replicate
        self.assertEqual([name for name in (*RESULT_TABLES, FULL_CORE_XML, STORE, COUNTS_TABLE)
                          if (self.out / name).exists()], [])

    def test_step_8_removes_all_that_was_made_of_the_ecotypes_of_the_run_before_too(self):
        # The tables of --niche, --ani and --gene-content name the ecotypes of the result that step 8 replaces,
        # and the figures show them. (The tables of --ani and --gene-content were left, and read as this run's.)
        describes, stays = self.finished_run_with_its_analyses()
        before = {path: path.read_bytes() for path in stays}
        with fake_ecosim(until(0, InTurn(STEADY))), self.assertRaises(CutShort):
            self.run_steps(8, 8, keep=DEFAULT_KEEP | {"rarefaction"})
        self.assertEqual([str(path.relative_to(self.out)) for path in describes if path.exists()], [])
        self.assertFalse((self.out / "ecotype_plots").exists())
        # What is no table of the species' ecotypes stays as it was.
        self.assertEqual({path: path.read_bytes() for path in stays if path.exists()}, before)

    def test_a_rerun_at_step_8_runs_only_the_replicates_that_have_no_result(self):
        with fake_ecosim(InTurn(self.WHOLE_CORE_FAILS)):
            self.assertEqual(self.run_steps(7, 8)[0], 1)
        # Only the whole core genome has an answer now: a run of any other gene number would be an error.
        with fake_ecosim(InTurn({10: ANSWERS[10]})) as ecosim:
            code, out, err = self.run_steps(8, 9)
        self.assertIsNone(code, out + err)
        self.assertEqual(err, "")
        self.assertIn("Going on from an interrupted run: 12 replicate(s) are already done.\n", out)
        self.assertEqual(ecosim.runs, fits(REPLICATES[12:]) + [("intervals", f"{CHOSEN}_results.xml", WHOLE)])
        counts = STEADY_COUNTS[:12] + ANSWERS[10]
        self.assertEqual(read_store(self.out / STORE), stored_rows(counts, CHOSEN))
        self.assertEqual(self.table(COUNTS_TABLE), [counted(row) for row in stored_rows(counts, CHOSEN)])
        # The rerun ended well, so its inputs go, and with them what it would otherwise go on from again.
        self.assertFalse(self.inputs.exists())

    def test_a_rerun_after_a_run_that_was_cut_short_goes_on_where_that_one_stopped(self):
        # Cut short in the third run of the whole core genome.
        with fake_ecosim(until(14, InTurn(STEADY))), self.assertRaises(CutShort):
            self.run_steps(7, 8)
        self.assertEqual([(row["file"], row["ecotype_count"]) for row in read_store(self.checkpoint)],
                         [(replicate[0], count) for replicate, count in zip(REPLICATES[:14], STEADY_COUNTS)])
        with fake_ecosim(InTurn({10: [3]})) as ecosim:
            code, out, err = self.run_steps(8, 8)
        self.assertIsNone(code, out + err)
        self.assertIn("Going on from an interrupted run: 14 replicate(s) are already done.\n", out)
        # The species' result may be a run of the whole core genome from before the cut: seed 42 picks the first.
        self.assertEqual(ecosim.runs, fits(REPLICATES[14:]) + [("intervals", "full_core_genome_t1_results.xml", WHOLE)])
        self.assertEqual(read_store(self.out / STORE), stored_rows(STEADY_COUNTS, "full_core_genome_t1"))
        self.assertEqual([ecotype["members"] for ecotype in parse_ecosim_xml(self.out / FULL_CORE_XML)["ecotypes"]],
                         clades(3))

    def test_a_rerun_whose_ecosim_cannot_start_a_helper_program_chooses_nothing_from_the_replicates_before(self):
        # Cut short in the third run of the whole core genome; the rerun is on a machine, or with a tools
        # folder, whose helper programs do not start. The two runs of the whole core genome that the first
        # start finished are not taken for the whole of the largest gene number.
        with fake_ecosim(until(14, InTurn(STEADY))), self.assertRaises(CutShort):
            self.run_steps(7, 8)
        before = self.files()

        class NoHelper(FakeEcoSimSteps):
            def run(self, mode, project, output, threads=1, timeout=None):
                self.runs.append((mode, Path(project).name, 0))
                return False, "Running hillclimbing...\nProgram /tools/bin/hillclimb is not executable or was not found!\n"

        ecosim = NoHelper()
        with mock.patch.object(rarefaction_counts, "EcoSimSteps", return_value=ecosim):
            code, out, err = self.run_steps(8, 8)
        self.assertEqual(code, 1)
        self.assertEqual(err, "Error: step 8 did not run every replicate (EcoSim could not start one of its helper "
                              "programs, as said above), so no demarcation is chosen for the species. The inputs "
                              "and the replicates that did finish are kept: --start-step 8 goes on from them once "
                              "the helper programs start, and runs every replicate again if they were built anew.\n")
        self.assertIn("EcoSim could not start one of its helper programs, so no replicate can give a result", out)
        self.assertIn("      Program /tools/bin/hillclimb is not executable or was not found!\n", out)
        self.assertEqual(ecosim.runs, [("fit", "full_core_genome_t3_project.xml", 0)])  # one try, and no intervals
        self.assert_untouched(before)  # no result, no table; the replicates of the first start as they were
        with fake_ecosim(InTurn({10: [3]})) as ecosim:
            code, out, err = self.run_steps(8, 8)
        self.assertIsNone(code, out + err)
        self.assertIn("Going on from an interrupted run: 14 replicate(s) are already done.\n", out)
        self.assertEqual(read_store(self.out / STORE), stored_rows(STEADY_COUNTS, "full_core_genome_t1"))

    def test_a_first_start_whose_ecosim_cannot_start_a_helper_program_stops_as_without_a_result(self):
        class NoHelper(FakeEcoSimSteps):
            def run(self, mode, project, output, threads=1, timeout=None):
                self.runs.append((mode, Path(project).name, 0))
                return False, "Running hillclimbing...\nProgram /tools/bin/hillclimb is not executable or was not found!\n"

        ecosim = NoHelper()
        with mock.patch.object(rarefaction_counts, "EcoSimSteps", return_value=ecosim):
            code, out, err = self.run_steps(7, 8)
        self.assertEqual((code, err), (1, NO_RESULT_FOR_THE_MOST_GENES))
        self.assertEqual(len(ecosim.runs), 1)  # the first replicate, once
        self.assertIn("EcoSim could not start one of its helper programs, so no replicate can give a result", out)
        self.assertEqual(self.names_in(self.out), [MANIFEST])

    def test_a_rerun_that_does_not_repeat_the_fit_once_goes_on_with_it(self):
        self.cut_short(rarefaction_fit="once")
        kept = read_store(self.checkpoint)
        self.assertEqual({row["fit"] for row in kept}, {"once"})
        with fake_ecosim(InTurn(STEADY)):
            code, out, err = self.run_steps(8, 8)
        self.assertIsNone(code, out + err)
        self.assertIn("The replicates an interrupted run left here were run with --rarefaction-fit once: this start "
                      "goes on that way (--rarefaction-fit each runs every replicate anew).\n", out)
        self.assertIn(f"Going on from an interrupted run: {len(kept)} replicate(s) are already done.\n", out)
        self.assertEqual({row["fit"] for row in read_store(self.out / STORE)}, {"once"})
        # Given, the other way runs every replicate anew; and where nothing was left, a start fits each.
        self.cut_short(rarefaction_fit="once")
        with fake_ecosim(InTurn(STEADY)):
            code, out, err = self.run_steps(8, 8, rarefaction_fit="each")
        self.assertIn("None of them is used: every replicate is run.", out)
        self.assertEqual({row["fit"] for row in read_store(self.out / STORE)}, {"each"})

    def test_step_8_again_after_one_that_ended_well_runs_every_replicate_anew(self):
        keep = DEFAULT_KEEP | {"rarefaction"}
        self.run_to(keep=keep)
        # The first run's work files are gone, so nothing of it passes for a run that was interrupted.
        with fake_ecosim(InTurn(STEADY)) as ecosim:
            code, out, err = self.run_steps(8, 8, keep=keep)
        self.assertIsNone(code, out + err)
        self.assertNotIn("Going on from an interrupted run", out)
        self.assertEqual(ecosim.runs, fits(REPLICATES) + [("intervals", "full_core_genome_t1_results.xml", WHOLE)])
        self.assertEqual(read_store(self.out / STORE), stored_rows(STEADY_COUNTS, "full_core_genome_t1"))

    def test_a_rerun_with_the_other_fit_keeps_no_replicate_of_the_run_before(self):
        with fake_ecosim(InTurn(self.WHOLE_CORE_FAILS)):
            self.assertEqual(self.run_steps(7, 8)[0], 1)
        with fake_ecosim(InTurn(STEADY)) as ecosim:
            code, out, err = self.run_steps(8, 8, rarefaction_fit="once")
        self.assertIsNone(code, out + err)
        # Each replicate of the run before was fitted for itself: none of them is a demarcation with the one fit.
        self.assertEqual([mode for mode, _, _ in ecosim.runs], ["fit"] + ["demarcation"] * 15 + ["intervals"])
        self.assertEqual([(row["ecotype_count"], row["fit"]) for row in self.stored()],
                         [(count, "once") for count in STEADY_COUNTS])
        self.assertNotIn("Going on from an interrupted run", out)  # twelve were done, and none of them is kept

    def rerun(self, answers=STEADY, **options):
        """A start at step 8 that ends well. Returns (the stand-in EcoSim, what the run printed)."""
        with fake_ecosim(InTurn(answers)) as ecosim:
            code, out, err = self.run_steps(8, 8, **options)
        self.assertIsNone(code, out + err)
        return ecosim, out

    def test_a_rerun_with_one_fit_goes_on_from_the_fit_and_the_demarcations_that_were_done(self):
        # Cut short in the second 3-gene replicate. By then the whole core genome was fitted, once, and the four
        # 1-gene replicates and one 3-gene replicate were demarcated with that fit: six replicates in all.
        self.cut_short(6, rarefaction_fit="once")
        self.assertEqual([row["file"] for row in read_store(self.checkpoint)],
                         [replicate[0] for replicate in DRAWN[:5]] + ["full_core_genome_t1"])
        ecosim, out = self.rerun(rarefaction_fit="once")
        self.assertIn("Going on from an interrupted run: 6 replicate(s) are already done.\n", out)
        self.assertIn("One fit for every replicate (full_core_genome_t1): npop 3, omega 0.5, sigma 0.25 at "
                      "1,023 bp.\n", out)
        # The fit is the one of the run before: no replicate is fitted now.
        self.assertEqual(ecosim.runs,
                         [("demarcation", f"{file}_project.xml", length)
                          for file, _, _, _, length in DRAWN[5:] + REPLICATES[13:]]
                         + [("intervals", "full_core_genome_t1_results.xml", WHOLE)])
        self.assertEqual([(row["file"], row["ecotype_count"], row["fit"]) for row in self.stored()],
                         [(replicate[0], count, "once") for replicate, count in zip(REPLICATES, STEADY_COUNTS)])
        said = [(int(done), int(total)) for done, total in re.findall(r"(\d+) of (\d+) replicates done", out)]
        self.assertEqual((said[0], said[-1]), ((7, 16), (16, 16)), out)

    def test_a_rerun_with_one_fit_keeps_no_replicate_that_was_fitted_for_itself(self):
        # Cut short in the third run of the whole core genome. The first of those runs, whose fit a run with
        # one fit hands to every replicate, has a result; but it was fitted as one replicate among the others,
        # and each of the twelve gene subsets was demarcated with a fit of its own.
        self.cut_short()
        self.assertIn("full_core_genome_t1", [row["file"] for row in read_store(self.checkpoint)])
        ecosim, out = self.rerun(rarefaction_fit="once")
        self.assertNotIn("Going on from an interrupted run", out)  # fourteen were done, and none of them is kept
        self.assertEqual(ecosim.runs,
                         [("fit", "full_core_genome_t1_project.xml", WHOLE)]
                         + [("demarcation", f"{file}_project.xml", length)
                            for file, _, _, _, length in DRAWN + REPLICATES[13:]]
                         + [("intervals", "full_core_genome_t1_results.xml", WHOLE)])
        self.assertEqual([(row["ecotype_count"], row["fit"]) for row in self.stored()],
                         [(count, "once") for count in STEADY_COUNTS])

    def test_a_rerun_that_fits_each_replicate_keeps_none_that_was_demarcated_with_the_one_fit(self):
        self.cut_short(6, rarefaction_fit="once")
        ecosim, out = self.rerun(rarefaction_fit="each")
        self.assertNotIn("Going on from an interrupted run", out)  # six were done, and none of them is kept
        self.assertEqual(ecosim.runs, fits(REPLICATES) + [("intervals", "full_core_genome_t1_results.xml", WHOLE)])
        self.assertEqual(read_store(self.out / STORE), stored_rows(STEADY_COUNTS, "full_core_genome_t1"))

    def test_a_run_of_the_whole_core_genome_whose_result_file_is_gone_is_not_among_those_already_done(self):
        # The species' result is the file of the replicate that is chosen, so a run of the whole core genome
        # counts as done only with its file. Fourteen replicates had a result when the run was cut short.
        self.cut_short()
        (self.inputs / "ecosim_runs" / "results" / "full_core_genome_t1_results.xml").unlink()
        ecosim, out = self.rerun()
        self.assertIn("Going on from an interrupted run: 13 replicate(s) are already done.\n", out)
        self.assertEqual(ecosim.runs, fits([REPLICATES[12], REPLICATES[14], REPLICATES[15]])
                         + [("intervals", "full_core_genome_t1_results.xml", WHOLE)])
        self.assertEqual(read_store(self.out / STORE), stored_rows(STEADY_COUNTS, "full_core_genome_t1"))

    def test_a_replicate_that_was_run_at_another_length_is_not_among_those_already_done(self):
        # A run goes on only from replicates that were made from its own list of gene subsets (the tests
        # below), so a length that differs is that of a replicate which is not the list's: here the first one
        # left by the run before is a column longer than the list states.
        self.cut_short()
        left = read_store(self.checkpoint)
        self.assertEqual((left[0]["file"], left[0]["alignment_bp"]), ("sim_species_g1_t1", 512))
        left[0]["alignment_bp"] = 513
        write_store(self.checkpoint, left)
        ecosim, out = self.rerun()
        self.assertIn("Going on from an interrupted run: 13 replicate(s) are already done.\n", out)
        self.assertEqual(ecosim.runs, fits([REPLICATES[0], REPLICATES[14], REPLICATES[15]])
                         + [("intervals", "full_core_genome_t1_results.xml", WHOLE)])
        self.assertEqual(read_store(self.out / STORE), stored_rows(STEADY_COUNTS, "full_core_genome_t1"))

    NONE_IS_USED = ("An interrupted run left replicates here that were made from another tree, other gene subsets or "
                    "another EcoSim than this run's, or with the other --rarefaction-fit. None of them is used: every "
                    "replicate is run.\n")

    def assert_a_rerun_runs_every_replicate_again(self, replicates=REPLICATES):
        """Asserts that a start at step 8 fits every replicate, whatever the run before left, and says why."""
        ecosim, out = self.rerun()
        self.assertIn(self.NONE_IS_USED, out)
        self.assertNotIn("Going on from an interrupted run", out)
        self.assertEqual(ecosim.runs, fits(replicates) + [("intervals", "full_core_genome_t1_results.xml", WHOLE)])
        self.assertEqual(read_store(self.out / STORE), stored_rows(STEADY_COUNTS, "full_core_genome_t1", replicates))

    def test_a_rerun_on_another_tree_uses_no_replicate_of_the_run_before_and_says_why(self):
        # Steps 5 and 6 have built the tree again in between: the same genomes, other branch lengths. The
        # fourteen replicates that the run before finished are that tree's, and would be counted beside this one's.
        self.cut_short()
        another = TREE.replace("0.05", "0.06")
        self.rooted.write_text(another)
        self.assert_a_rerun_runs_every_replicate_again()
        self.assertEqual(parse_ecosim_xml(self.out / FULL_CORE_XML)["tree"], another.strip())

    def test_nor_with_another_list_of_gene_subsets(self):
        self.cut_short()
        # The first replicate is another gene: recA, 2 bp, where it was dnaK, 512 bp.
        manifest = (self.out / MANIFEST).read_bytes()
        drawn, changed = b"sim_species_g1_t1,1,1,512,dnaK.aln,9", b"sim_species_g1_t1,1,1,2,recA.aln,9"
        self.assertEqual(manifest.count(drawn), 1)
        (self.out / MANIFEST).write_bytes(manifest.replace(drawn, changed))
        self.assert_a_rerun_runs_every_replicate_again([("sim_species_g1_t1", "1", 1, 1, 2), *REPLICATES[1:]])

    def test_nor_with_another_list_of_the_genomes(self):
        # The same genomes in another order, as another alignment has them. (Other genomes than the tree's are
        # refused when the run starts.)
        self.cut_short()
        (self.inputs / NAMES_FASTA).write_text("".join(f">{name}\nA\n" for name in ["outgroup", *reversed(INGROUP)]))
        self.assert_a_rerun_runs_every_replicate_again()

    def test_nor_with_another_build_of_ecosim(self):
        self.cut_short()
        self.jar.write_text("another build")
        self.assert_a_rerun_runs_every_replicate_again()

    def test_nor_without_the_note_of_what_they_were_made_from(self):
        self.cut_short()
        (self.inputs / "ecosim_runs" / MADE_FROM).unlink()
        self.assert_a_rerun_runs_every_replicate_again()


class Step8TroubleTest(RarefactionFolder):
    """An EcoSim that cannot be started, cannot read its input or cannot give the intervals, and other starts
    of step 8 that are out of the ordinary."""

    def unstartable(self):
        return mock.patch.object(rarefaction_counts, "EcoSimSteps",
                                 side_effect=EcoSimStepsError("javac, the Java compiler, was not found"))

    def test_an_ecosim_that_cannot_be_started_stops_the_step_and_keeps_its_inputs(self):
        self.run_steps(7, 7)
        done = []
        with self.unstartable():
            code, _, err = self.run_steps(8, 9, keep=set(), step_done=noting(done))
        self.assertEqual(code, 1)
        self.assertEqual(err, "Error: EcoSim could not be started: javac, the Java compiler, was not found\n"
                              "The inputs are kept for a rerun with --start-step 8.\n")
        self.assertEqual((self.inputs / NAMES_FASTA).read_text(), "".join(f">{name}\nA\n" for name in GENOMES))
        self.assertEqual(self.rooted.read_text(), TREE)
        self.assertEqual(self.names_in(self.out), [MANIFEST])
        self.assertEqual(done, [])
        # The rerun that the message names finds all it needs.
        with fake_ecosim(InTurn(ANSWERS)) as ecosim:
            code, out, err = self.run_steps(8, 8)
        self.assertIsNone(code, out + err)
        self.assertEqual(ecosim.runs, fits(REPLICATES) + [("intervals", f"{CHOSEN}_results.xml", WHOLE)])

    def test_a_run_from_step_7_whose_step_8_cannot_start_ecosim_leaves_no_summary_of_the_run_before(self):
        # The start at step 8 below removes nothing, because the results in the folder may be its own draws'.
        # Here step 7 has drawn anew, so they are not, and it has removed them with their summary: a start at
        # step 9 does not take the folder for that of a run that has finished.
        keep = DEFAULT_KEEP | {"rarefaction"}
        self.finished_run(keep=keep)
        with self.unstartable():
            code, _, err = self.run_steps(7, 9, keep=keep)
        self.assertEqual(code, 1)
        self.assertIn("Error: EcoSim could not be started: javac, the Java compiler, was not found\n", err)
        self.assertEqual(self.names_in(self.out), sorted([MANIFEST, "full_core_tree_support.nwk"]))
        code, out, err = self.run_steps(9, 10, keep=keep)
        self.assertEqual(code, 1, out)
        self.assertIn("step 8 has not finished. Run it with --start-step 8.\n", err)
        self.assertNotIn("completed successfully", out)

    def test_a_missing_ecosim_jar_stops_step_8_before_anything_of_the_run_before_is_removed(self):
        keep = DEFAULT_KEEP | {"rarefaction"}
        self.run_to(stop=9, keep=keep)
        before = self.names_in(self.out)
        self.jar.unlink()
        with fake_ecosim() as ecosim:
            code, out, _ = self.run_steps(8, 9, keep=keep)
        self.assertEqual(code, 1)
        self.assertIn("EcoSim jar not found.", out)
        self.assertEqual((ecosim.prepared, ecosim.runs), ([], []))
        self.assertEqual(self.names_in(self.out), before)
        self.assertEqual(self.names_in(self.inputs), [NAMES_FASTA])

    def test_an_ecosim_that_cannot_be_started_removes_nothing_of_the_run_before(self):
        # As with the jar: a step 8 that cannot run EcoSim at all puts nothing in the place of the results
        # that are there. EcoSim's program is built before anything is removed (pipeline.main looks for the
        # Java compiler beforehand, but not in a run that starts at step 8 without a tree option).
        keep = DEFAULT_KEEP | {"rarefaction"}
        self.run_to(stop=9, keep=keep)
        before = self.names_in(self.out)
        with self.unstartable():
            code, _, _ = self.run_steps(8, 9, keep=keep)
        self.assertEqual(code, 1)
        self.assertEqual(self.names_in(self.out), before)

    def test_a_tree_ecosim_cannot_read_stops_the_step_with_the_end_of_what_ecosim_said(self):
        ecosim = UnreadableTree()
        with mock.patch.object(rarefaction_counts, "EcoSimSteps", return_value=ecosim):
            code, out, _ = self.run_steps(7, 9, keep=set())
        self.assertEqual(code, 1)
        self.assertIn("EcoSim could not read the tree and the genome names:\n"
                      + "".join(f"EcoSim's line {number}\n" for number in range(3, 11)), out)
        self.assertNotIn("EcoSim's line 2\n", out)
        self.assertEqual(ecosim.prepared, [(self.inputs / NAMES_FASTA, self.rooted)])
        self.assertEqual(ecosim.runs, [])
        self.assertTrue((self.inputs / NAMES_FASTA).exists())
        self.assertEqual(self.rooted.read_text(), TREE)
        self.assertEqual(self.names_in(self.out), [MANIFEST])

    NO_REPLICATE_WAS_RUN = ("Error: no replicate was run. The inputs are kept; --start-step 8 runs the step again once "
                            "what EcoSim could not read is put right (the rooted tree is step 6's).\n")

    def test_a_step_8_that_runs_no_replicate_ends_in_an_error_and_keeps_what_its_rerun_reads(self):
        done = []
        with mock.patch.object(rarefaction_counts, "EcoSimSteps", return_value=UnreadableTree()):
            # Nothing is kept on request: the inputs and the tree stay because the rerun reads them.
            code, out, err = self.run_steps(7, 9, keep=set(), step_done=noting(done))
        self.assertEqual(code, 1)
        self.assertEqual(err, self.NO_REPLICATE_WAS_RUN)
        # Not the stop of a run whose replicates ran and gave nothing for the largest gene number.
        self.assertNotIn("EcoSim gave no result for the largest gene number", out)
        self.assertEqual(done, [7])  # step 8 has not done its work
        self.assertEqual((self.inputs / NAMES_FASTA).read_text(), "".join(f">{name}\nA\n" for name in GENOMES))
        self.assertEqual(self.rooted.read_text(), TREE)
        self.assertEqual(self.names_in(self.out), [MANIFEST])
        # The rerun that the message names reads the same files, and runs every replicate.
        with fake_ecosim(InTurn(ANSWERS)) as ecosim:
            code, out, err = self.run_steps(8, 8)
        self.assertIsNone(code, out + err)
        self.assertNotIn("Going on from an interrupted run", out)
        self.assertEqual(ecosim.runs, fits(REPLICATES) + [("intervals", f"{CHOSEN}_results.xml", WHOLE)])

    def test_a_rooted_tree_that_cannot_be_read_is_left_for_ecosim_to_refuse(self):
        # The start of the run compares the genomes of the tree with those the inputs were set up for. Of a
        # tree that was cut off as it was written it can read neither, and step 8 goes on to say so.
        self.run_steps(7, 7)
        self.rooted.write_text(TREE[:40])
        with mock.patch.object(rarefaction_counts, "EcoSimSteps", return_value=UnreadableTree()):
            code, out, err = self.run_steps(8, 8)
        self.assertEqual(code, 1)
        self.assertIn("EcoSim could not read the tree and the genome names:\n", out)
        self.assertEqual(err, self.NO_REPLICATE_WAS_RUN)

    def without_intervals(self, stop, **options):
        """Steps 7 to stop with an EcoSim whose confidence intervals fail."""
        class NoIntervals(FakeEcoSimSteps):
            def run(self, mode, project, output, threads=1, timeout=None):
                if mode == "intervals":
                    return False, "EcoSim failed"
                return super().run(mode, project, output, threads, timeout)

        with mock.patch.object(rarefaction_counts, "EcoSimSteps", return_value=NoIntervals(InTurn(ANSWERS))):
            code, out, err = self.run_steps(7, stop, **options)
        self.assertIsNone(code, out + err)
        return out, err

    def test_the_chosen_result_is_saved_as_it_is_when_its_intervals_cannot_be_computed(self):
        out, err = self.without_intervals(stop=9)
        self.assertIn("Warning: EcoSim's confidence intervals could not be computed for the chosen result, which "
                      "is saved without them. Its ecotypes are not affected.", out + err)
        result = parse_ecosim_xml(self.out / FULL_CORE_XML)
        self.assertEqual([ecotype["members"] for ecotype in result["ecotypes"]], clades(3))
        self.assertEqual((result["npop"], result["npop_ci"]), ("3", (None, None)))
        self.assertEqual(read_store(self.out / STORE), stored_rows(COUNTS, CHOSEN))
        summary = self.table("ecotype_summary.csv")
        self.assertEqual([(row["file"], row["ecotype_count"], row["npop_ci_lower"], row["npop_ci_upper"])
                          for row in summary], [(FULL_CORE_XML, "3", "", "")])

    # The line that names the species' demarcation, up to where it says how the result was saved.
    DEMARCATION = ("The species' demarcation: full_core_genome_t4, picked at random (seed 42) among the replicates of "
                   "the largest gene number that gave its modal number of ecotypes, 3 (3 of 4 replicates). ")

    def test_a_result_saved_without_its_intervals_is_not_said_to_be_saved_with_them(self):
        out, err = self.without_intervals(stop=8)
        self.assertIn("The species' demarcation: full_core_genome_t4, picked at random (seed 42)", out)
        self.assertNotIn("Saved with its confidence intervals", out + err)
        self.assertIn(self.DEMARCATION + "Saved as full_core_genome_results.xml.\n", out)

    def test_nor_is_one_that_keeps_the_name_of_the_chosen_replicate(self):
        out, _ = self.without_intervals(stop=8, full_core=False)
        self.assertIn("(3 of 4 replicates). Saved as sim_species_g7_t4_results.xml.\n", out)

    def with_intervals_for(self, *given):
        """What steps 7 and 8 print with an EcoSim whose interval step ends well and gives an interval for these
        of npop, omega and sigma and for no other: EcoSim leaves out of its result an interval that it cannot
        narrow."""
        class Gives(FakeEcoSimSteps):
            def run(self, mode, project, output, threads=1, timeout=None):
                done = super().run(mode, project, output, threads, timeout)
                if mode == "intervals":  # the stand-in gives npop's alone
                    text = Path(output).read_text()
                    npop = re.search(r" *<npopCI>.*?</npopCI>\n", text, flags=re.S).group(0)
                    Path(output).write_text(text.replace(npop, "".join(npop.replace("npopCI", f"{name}CI")
                                                                       for name in given)))
                return done

        with mock.patch.object(rarefaction_counts, "EcoSimSteps", return_value=Gives(InTurn(ANSWERS))):
            code, out, err = self.run_steps(7, 8)
        self.assertIsNone(code, out + err)
        self.assertEqual(err, "")
        return out

    def test_a_result_for_which_ecosim_gave_no_interval_is_said_to_be_saved_and_no_more(self):
        # The interval step ended well, and the file it saved holds none of the three.
        out = self.with_intervals_for()
        self.assertIn("EcoSim gave no confidence interval for npop, omega, sigma; the result is saved without.\n", out)
        self.assertIn(self.DEMARCATION + "Saved as full_core_genome_results.xml.\n", out)
        result = parse_ecosim_xml(self.out / FULL_CORE_XML)
        self.assertEqual([result[f"{name}_ci"] for name in ("npop", "omega", "sigma")], [(None, None)] * 3)
        self.assertEqual([ecotype["members"] for ecotype in result["ecotypes"]], clades(3))

    def test_a_result_with_any_one_interval_is_said_to_be_saved_with_its_intervals(self):
        for name in ("npop", "omega", "sigma"):
            with self.subTest(name):
                out = self.with_intervals_for(name)
                self.assertIn(self.DEMARCATION + "Saved with its confidence intervals as "
                              "full_core_genome_results.xml.\n", out)
                self.assertEqual(parse_ecosim_xml(self.out / FULL_CORE_XML)[f"{name}_ci"], ("1", "9"))

    def test_fit_once_without_a_fit_runs_no_replicate_and_stops(self):
        with fake_ecosim(InTurn({10: [None]})) as ecosim:
            code, out, err = self.run_steps(7, 8, rarefaction_fit="once")
        self.assertEqual((code, err), (1, NO_RESULT_FOR_THE_MOST_GENES))
        self.assertEqual(ecosim.runs, [("fit", "full_core_genome_t1_project.xml", WHOLE)] * 3)
        # With what EcoSim said of the fit: the stand-in's one line.
        self.assertTrue(out.endswith("The fit of full_core_genome_t1 failed, and with --rarefaction-fit once every "
                                     "replicate uses it: no replicate was run. The last lines EcoSim printed:\n"
                                     "      EcoSim failed\n"), out)
        self.assertTrue((self.inputs / NAMES_FASTA).exists())
        self.assertEqual(self.names_in(self.out), [MANIFEST])

    def test_fit_once_with_a_fit_that_cannot_be_used_saves_no_result_and_its_rerun_fits_again(self):
        # EcoSim saves a result and demarcates from it even when its hill climb ends on a likelihood that is no
        # number. With one fit for every replicate that fit would be handed to each of them, and the one
        # demarcation made from it would stand as the species' result.
        done = []
        with fake_ecosim(InTurn(STEADY), likelihood="NaN") as ecosim:
            # Nothing is kept on request: the inputs and the tree stay because the rerun reads them.
            code, out, err = self.run_steps(7, 8, keep=set(), rarefaction_fit="once", step_done=noting(done))
        self.assertEqual((code, err), (1, NO_RESULT_FOR_THE_MOST_GENES))
        self.assertEqual(ecosim.runs, [("fit", "full_core_genome_t1_project.xml", WHOLE)])  # EcoSim did not fail
        self.assertTrue(out.endswith("The fit of full_core_genome_t1 failed, and with --rarefaction-fit once every "
                                     "replicate uses it: no replicate was run.\n"), out)
        self.assertEqual(self.names_in(self.out), [MANIFEST])  # no result, and no replicate that passes for one
        self.assertEqual((self.inputs / NAMES_FASTA).read_text(), "".join(f">{name}\nA\n" for name in GENOMES))
        self.assertEqual(self.rooted.read_text(), TREE)
        self.assertEqual(done, [7])
        # The replicate that was fitted is not taken for done by the rerun: it has a number of ecotypes, but
        # no fit to hand on.
        with fake_ecosim(InTurn(STEADY)) as ecosim:
            code, out, err = self.run_steps(8, 8, rarefaction_fit="once")
        self.assertIsNone(code, out + err)
        self.assertNotIn("Going on from an interrupted run", out)
        self.assertEqual(ecosim.runs,
                         [("fit", "full_core_genome_t1_project.xml", WHOLE)]
                         + [("demarcation", f"{file}_project.xml", length)
                            for file, _, _, _, length in DRAWN + REPLICATES[13:]]
                         + [("intervals", "full_core_genome_t1_results.xml", WHOLE)])
        self.assertEqual([(row["ecotype_count"], row["fit"]) for row in self.stored()],
                         [(count, "once") for count in STEADY_COUNTS])

    def test_step_8_without_the_list_of_gene_subsets_is_refused_before_anything_is_removed(self):
        keep = DEFAULT_KEEP | {"rarefaction"}
        self.run_to(stop=9, keep=keep)
        (self.out / MANIFEST).unlink()
        before = self.names_in(self.out)
        with fake_ecosim() as ecosim:
            code, _, err = self.run_steps(8, 9, keep=keep)
        self.assertEqual(code, 1)
        self.assertIn("Error: cannot start at step 8:", err)
        self.assertIn(MANIFEST, err)
        self.assertEqual((ecosim.prepared, ecosim.runs), ([], []))
        self.assertEqual(self.names_in(self.out), before)

    def test_step_8_with_inputs_set_up_for_other_genomes_is_refused_before_anything_is_removed(self):
        keep = DEFAULT_KEEP | {"rarefaction"}
        self.finished_run(keep=keep)
        # Steps 4 to 6 run again on another sample of genomes, g9 where g8 was: the sorted alignment and the
        # trees are that sample's, and the inputs that step 7 set up, kept on request, are still the earlier one's.
        self.sorted_fasta.write_text(alignment().replace(">g8\n", ">g9\n"))
        for tree in (self.unrooted, self.rooted):
            tree.write_text(TREE.replace("g8:", "g9:"))
        before = self.files()
        with fake_ecosim() as ecosim:
            code, _, err = self.run_steps(8, 9, keep=keep)
        self.assertEqual(code, 1)
        self.assertEqual(err, f"Error: cannot start at step 8: the rarefaction inputs in {self.inputs} were set up "
                              f"for other genomes than the rooted tree {self.rooted} holds (was the tree built again "
                              "on another set of genomes?). Start at step 7, which sets the rarefaction up for this "
                              "tree.\n")
        self.assertEqual((ecosim.prepared, ecosim.runs), ([], []))
        self.assert_untouched(before)
        # The start that the message names lists the genomes of the alignment that the tree was built from.
        with fake_ecosim() as ecosim:
            code, out, err = self.run_steps(7, 8, keep=keep)
        self.assertIsNone(code, out + err)
        names = ["outgroup", *INGROUP[:7], "g9"]
        self.assertEqual((self.inputs / NAMES_FASTA).read_text(), "".join(f">{name}\nA\n" for name in names))
        self.assertEqual(ecosim.prepared, [(self.inputs / NAMES_FASTA, self.rooted)])
        # The stand-in's two ecotypes, the first genome of the tree and the others: g9 is among them.
        self.assertEqual({tuple(map(tuple, row["ecotypes"])) for row in self.stored()}, {(("g1",), tuple(names[2:]))})

    def test_a_step_8_that_does_not_get_to_run_ecosim_leaves_every_file_of_the_run_before_as_it_was(self):
        # The result of the run before, its stored replicates and step 9's tables of them, and its inputs, kept
        # on request. A start that is refused has nothing to put in their place, so it removes none of them.
        keep = DEFAULT_KEEP | {"rarefaction"}
        self.finished_run(keep=keep)
        finished = self.files()

        def as_it_was():
            for name, held in finished.items():
                (self.base / name).parent.mkdir(parents=True, exist_ok=True)
                (self.base / name).write_bytes(held)
            self.jar.write_text("")

        # Why the start is refused, what was done to the folder for that, the start's options and what it says.
        refusals = (
            ("the EcoSim jar is gone", self.jar.unlink, {}, "EcoSim jar not found."),
            ("EcoSim cannot be started", None, {}, "Error: EcoSim could not be started: "),
            ("the list of gene subsets is gone", (self.out / MANIFEST).unlink, {},
             "the list of the rarefaction's gene subsets, is missing."),
            ("the inputs are gone", lambda: shutil.rmtree(self.inputs), {}, "there are no rarefaction inputs in "),
            ("the rooted tree is gone", self.rooted.unlink, {}, "is missing. Start at step 6 or earlier."),
            ("the rooted tree holds other genomes", lambda: self.rooted.write_text(TREE.replace("g8:", "g9:")), {},
             "were set up for other genomes than the rooted tree "),
            ("a tree per replicate is asked for and there is none", None, {"shared_tree": False},
             "Error: no per-draw rarefaction trees found."),
            ("one fit is asked for with a tree per replicate", None, {"shared_tree": False, "rarefaction_fit": "once"},
             "Error: --rarefaction-fit once reruns the demarcation with one fit on one tree, and this run gives "
             "every replicate a tree of its own."))
        for why, spoil, options, said in refusals:
            with self.subTest(why):
                as_it_was()
                if spoil:
                    spoil()
                before = self.files()
                cannot_start = self.unstartable() if why == "EcoSim cannot be started" else contextlib.nullcontext()
                with fake_ecosim() as ecosim, cannot_start:
                    code, out, err = self.run_steps(8, 9, keep=keep, **options)
                self.assertEqual(code, 1, out + err)
                self.assertIn(said, out + err)
                self.assertEqual((ecosim.prepared, ecosim.runs), ([], []))
                self.assert_untouched(before)

    def test_a_rerun_at_step_8_runs_the_whole_core_genome_as_often_as_step_7_drew_subsets(self):
        # The number of replicates is set when step 7 draws them. A rerun at step 8 that is given another
        # number (or none, which is the default of 100) has the same replicates as the run it goes on from.
        # The first run: one 7-gene replicate fails every try, and the run is cut short in the fourth run of
        # the whole core genome. The rerun asks for two of those runs and still has four.
        first = InTurn({**STEADY, 7: [None, None, None, 2]})
        with fake_ecosim(until(17, first)), self.assertRaises(CutShort):
            self.run_steps(7, 8)
        with fake_ecosim(InTurn({7: [2], 10: [3]})) as ecosim:
            code, out, err = self.run_steps(8, 8, replicates=2)
        self.assertIsNone(code, out + err)
        self.assertIn("The whole core genome is run 4 times, as often as step 7 drew gene subsets for a gene "
                      "number (not 2: the number of replicates is set when step 7 draws them).\n", out)
        self.assertIn("Going on from an interrupted run: 14 replicate(s) are already done.\n", out)
        self.assertEqual(ecosim.runs, [("fit", "sim_species_g7_t1_project.xml", 971),
                                       ("fit", "full_core_genome_t4_project.xml", WHOLE),
                                       ("intervals", "full_core_genome_t1_results.xml", WHOLE)])
        self.assertEqual(read_store(self.out / STORE), stored_rows(STEADY_COUNTS, "full_core_genome_t1"))
        said = [(int(done), int(total)) for done, total in re.findall(r"(\d+) of (\d+) replicates done", out)]
        self.assertEqual(said[-1:], [(16, 16)], out)
        self.assertTrue(all(done <= total for done, total in said), said)

    def test_a_run_that_is_not_cut_short_says_nothing_of_how_often_the_whole_core_genome_is_run(self):
        _, out = self.run_to()
        self.assertNotIn("The whole core genome is run", out)

    def test_runs_of_the_whole_core_genome_that_a_rerun_does_not_plan_are_not_counted_as_done(self):
        # No gene number is drawn here (20 is above the nine genes that every genome has), so the whole core
        # genome is run as often as each run is told. The first run is cut short in the fourth of four; the
        # rerun has two, both done, and the third is no part of it.
        with fake_ecosim(until(3, InTurn({10: [3]}))), self.assertRaises(CutShort):
            self.run_steps(7, 8, gene_counts=[20])
        self.assertEqual([row["file"] for row in read_store(self.checkpoint)],
                         [f"full_core_genome_t{trial}" for trial in (1, 2, 3)])
        with fake_ecosim(InTurn({10: [3]})) as ecosim:
            code, out, err = self.run_steps(8, 8, replicates=2)
        self.assertIsNone(code, out + err)
        self.assertIn("Going on from an interrupted run: 2 replicate(s) are already done.\n", out)
        self.assertEqual([mode for mode, _, _ in ecosim.runs], ["intervals"])
        self.assertEqual([row["file"] for row in self.stored()], ["full_core_genome_t1", "full_core_genome_t2"])
        said = [(int(done), int(total)) for done, total in re.findall(r"(\d+) of (\d+) replicates done", out)]
        self.assertTrue(all(done <= total for done, total in said), said)
        self.assertIn("  whole core genome (10 genes): 2 replicates, ecotypes 3 x2; mode 3\n", out)


class SeedTest(RarefactionFolder):
    def drawn_and_chosen(self, seed):
        """(the list of the gene subsets, the replicate chosen for the species) of steps 7 and 8 with this seed."""
        with fake_ecosim(InTurn(ANSWERS)):
            code, out, err = self.run_steps(7, 8, seed=seed)
        self.assertIsNone(code, out + err)
        self.assertIn(f"picked at random (seed {seed})", out)
        return (self.out / MANIFEST).read_text(), self.chosen()

    def test_the_same_seed_draws_the_same_subsets_and_picks_the_same_replicate(self):
        first = self.drawn_and_chosen(7)
        self.assertEqual(self.drawn_and_chosen(7), first)

    def test_another_seed_draws_other_subsets(self):
        drawn = {seed: self.drawn_and_chosen(seed)[0] for seed in (42, 7, 1)}
        self.assertEqual(len(set(drawn.values())), 3)
        # Not the same subsets in another order either: the lengths that EcoSim is given differ.
        lengths = {seed: sorted(line.split(",")[3] for line in text.splitlines()[1:]) for seed, text in drawn.items()}
        self.assertNotEqual(lengths[42], lengths[7])
        self.assertNotEqual(lengths[42], lengths[1])

    def test_the_seed_picks_the_species_demarcation_among_the_runs_that_gave_the_modal_number(self):
        # Runs 1, 3 and 4 of the whole core genome give the modal 3 ecotypes. Run 2 gives 2: no seed picks it.
        for seed, trial in ((42, 4), (7, 3), (1, 1)):
            with self.subTest(seed=seed):
                self.assertEqual(self.drawn_and_chosen(seed)[1], [f"full_core_genome_t{trial}"])
                result = parse_ecosim_xml(self.out / FULL_CORE_XML)
                self.assertEqual([ecotype["members"] for ecotype in result["ecotypes"]], clades(3))


class Step9Test(RarefactionFolder):
    TABLES = ("ecotype_summary.csv", COUNTS_TABLE, "ecotype_membership.csv", "rarefaction_comparison.csv",
              "rarefaction_by_gene_count.csv", "ecotype_support.csv", BOOTSTRAP_TABLE)

    def test_the_counts_table_has_a_row_for_every_replicate_in_the_order_they_were_run(self):
        _, out = self.run_to(stop=9)
        with open(self.out / COUNTS_TABLE, newline="") as handle:
            self.assertEqual(next(csv.reader(handle)), COUNT_COLUMNS)
        self.assertEqual(self.table(COUNTS_TABLE), [counted(row) for row in stored_rows(COUNTS, CHOSEN)])
        self.assertEqual(self.table(COUNTS_TABLE)[2],
                         {"method": "ecosim", "level": "1", "gene_count": "1", "trial": "3",
                          "file": "sim_species_g1_t3", "alignment_bp": "256", "ecotype_count": "4",
                          "criterion": "1.50x", "likelihood": "0.0150", "fit_ok": "True", "npop": "4", "omega": "0.5",
                          "sigma": "0.25", "fit": "each", "chosen": "False"})
        self.assertIn(f"Ecotype numbers of 16 rarefaction replicate(s) saved to {self.out / COUNTS_TABLE}\n", out)

    def test_the_list_of_results_names_one_ecotype_in_the_singular(self):
        _, out = self.run_to(stop=9)
        self.assertIn(f"\n{FULL_CORE_XML}: 3 ecotypes\n", out)
        _, out = self.run_to(stop=9, answers={**STEADY, 10: [1]})
        self.assertIn(f"\n{FULL_CORE_XML}: 1 ecotype\n", out)

    def test_the_ecotype_bootstrap_counts_each_group_in_the_runs_of_the_largest_drawn_gene_number(self):
        # Here 7 genes, the largest drawn (500 where the default gene numbers are drawn). Its four runs gave
        # 2, 3, 3 and 3 ecotypes: g1-g4 in all four, g5-g6 and g7-g8 in three, g5-g8 together in one.
        _, out = self.run_to(stop=9)
        bootstrap = self.out / BOOTSTRAP_TABLE
        self.assertIn(f"Ecotype bootstrap (the 4 runs of 7 genes) saved to {bootstrap}\n", out)
        with open(bootstrap, newline="") as handle:
            lines = list(csv.reader(handle))
        self.assertEqual(lines, [BOOTSTRAP_COLUMNS,  # the species' result's three ecotypes first
                                 ["g1;g2;g3;g4", "4", "4", "4", "1.0000", "7", "True"],
                                 ["g5;g6", "2", "3", "4", "0.7500", "7", "True"],
                                 ["g7;g8", "2", "3", "4", "0.7500", "7", "True"],
                                 ["g5;g6;g7;g8", "4", "1", "4", "0.2500", "7", "False"]])

    def test_without_the_whole_core_genome_the_result_is_left_out_of_its_own_bootstrap(self):
        # The species' result is then one of the runs of the largest gene number (sim_species_g7_t4).
        self.run_to(stop=9, full_core=False)
        with open(self.out / BOOTSTRAP_TABLE, newline="") as handle:
            lines = list(csv.DictReader(handle))
        self.assertEqual({line["runs"] for line in lines}, {"3"})
        self.assertEqual([(line["members"], line["runs_as_ecotype"]) for line in lines],
                         [("g1;g2;g3;g4", "3"), ("g5;g6", "2"), ("g7;g8", "2"), ("g5;g6;g7;g8", "1")])

    def test_step_9_leaves_its_tables_beside_the_one_result_and_the_store(self):
        self.run_to(stop=9)
        self.assertEqual(self.names_in(self.out), sorted([FULL_CORE_XML, STORE, MANIFEST, *self.TABLES]))

    def test_the_counts_table_is_made_even_when_the_ecotype_tables_are_not_kept(self):
        # The rarefaction figure is drawn from it, and that figure is kept with the tree plots.
        self.run_to(stop=9, keep=DEFAULT_KEEP - {"ecotypes"})
        self.assertEqual(self.names_in(self.out),
                         sorted([FULL_CORE_XML, STORE, MANIFEST, COUNTS_TABLE, "ecotype_summary.csv"]))
        self.assertEqual(self.table(COUNTS_TABLE), [counted(row) for row in stored_rows(COUNTS, CHOSEN)])

    def test_the_summary_and_the_membership_are_of_the_species_result(self):
        self.run_to(stop=9)
        self.assertEqual(self.table("ecotype_summary.csv"),
                         [{"file": FULL_CORE_XML, "ecotype_count": "3", "npop": "3", "npop_ci_lower": "1",
                           "npop_ci_upper": "9", "omega": "0.5", "omega_ci_lower": "", "omega_ci_upper": "",
                           "sigma": "0.25", "sigma_ci_lower": "", "sigma_ci_upper": "", "criterion": "1.50x",
                           "likelihood": "0.0150", "fit_ok": "True"}])
        self.assertEqual([(row["file"], row["gene_count"], row["taxon"], row["ecotype"], row["ecotype_size"])
                          for row in self.table("ecotype_membership.csv")],
                         [(FULL_CORE_XML, "full", name, str(number), str(len(members)))
                          for number, members in enumerate(clades(3), start=1) for name in members])

    def test_every_stored_replicate_is_compared_with_the_species_result(self):
        self.run_to(stop=9)
        # The folder holds no result file of a replicate to compare: only the species' own.
        self.assertEqual([path.name for path in self.out.glob("*.xml")], [FULL_CORE_XML])
        self.assertEqual(self.table("rarefaction_comparison.csv"),
                         [{"file": file, "gene_count": str(genes), "trial": str(trial), "ecotype_count": str(count),
                           "full_core_ecotype_count": "3", "difference": str(count - 3),
                           "adjusted_rand_index": AGREEMENT[count][0],
                           "full_core_ecotypes_recovered": AGREEMENT[count][1], "criterion": "1.50x", "fit_ok": "True"}
                          for (file, _, genes, trial, _), count in zip(REPLICATES, COUNTS)])

    def test_the_table_by_gene_number_counts_the_runs_of_the_whole_core_genome_as_its_largest(self):
        self.run_to(stop=9)
        table = self.table("rarefaction_by_gene_count.csv")
        self.assertEqual(list(table[0]), ["gene_count", "replicates", "mean_ecotypes", "median_ecotypes",
                                          "min_ecotypes", "max_ecotypes", "full_core_ecotype_count",
                                          "mean_adjusted_rand_index", "mean_full_core_ecotypes_recovered",
                                          "failed_fits", "modal_ecotypes", "modal_replicates"])
        # 1 gene: 8, 8, 4, 8 ecotypes; 3 genes: 4, 3, 4, 2; 7 genes: 2, 3, 3, 3; the whole ten: 3, 2, 3, 3.
        # The fourth run of the whole core genome is the species' result itself. It is one of the four that
        # are counted, and the two averages of its agreement are of the three other runs: against itself it
        # agrees by definition. Those gave 3, 2 and 3 ecotypes: (1 + 0.6957 + 1) / 3 and (1 + 1/3 + 1) / 3.
        self.assertEqual([tuple(float(value) if column == "median_ecotypes" else value for column, value in row.items())
                          for row in table],
                         [("1", "4", "7.0000", 8.0, "4", "8", "3", "0.1471", "0.1667", "0", "8", "3"),
                          ("3", "4", "3.2500", 3.5, "2", "4", "3", "0.7180", "0.6667", "0", "4", "2"),
                          ("7", "4", "2.7500", 3.0, "2", "3", "3", "0.9239", "0.8333", "0", "3", "3"),
                          ("10", "4", "2.7500", 3.0, "2", "3", "3", "0.8986", "0.7778", "0", "3", "3")])

    def test_each_ecotype_of_the_species_gets_the_share_of_the_replicates_that_hold_it(self):
        self.run_to(stop=9)
        # For the whole core genome the share is of its other runs, the first three: the fourth is the result
        # whose ecotypes these are, and holds each of them. g1-g4 is a clade of all three (3, 2 and 3
        # ecotypes); g5-g6 and g7-g8 are one clade in the run that gave two.
        self.assertEqual(self.table("ecotype_support.csv"),
                         [{"ecotype": "1", "size": "4", "support_g1": "0.0000", "support_g3": "0.5000",
                           "support_g7": "1.0000", "support_all": "1.0000", "members": "g1;g2;g3;g4"},
                          {"ecotype": "2", "size": "2", "support_g1": "0.2500", "support_g3": "0.7500",
                           "support_g7": "0.7500", "support_all": "0.6667", "members": "g5;g6"},
                          {"ecotype": "3", "size": "2", "support_g1": "0.2500", "support_g3": "0.7500",
                           "support_g7": "0.7500", "support_all": "0.6667", "members": "g7;g8"}])
        with open(self.out / "ecotype_support.csv", newline="") as handle:
            self.assertEqual(next(csv.reader(handle)), ["ecotype", "size", "support_g1", "support_g3", "support_g7",
                                                        "support_all", "members"])

    def test_step_9_alone_makes_its_tables_again_from_the_store(self):
        self.run_to(stop=9)
        before = {name: (self.out / name).read_text() for name in self.TABLES}
        for name in self.TABLES:
            (self.out / name).unlink()
        code, _, err = self.run_steps(9, 9)
        self.assertIsNone(code, err)
        self.assertEqual({name: (self.out / name).read_text() for name in self.TABLES}, before)

    def test_a_replicate_without_a_result_is_a_blank_in_the_counts_table_and_no_row_of_the_comparison(self):
        with fake_ecosim(InTurn({**STEADY, 1: [8, None, None, None, 8]})):
            code, out, err = self.run_steps(7, 9)
        self.assertIsNone(code, out + err)
        table = self.table(COUNTS_TABLE)
        self.assertEqual([row["file"] for row in table], [replicate[0] for replicate in REPLICATES])
        self.assertEqual(table[1], {"method": "ecosim", "level": "1", "gene_count": "1", "trial": "2",
                                    "file": "sim_species_g1_t2", "alignment_bp": "8", "ecotype_count": "",
                                    "criterion": "", "likelihood": "", "fit_ok": "", "npop": "", "omega": "",
                                    "sigma": "", "fit": "each", "chosen": "False"})
        self.assertEqual([row["file"] for row in self.table("rarefaction_comparison.csv")],
                         [replicate[0] for replicate in REPLICATES if replicate[0] != "sim_species_g1_t2"])
        one_gene = self.table("rarefaction_by_gene_count.csv")[0]
        self.assertEqual((one_gene["gene_count"], one_gene["replicates"], one_gene["modal_ecotypes"],
                          one_gene["modal_replicates"]), ("1", "3", "8", "3"))

    def test_without_the_whole_core_genome_step_9_counts_the_replicates_and_skips_the_comparison(self):
        _, out = self.run_to(stop=9, full_core=False)
        self.assertEqual(self.table(COUNTS_TABLE),
                         [counted(row) for row in stored_rows(COUNTS, "sim_species_g7_t4", DRAWN)])
        self.assertIn("No full core genome result; skipped the rarefaction vs. full-core comparison.\n", out)
        self.assertEqual(self.names_in(self.out),
                         sorted(["sim_species_g7_t4_results.xml", STORE, MANIFEST, COUNTS_TABLE,
                                 "ecotype_summary.csv", "ecotype_membership.csv", BOOTSTRAP_TABLE]))
        self.assertEqual([(row["file"], row["gene_count"], row["trial"], row["taxon"], row["ecotype"])
                          for row in self.table("ecotype_membership.csv")],
                         [("sim_species_g7_t4_results.xml", "7", "4", name, str(number))
                          for number, members in enumerate(clades(3), start=1) for name in members])


class Step9WithoutTheStoreTest(RarefactionFolder):
    """Step 9 again in a folder whose stored replicates are gone: the counts table that the run made is all
    that is left of them, and there is nothing to make it from again."""

    def step_9_again_without_the_store(self, **options):
        """(the counts table before, what step 9 printed) with the store removed in between."""
        self.run_to(stop=9, **options)
        (self.out / STORE).unlink()
        before = (self.out / COUNTS_TABLE).read_text()
        code, out, err = self.run_steps(9, 9)
        self.assertIsNone(code, out + err)
        return before, out

    def test_step_9_without_the_stored_replicates_leaves_the_counts_table_as_it_is(self):
        before, out = self.step_9_again_without_the_store()
        self.assertEqual((self.out / COUNTS_TABLE).read_text(), before)
        self.assertNotIn("rarefaction replicate(s) saved", out)

    def test_step_9_without_them_leaves_the_counts_table_of_a_run_without_the_whole_core_genome_too(self):
        # Such a run's result keeps the name of the replicate that was chosen. It is the species' result on the
        # one tree, not a replicate of a run that gave every replicate a tree of its own.
        before, _ = self.step_9_again_without_the_store(full_core=False)
        self.assertEqual((self.out / COUNTS_TABLE).read_text(), before)

    LEFT_AS_THEY_ARE = (f"The stored replicates ({STORE}) are no longer in this folder: the rarefaction's tables are "
                        "left as they are.\n")

    def test_step_9_without_them_says_so_and_leaves_every_table_of_the_rarefaction_as_it_is(self):
        # The comparison of every replicate with the species' result, the table by gene number and the share
        # of the replicates that hold each ecotype are made from the stored replicates too. The one result
        # file in the folder is the species' own, and no replicate to make any of them from.
        self.run_to(stop=9)
        (self.out / STORE).unlink()
        before = self.files()
        for name in Step9Test.TABLES:
            self.assertIn(str((self.out / name).relative_to(self.base)), before)
        code, out, err = self.run_steps(9, 9)
        self.assertEqual((code, err), (None, ""))
        self.assertIn(self.LEFT_AS_THEY_ARE, out)
        # Nor is it a run whose comparison found no replicate.
        self.assertNotIn("skipped the rarefaction vs. full-core comparison", out)
        self.assertNotIn("Saved ", out)
        self.assert_untouched(before)

    def test_step_9_without_them_says_so_after_a_run_without_the_whole_core_genome_too(self):
        self.run_to(stop=9, full_core=False)
        (self.out / STORE).unlink()
        before = self.files()
        code, out, err = self.run_steps(9, 9)
        self.assertEqual((code, err), (None, ""))
        self.assertIn(self.LEFT_AS_THEY_ARE, out)
        self.assertNotIn("rarefaction replicate(s) saved", out)
        self.assert_untouched(before)

    def test_a_folder_whose_store_is_there_is_not_told_that_it_is_gone(self):
        self.run_to(stop=9)
        code, out, err = self.run_steps(9, 9)
        self.assertEqual((code, err), (None, ""))
        self.assertNotIn("are no longer in this folder", out)
        self.assertIn(f"Ecotype numbers of 16 rarefaction replicate(s) saved to {self.out / COUNTS_TABLE}\n", out)


class Step9WithoutAResultTest(RarefactionFolder):
    """A start at step 9 in a folder without an EcoSim result. Either step 8 has not finished there, or the run
    has finished and its result files were discarded: then the summary of the result is still in the folder."""

    def not_finished(self):
        return (f"Error: there is no EcoSim result with ecotypes in {self.out}, and no summary of an earlier one: "
                "step 8 has not finished. Run it with --start-step 8.\n")

    def assert_step_9_is_refused(self):
        """Asserts that a start at step 9 ends in the error above, whether it is to stop after step 9 or to go
        on to the plots, and writes and removes nothing."""
        before = self.files()
        for stop in (9, 10):
            with self.subTest(stop=stop):
                code, out, err = self.run_steps(9, stop)
                self.assertEqual(code, 1, out + err)
                self.assertEqual(err, self.not_finished())
                self.assertIn("No ecotypes found or error in parsing.\n", out)
                self.assertNotIn("There is no EcoSim result file", out)  # that is said of a finished run's folder
                self.assertNotIn("completed successfully", out)
                self.assert_untouched(before)

    def test_step_9_after_a_step_8_that_gave_no_result_is_an_error_that_names_step_8(self):
        # Step 8 ran every replicate, and none of the whole core genome gave a result.
        with fake_ecosim(InTurn(Step8RerunTest.WHOLE_CORE_FAILS)):
            code, _, _ = self.run_steps(7, 8)
        self.assertEqual(code, 1)
        self.assertEqual(self.names_in(self.out), [MANIFEST])
        self.assert_step_9_is_refused()

    def test_step_9_after_a_step_8_that_was_cut_short_is_one_too(self):
        self.cut_short()
        self.assert_step_9_is_refused()

    def test_so_is_step_9_after_a_step_8_that_stopped_where_an_earlier_run_had_finished(self):
        # The earlier run's result and its summary are not left to pass for this one's: step 8 removed both
        # before it ran its replicates.
        keep = DEFAULT_KEEP | {"rarefaction"}
        self.finished_run(keep=keep)
        with fake_ecosim(InTurn(Step8RerunTest.WHOLE_CORE_FAILS)):
            code, _, _ = self.run_steps(8, 8, keep=keep)
        self.assertEqual(code, 1)
        self.assert_step_9_is_refused()

    def test_step_9_right_after_step_7_is_one_too(self):
        self.run_steps(7, 7)
        self.assert_step_9_is_refused()

    def test_so_is_step_9_after_a_step_7_that_drew_anew_where_an_earlier_run_had_finished(self):
        # The summary of the earlier run is not left to say that this one has finished: step 7 removed it with
        # the result, once it had drawn. (It left the summary before, and step 9 went on to the end of the run.)
        self.finished_run_with_its_analyses()
        code, out, err = self.run_steps(7, 7)
        self.assertIsNone(code, out + err)
        self.assertEqual(self.names_in(self.out),
                         sorted([MANIFEST, "full_core_tree_support.nwk", "genome_metadata.csv", "clone_groups.csv",
                                 "gmyc_membership.csv", "adaptml_habitats.csv"]))
        self.assert_step_9_is_refused()

    def test_the_rerun_at_step_8_that_the_error_names_gives_step_9_its_result(self):
        self.cut_short()
        code, _, err = self.run_steps(9, 9)
        self.assertEqual((code, err), (1, self.not_finished()))
        with fake_ecosim(InTurn(STEADY)):
            code, out, err = self.run_steps(8, 9)
        self.assertEqual((code, err), (None, ""), out)
        self.assertEqual([(row["file"], row["ecotype_count"]) for row in self.table("ecotype_summary.csv")],
                         [(FULL_CORE_XML, "3")])

    def test_step_9_in_a_finished_folder_whose_result_files_were_discarded_goes_on(self):
        # What --discard ecosim_xml leaves once the run is over: the tables, and neither the result file nor
        # the stored replicates. The summary says that the run has finished, and step 9 has nothing to redo.
        self.finished_run()
        (self.out / FULL_CORE_XML).unlink()
        (self.out / STORE).unlink()
        before = self.files()
        self.assertIn(str((self.out / "ecotype_summary.csv").relative_to(self.base)), before)
        code, out, err = self.run_steps(9, 9)
        self.assertEqual((code, err), (None, ""), out)
        # And says why it has nothing to parse, and what that means for the tables.
        self.assertIn("No ecotypes found or error in parsing.\n"
                      f"There is no EcoSim result file in {self.out} (they were not kept), so the summary and the "
                      "tables of the run that made them are left as they are.\n", out)
        self.assert_untouched(before)
        # As far as the end of the run, too.
        code, out, err = self.run_steps(9, 10)
        self.assertEqual((code, err), (None, ""), out)
        self.assertIn("Pipeline for core_gene_alignment completed successfully!\n", out)
        for name in (*Step9Test.TABLES, "ecotype_tree_support.csv"):
            held = before[str((self.out / name).relative_to(self.base))]
            self.assertEqual((self.out / name).read_bytes(), held, name)


    def test_a_result_file_that_cannot_be_read_is_not_said_to_be_gone(self):
        # The summary is there and so is a result file, cut off as it was written: step 9 can make nothing of
        # it, and says the one line.
        self.finished_run()
        (self.out / FULL_CORE_XML).write_text("<ecosim><hillclimb>")
        (self.out / STORE).unlink()
        code, out, err = self.run_steps(9, 9)
        self.assertEqual((code, err), (None, ""), out)
        self.assertIn("No ecotypes found or error in parsing.\n", out)
        self.assertNotIn("There is no EcoSim result file", out)


class Step8StoppedAfterItsResultTest(RarefactionFolder):
    """A step 8 that was stopped after it had saved the species' result: in MED, in the rarefaction of MED or
    fastbaps, or in its clean-up. The folder holds all that step 9 reads, so a start at step 9 goes on, and is
    told what step 8 had left to do. The run it starts leaves in the folder what the start at step 8 that
    completes step 8 reads."""

    def stopped_in_meds_rarefaction(self):
        """Steps 7 and 8 with MED, interrupted while MED counts its nodes on the gene subsets."""
        with fake_ecosim(InTurn(ANSWERS)), \
                mock.patch.object(pipeline, "med_rarefaction_counts", side_effect=KeyboardInterrupt), \
                self.assertRaises(KeyboardInterrupt):
            self.run_steps(7, 8, med=True)
        self.assertTrue((self.out / FULL_CORE_XML).exists())  # the species' result was saved by then

    def not_finished(self):
        return ("Warning: step 8 did not finish in this folder after it saved the species' result: its work folder "
                f"{self.inputs / 'ecosim_runs'} is still there. What it had left to do (the other methods and their "
                "rarefaction, the clean-up of its inputs, its settings in run_parameters.json) was not done. "
                "--start-step 8 completes it and goes on from the replicates that are done.\n")

    def test_a_start_at_step_9_says_that_step_8_did_not_finish_and_goes_on(self):
        self.stopped_in_meds_rarefaction()
        kept = self.files()
        code, out, err = self.run_steps(9, 9, med=True)
        self.assertEqual((code, err), (None, self.not_finished()), out)
        # Step 9 has made its tables of the result that is there ...
        self.assertEqual(self.table(COUNTS_TABLE), [counted(row) for row in stored_rows(COUNTS, CHOSEN)])
        self.assertEqual([(row["file"], row["ecotype_count"]) for row in self.table("ecotype_summary.csv")],
                         [(FULL_CORE_XML, "3")])
        # ... and has removed nothing: the start at step 8 that the warning names finds what it goes on from.
        after = self.files()
        self.assertEqual(sorted(kept.keys() - after.keys()), [])
        with fake_ecosim(InTurn({})) as ecosim:  # no replicate is run again: any would be an error of the test
            code, out, err = self.run_steps(8, 9, med=True)
        self.assertEqual((code, err), (None, ""), out)
        self.assertIn("Going on from an interrupted run: 16 replicate(s) are already done.\n", out)
        self.assertEqual(ecosim.runs, [("intervals", f"{CHOSEN}_results.xml", WHOLE)])
        self.assertEqual(len(self.stored("med")), 13)
        self.assertFalse((self.inputs / "ecosim_runs").exists())

    def test_the_warning_comes_before_step_9_parses_and_the_run_goes_on_to_its_end(self):
        self.stopped_in_meds_rarefaction()
        code, out, err = self.run_steps(9, 10)
        self.assertEqual((code, err), (None, self.not_finished()), out)
        self.assertIn("Pipeline for core_gene_alignment completed successfully!\n", out)

    # What a run says at its end in place of deleting the folder of the tree steps, while step 8's work folder is
    # there; and what a run that finishes says of that folder otherwise.
    KEPT = ("Kept: pipeline_temp_core_gene_alignment/ (step 8 did not finish in this folder: --start-step 8 "
            "completes it, and with --med or --fastbaps it reads the sorted alignment in that folder)\n")
    CLEANED = "Cleaned up temporary tree directory.\n"

    def test_the_run_that_is_warned_does_not_end_by_deleting_what_the_start_at_step_8_it_names_reads(self):
        # A run that gets to its end deletes pipeline_temp_<alignment>/, and a start at step 8 with MED is
        # refused without the sorted alignment in it. So the run that named that start closed it as it ended,
        # and MED's rarefaction could only be had from step 4, with the tree and every replicate again.
        self.stopped_in_meds_rarefaction()
        kept = self.files()
        code, out, err = self.run_steps(9, 10)
        self.assertEqual((code, err), (None, self.not_finished()), out)
        self.assertIn("Pipeline for core_gene_alignment completed successfully!\n" + self.KEPT, out)
        self.assertNotIn(self.CLEANED, out)
        self.assertEqual(sorted(kept.keys() - self.files().keys()), [])  # the run has removed nothing at all
        with fake_ecosim(InTurn({})) as ecosim:  # no replicate is run again: any would be an error of the test
            code, out, err = self.run_steps(8, 10, med=True)
        self.assertEqual((code, err), (None, ""), out)
        self.assertIn("Going on from an interrupted run: 16 replicate(s) are already done.\n", out)
        self.assertEqual(ecosim.runs, [("intervals", f"{CHOSEN}_results.xml", WHOLE)])
        self.assertEqual(len(self.stored("med")), 13)
        # That run has completed step 8, and it ends as any run that finishes does: the folder goes.
        self.assertIn("Pipeline for core_gene_alignment completed successfully!\n" + self.CLEANED, out)
        self.assertNotIn("Kept: pipeline_temp", out)
        self.assertFalse(self.sorted_fasta.parent.parent.exists())

    def test_so_it_is_after_a_step_8_that_was_stopped_in_the_rarefaction_of_fastbaps(self):
        # The rarefaction of fastbaps cuts the gene subsets out of the same sorted alignment.
        with fake_ecosim(InTurn(ANSWERS)), \
                mock.patch.object(pipeline, "fastbaps_rarefaction", side_effect=KeyboardInterrupt), \
                self.assertRaises(KeyboardInterrupt):
            self.run_steps(7, 8, fastbaps=True)
        code, out, err = self.run_steps(9, 10)
        self.assertEqual((code, err), (None, self.not_finished()), out)
        self.assertIn("Pipeline for core_gene_alignment completed successfully!\n" + self.KEPT, out)

        def five_clusters(fasta, column_ranges, out_dir, outgroup=None):
            return [5] * len(column_ranges)

        with fake_ecosim(InTurn({})), mock.patch.object(pipeline, "fastbaps_rarefaction", side_effect=five_clusters):
            code, out, err = self.run_steps(8, 9, fastbaps=True)
        self.assertEqual((code, err), (None, ""), out)
        self.assertEqual(len(self.stored("fastbaps")), 13)

    def test_a_start_at_step_10_in_that_folder_does_not_end_by_deleting_it_either(self):
        # It parses nothing and is given no warning, and it is a run that gets to its end like the other.
        self.stopped_in_meds_rarefaction()
        self.run_steps(9, 9)
        code, out, err = self.run_steps(10, 10)
        self.assertEqual((code, err), (None, ""), out)
        self.assertIn("Pipeline for core_gene_alignment completed successfully!\n" + self.KEPT, out)
        self.assertNotIn(self.CLEANED, out)
        with fake_ecosim(InTurn({})):
            code, out, err = self.run_steps(8, 9, med=True)
        self.assertEqual((code, err), (None, ""), out)
        self.assertEqual(len(self.stored("med")), 13)

    def test_nor_does_a_run_in_a_folder_whose_result_file_and_stored_replicates_have_been_discarded_since(self):
        # What --discard ecosim_xml removes once a run is over. The work folder is what says that step 8 has
        # still to be completed, and the start at step 8 goes on from the replicates in it.
        self.stopped_in_meds_rarefaction()
        self.run_steps(9, 10)
        (self.out / FULL_CORE_XML).unlink()
        (self.out / STORE).unlink()
        code, out, err = self.run_steps(9, 10)
        self.assertIsNone(code, out + err)
        self.assertIn("Pipeline for core_gene_alignment completed successfully!\n" + self.KEPT, out)
        with fake_ecosim(InTurn({})):
            code, out, err = self.run_steps(8, 9, med=True)
        self.assertEqual((code, err), (None, ""), out)
        self.assertIn("Going on from an interrupted run: 16 replicate(s) are already done.\n", out)
        self.assertEqual(len(self.stored("med")), 13)

    def test_a_folder_of_the_tree_steps_without_the_sorted_alignment_is_removed_as_at_the_end_of_any_run(self):
        # The step 8 that was stopped (here in GMYC) had itself started in a finished folder, whose rarefaction
        # inputs were kept and whose sorted alignment was gone by then. The folder of the tree steps holds
        # nothing for the start at step 8 to read, so the run does not say that it keeps it for that.
        keep = DEFAULT_KEEP | {"rarefaction"}
        with fake_ecosim(InTurn(ANSWERS)):
            code, out, err = self.run_steps(7, 10, keep=keep)
        self.assertIsNone(code, out + err)
        self.assertFalse(self.sorted_fasta.exists())
        with fake_ecosim(InTurn(ANSWERS)), mock.patch.object(pipeline, "run_gmyc", side_effect=KeyboardInterrupt), \
                self.assertRaises(KeyboardInterrupt):
            self.run_steps(8, 8, keep=keep, gmyc=True)
        code, out, err = self.run_steps(9, 10, keep=keep)
        self.assertEqual((code, err), (None, self.not_finished()), out)
        self.assertIn("Pipeline for core_gene_alignment completed successfully!\n" + self.CLEANED, out)
        self.assertNotIn("Kept: pipeline_temp", out)
        self.assertFalse(self.sorted_fasta.parent.parent.exists())

    def test_a_start_at_step_9_after_a_step_8_that_finished_is_given_no_such_warning(self):
        for keep in (DEFAULT_KEEP, DEFAULT_KEEP | {"rarefaction"}):  # the inputs removed, and kept on request
            with self.subTest(keep=sorted(keep)):
                self.run_to(stop=8, keep=keep, med=True)
                self.assertEqual(self.inputs.exists(), "rarefaction" in keep)
                code, out, err = self.run_steps(9, 9, keep=keep)
                self.assertEqual((code, err), (None, ""), out)

    def test_nor_is_a_run_that_goes_through_step_8_itself(self):
        # Only a start at step 9 passes step 8 over. Here step 8 keeps its inputs and its work folder cannot be
        # removed: step 9 finds both, and step 8 did finish.
        self.stopped_in_meds_rarefaction()
        runs = self.inputs / "ecosim_runs"
        removes = shutil.rmtree

        def not_the_work_folder(path, *args, **kwargs):
            if Path(path) == runs:
                raise PermissionError(13, "Permission denied", str(path))
            return removes(path, *args, **kwargs)
        with fake_ecosim(InTurn({})), mock.patch.object(pipeline.shutil, "rmtree", side_effect=not_the_work_folder):
            code, out, err = self.run_steps(8, 9, med=True, keep=DEFAULT_KEEP | {"rarefaction"})
        self.assertEqual((code, err), (None, ""), out)
        self.assertIn("Warning: could not remove EcoSim's work files for the replicates", out)
        self.assertTrue(runs.is_dir())

    def test_where_step_8_stopped_before_its_result_step_9_stops_with_its_error_alone(self):
        # The work folder is there too, but no result was saved: there is nothing for step 9 to go on with.
        self.cut_short()
        self.assertTrue((self.inputs / "ecosim_runs").is_dir())
        code, out, err = self.run_steps(9, 9)
        self.assertEqual((code, err), (1, f"Error: there is no EcoSim result with ecotypes in {self.out}, and no "
                                          "summary of an earlier one: step 8 has not finished. Run it with "
                                          "--start-step 8.\n"), out)


class NoFitFoundTest(RarefactionFolder):
    """Replicates for which EcoSim's hill climb found no fit: it ended at zero likelihood. EcoSim saves a result
    for such a replicate and demarcates its ecotypes all the same, so its number is counted like any other, and
    steps 8 and 9 say how many of them there are."""

    # Two of the four 1-gene replicates and one of the 3-gene replicates.
    UNFITTED = ("sim_species_g1_t2", "sim_species_g1_t4", "sim_species_g3_t1")
    NO_FIT = ("Warning: EcoSim found no fit for {} of the 16 rarefaction replicates (fit_ok is False in "
              "rarefaction_counts.csv). Their numbers of ecotypes are still counted in the tables and the figure.\n")

    def unfitted_rows(self, unfitted=UNFITTED):
        """The store of a run with the usual answers in which these replicates have no fit."""
        rows = stored_rows(COUNTS, CHOSEN)
        for row in rows:
            if row["file"] in unfitted:
                row.update(likelihood="0", fit_ok=False)
        return rows

    def run_without_a_fit_for(self, unfitted=UNFITTED, stop=9, **options):
        """Steps 7 to stop with an EcoSim that finds no fit for these replicates. Returns (stdout, stderr)."""
        ecosim = NoFitFor(InTurn(ANSWERS), unfitted)
        with mock.patch.object(rarefaction_counts, "EcoSimSteps", return_value=ecosim):
            code, out, err = self.run_steps(7, stop, **options)
        self.assertIsNone(code, out + err)
        return out, err

    def test_step_8_says_at_each_gene_number_for_how_many_replicates_no_fit_was_found(self):
        out, err = self.run_without_a_fit_for(stop=8)
        self.assertEqual(err, "")  # the warning is step 9's, where the tables are made
        for line in ("  1 gene: 4 replicates, ecotypes 8 x3, 4 x1; mode 8; no fit found for 2\n",
                     "  3 genes: 4 replicates, ecotypes 4 x2, 2 x1, 3 x1; mode 4; no fit found for 1\n",
                     # Nothing is said where every replicate has a fit.
                     "  7 genes: 4 replicates, ecotypes 3 x3, 2 x1; mode 3\n",
                     "  whole core genome (10 genes): 4 replicates, ecotypes 3 x3, 2 x1; mode 3\n"):
            self.assertIn(line, out)
        self.assertEqual(read_store(self.out / STORE), self.unfitted_rows())

    def test_step_9_warns_of_them_and_counts_them_all_the_same(self):
        _, err = self.run_without_a_fit_for()
        self.assertEqual(err, self.NO_FIT.format(3))
        table = self.table(COUNTS_TABLE)
        self.assertEqual(table, [counted(row) for row in self.unfitted_rows()])
        self.assertEqual([(row["file"], row["ecotype_count"], row["likelihood"]) for row in table
                          if row["fit_ok"] == "False"],
                         [("sim_species_g1_t2", "8", "0"), ("sim_species_g1_t4", "8", "0"),
                          ("sim_species_g3_t1", "4", "0")])
        # Each is compared with the species' result like any other replicate ...
        self.assertEqual([(row["file"], row["ecotype_count"], row["fit_ok"])
                          for row in self.table("rarefaction_comparison.csv")],
                         [(file, str(count), str(file not in self.UNFITTED))
                          for (file, _, _, _, _), count in zip(REPLICATES, COUNTS)])
        # ... and is part of its gene number's mean and mode, which are as when every replicate has a fit.
        self.assertEqual([(row["gene_count"], row["replicates"], row["mean_ecotypes"], row["modal_ecotypes"],
                           row["modal_replicates"], row["failed_fits"])
                          for row in self.table("rarefaction_by_gene_count.csv")],
                         [("1", "4", "7.0000", "8", "3", "2"), ("3", "4", "3.2500", "4", "2", "1"),
                          ("7", "4", "2.7500", "3", "3", "0"), ("10", "4", "2.7500", "3", "3", "0")])

    def test_step_9_alone_warns_of_them_again(self):
        self.run_without_a_fit_for()
        code, out, err = self.run_steps(9, 9)
        self.assertIsNone(code, out + err)
        self.assertEqual(err, self.NO_FIT.format(3))

    def test_the_warning_is_of_ecosims_replicates_and_not_of_another_methods(self):
        # MED has no fit to find: its thirteen rows are neither among the three nor among the sixteen.
        _, err = self.run_without_a_fit_for(med=True)
        self.assertEqual(err, self.NO_FIT.format(3))
        self.assertEqual([row["method"] for row in self.table(COUNTS_TABLE)], ["ecosim"] * 16 + ["med"] * 13)

    def test_a_run_whose_replicates_all_have_a_fit_is_given_no_such_warning(self):
        _, out = self.run_to(stop=9)  # which asserts that nothing is written to stderr
        self.assertNotIn("no fit found", out)

    def test_a_run_without_any_fit_says_so_of_the_species_result_and_of_every_replicate(self):
        with fake_ecosim(InTurn(ANSWERS), likelihood="0"):
            code, out, err = self.run_steps(7, 9)
        self.assertIsNone(code, out + err)
        self.assertIn("  1 gene: 4 replicates, ecotypes 8 x3, 4 x1; mode 8; no fit found for 4\n", out)
        self.assertIn("  whole core genome (10 genes): 4 replicates, ecotypes 3 x3, 2 x1; mode 3; no fit found for 4\n",
                      out)
        self.assertEqual(err, "Warning: 1 of 1 EcoSim result(s) have zero likelihood or non-finite parameters (fit_ok "
                              "is False in ecotype_summary.csv), the full core genome result among them. They are "
                              "still counted in the tables, averages and plots.\n" + self.NO_FIT.format(16))
        self.assertEqual([(row["ecotype_count"], row["fit_ok"]) for row in self.table(COUNTS_TABLE)],
                         [(str(count), "False") for count in COUNTS])

    def test_the_species_demarcation_is_a_replicate_with_a_fit_where_one_gave_the_modal_number(self):
        # Seed 42 picks the fourth run of the whole core genome among the three that gave the modal 3 ecotypes
        # (CHOSEN). Without a fit for that one it picks among the other two, and takes the first.
        out, err = self.run_without_a_fit_for(["full_core_genome_t4"])
        self.assertEqual(err, self.NO_FIT.format(1))
        self.assertEqual(self.chosen(), ["full_core_genome_t1"])
        self.assertIn("The species' demarcation: full_core_genome_t1, picked at random (seed 42)", out)
        self.assertEqual(self.table("ecotype_summary.csv")[0]["fit_ok"], "True")


class OtherMethodsTest(RarefactionFolder):
    """The methods that read the alignment, on the gene subsets that were drawn for EcoSim."""

    @staticmethod
    def other_row(method, replicate, count):
        file, level, genes, trial, length = replicate
        return {"method": method, "file": file, "level": level, "gene_count": genes, "trial": trial,
                "alignment_bp": length, "fit": None, "ecotype_count": count, "criterion": None, "likelihood": None,
                "fit_ok": None, "npop": None, "omega": None, "sigma": None, "ecotypes": None}

    def med_rows(self):
        # One column differs within the ingroup, and it is in tuf: two nodes where a subset holds that gene,
        # one where it does not. MED has no random element, so the whole core genome is counted once.
        return [self.other_row("med", replicate, 2 if "tuf" in SEED_42[replicate[0]].split() else 1)
                for replicate in DRAWN] + [self.other_row("med", REPLICATES[12], 2)]

    def test_med_counts_its_nodes_on_the_same_gene_subsets_and_once_on_the_whole_core_genome(self):
        _, out = self.run_to(med=True)
        self.assertEqual(read_store(self.out / STORE), stored_rows(COUNTS, CHOSEN) + self.med_rows())
        self.assertIn("MED on the same gene subsets:\n"
                      "  1 gene: 4 replicates, clusters 1 x4; mode 1\n"
                      "  3 genes: 4 replicates, clusters 1 x2, 2 x2; mode 1\n"
                      "  7 genes: 4 replicates, clusters 2 x3, 1 x1; mode 2\n"
                      "  whole core genome (10 genes): 1 replicate, clusters 2 x1; mode 2\n", out)

    # After the levels of a method that reads the alignment: the whole core genome holds group_12, which the
    # outgroup lacks and no subset is drawn from, and the method reads its columns too (EcoSim reads none).
    ONE_GENE_OUTSIDE = ("  whole core genome (10 genes): 1 replicate, clusters {count} x1; mode {count}\n"
                        "  1 of the whole core genome's 10 genes is in no gene subset: step 7 draws only genes that "
                        "no genome lacks. {method} reads it in the whole core genome's level, so its number there is "
                        "not only that of more genes.\n")
    OUTSIDE = "in no gene subset"

    def test_the_log_says_how_many_genes_of_the_whole_core_genome_no_subset_is_drawn_from(self):
        with mock.patch.object(pipeline, "fastbaps_rarefaction",
                               side_effect=lambda fasta, column_ranges, out_dir, outgroup=None: [5] * len(column_ranges)):
            _, out = self.run_to(med=True, fastbaps=True)
        self.assertIn(self.ONE_GENE_OUTSIDE.format(count=2, method="MED"), out)
        self.assertIn(self.ONE_GENE_OUTSIDE.format(count=5, method="fastbaps"), out)
        self.assertEqual(out.count(self.OUTSIDE), 2)  # once for each method, and not for EcoSim

    def test_it_says_so_of_several_such_genes_too(self):
        for path in (self.alignment, self.sorted_fasta):
            path.write_text(alignment(lacking=("group_12", "pgi")))
        with fake_ecosim(InTurn({1: [8], 3: [4], 7: [2], 10: [3]})):
            code, out, err = self.run_steps(7, 8, med=True)
        self.assertIsNone(code, out + err)
        self.assertIn("  2 of the whole core genome's 10 genes are in no gene subset: step 7 draws only genes that no "
                      "genome lacks. MED reads them in the whole core genome's level, so its number there is not "
                      "only that of more genes.\n", out)

    def test_nothing_is_said_where_every_gene_of_the_whole_core_genome_can_be_drawn(self):
        for path in (self.alignment, self.sorted_fasta):
            path.write_text(alignment(lacking=()))
        with fake_ecosim(InTurn({1: [8], 3: [4], 7: [2], 10: [3]})):
            code, out, err = self.run_steps(7, 8, med=True)
        self.assertIsNone(code, out + err)
        self.assertEqual({row["sampled_from"] for row in self.table(MANIFEST)}, {"10"})
        self.assertIn("MED on the same gene subsets:\n", out)
        self.assertNotIn(self.OUTSIDE, out)

    def test_nor_where_the_whole_core_genome_is_no_level_of_the_rarefaction(self):
        _, out = self.run_to(med=True, full_core=False)
        self.assertIn("MED on the same gene subsets:\n", out)
        self.assertNotIn(self.OUTSIDE, out)

    def test_nor_for_a_list_of_gene_subsets_that_does_not_say_what_they_were_drawn_from(self):
        # The list of a run from before it had the column.
        self.run_steps(7, 7)
        rows = self.table(MANIFEST)
        with open(self.out / MANIFEST, "w", newline="") as handle:
            writer = csv.DictWriter(handle, [column for column in rows[0] if column != "sampled_from"],
                                    extrasaction="ignore")
            writer.writeheader()
            writer.writerows(rows)
        with fake_ecosim(InTurn(ANSWERS)):
            code, out, err = self.run_steps(8, 8, med=True)
        self.assertEqual((code, err), (None, ""), out)
        self.assertIn("MED on the same gene subsets:\n", out)
        self.assertNotIn(self.OUTSIDE, out)
        self.assertEqual(len(self.stored("med")), len(self.stored()) - 3)  # MED's numbers are stored (one whole core)

    def test_meds_numbers_follow_ecosims_in_the_counts_table_and_stay_out_of_the_comparison(self):
        _, out = self.run_to(stop=9, med=True)
        self.assertEqual(self.table(COUNTS_TABLE),
                         [counted(row) for row in stored_rows(COUNTS, CHOSEN) + self.med_rows()])
        self.assertIn("Ecotype numbers of 16 rarefaction replicate(s) and 13 counts of the other methods on the "
                      "same gene subsets saved to", out)
        self.assertEqual([row["file"] for row in self.table("rarefaction_comparison.csv")],
                         [replicate[0] for replicate in REPLICATES])
        self.assertEqual([row["replicates"] for row in self.table("rarefaction_by_gene_count.csv")], ["4"] * 4)

    def test_med_without_the_gene_coordinates_warns_and_keeps_ecosims_replicates(self):
        # They are there when the run starts (a start at step 8 without them is refused, see below) and gone
        # by the time MED's rarefaction reads them, after every replicate of EcoSim.
        self.run_steps(7, 7)
        with fake_ecosim(self.losing(self.header)):
            code, out, err = self.run_steps(8, 9, med=True)
        self.assertIsNone(code, out + err)
        self.assertFalse(self.header.exists())
        self.assertEqual(err, "Warning: the rarefaction of MED failed: the gene coordinates "
                              "(core_alignment_header.embl beside the alignment) are gone\n")
        self.assertEqual(len(err.splitlines()), 1, err)
        self.assertEqual(read_store(self.out / STORE), stored_rows(COUNTS, CHOSEN))
        self.assertEqual(self.table(COUNTS_TABLE), [counted(row) for row in stored_rows(COUNTS, CHOSEN)])
        # MED itself has run: its two nodes are in its own folder.
        with open(self.base / "med_output_core_gene_alignment" / "ecotype_membership.csv", newline="") as handle:
            self.assertEqual([(row["taxon"], row["ecotype"]) for row in csv.DictReader(handle)],
                             [(name, "1" if number <= 4 else "2") for number, name in enumerate(INGROUP, start=1)])

    def test_fastbaps_is_given_the_columns_of_the_genes_of_every_subset(self):
        asked = []

        def clusters(fasta, column_ranges, out_dir, outgroup=None):
            asked.append((Path(fasta), column_ranges, Path(out_dir), outgroup))
            return [5 if ranges is None else len(ranges) for ranges in column_ranges]

        with mock.patch.object(pipeline, "fastbaps_rarefaction", side_effect=clusters):
            _, out = self.run_to(fastbaps=True)
        self.assertEqual(asked, [(self.sorted_fasta,
                                  [[COLUMNS[gene] for gene in genes.split()] for genes in SEED_42.values()] + [None],
                                  self.base / "delimitation", "outgroup")])
        self.assertEqual(read_store(self.out / STORE),
                         stored_rows(COUNTS, CHOSEN)
                         + [self.other_row("fastbaps", replicate, replicate[2]) for replicate in DRAWN]
                         + [self.other_row("fastbaps", REPLICATES[12], 5)])
        self.assertIn("fastbaps on the same gene subsets:\n  1 gene: 4 replicates, clusters 1 x4; mode 1\n", out)

    def test_a_rarefaction_of_fastbaps_that_fails_warns_and_keeps_the_rows_of_the_others(self):
        with fake_ecosim(InTurn(ANSWERS)), \
                mock.patch.object(pipeline, "fastbaps_rarefaction", side_effect=RuntimeError("Rscript was not found")):
            code, out, err = self.run_steps(7, 8, med=True, fastbaps=True)
        self.assertIsNone(code, out + err)
        self.assertEqual(err, "Warning: the rarefaction of fastbaps failed: Rscript was not found\n")
        self.assertEqual(read_store(self.out / STORE), stored_rows(COUNTS, CHOSEN) + self.med_rows())

    def test_fastbaps_numbers_follow_the_others_in_the_counts_table_and_one_it_could_not_give_is_a_blank(self):
        def clusters(fasta, column_ranges, out_dir, outgroup=None):
            # fastbaps cannot be run on every part of an alignment: here on no subset of three genes.
            return [None if ranges is not None and len(ranges) == 3 else 2 for ranges in column_ranges]

        with fake_ecosim(InTurn(ANSWERS)), \
                mock.patch.object(pipeline, "fastbaps_rarefaction", side_effect=clusters), \
                mock.patch.object(delimitation, "_run") as started:
            code, out, err = self.run_steps(7, 9, med=True, fastbaps=True)
        self.assertEqual((code, err), (None, ""), out)
        started.assert_not_called()  # the step starts neither R nor another program of the other methods
        fastbaps_rows = [self.other_row("fastbaps", replicate, None if replicate[2] == 3 else 2)
                         for replicate in REPLICATES[:13]]
        rows = stored_rows(COUNTS, CHOSEN) + self.med_rows() + fastbaps_rows
        self.assertEqual(read_store(self.out / STORE), rows)
        self.assertIn("fastbaps on the same gene subsets:\n"
                      "  1 gene: 4 replicates, clusters 2 x4; mode 2\n"
                      "  3 genes: no replicate of 4 gave a result\n"
                      "  7 genes: 4 replicates, clusters 2 x4; mode 2\n"
                      "  whole core genome (10 genes): 1 replicate, clusters 2 x1; mode 2\n", out)
        self.assertEqual(self.table(COUNTS_TABLE), [counted(row) for row in rows])
        self.assertIn("Ecotype numbers of 16 rarefaction replicate(s) and 26 counts of the other methods on the "
                      "same gene subsets saved to", out)
        # The comparison with the species' result stays that of EcoSim's replicates.
        self.assertEqual([row["file"] for row in self.table("rarefaction_comparison.csv")],
                         [replicate[0] for replicate in REPLICATES])

    MED_NODES = [(name, "1" if number <= 4 else "2") for number, name in enumerate(INGROUP, start=1)]
    DOES_NOT_TILE = ("Genes in core_alignment_header.embl do not tile the 1023 bp alignment; the header must come "
                     "from the same Panaroo run as the alignment.")
    OTHER_GENES = ("core_alignment_header.embl does not name dnaK.aln, a gene of sim_species_g1_t1: it is not the "
                   "header the gene subsets were drawn with")
    HEADER_GONE = "the gene coordinates (core_alignment_header.embl beside the alignment) are gone"

    def meds_own_result(self):
        """The node of every genome as MED itself saved them, in its own folder."""
        with open(self.base / "med_output_core_gene_alignment" / "ecotype_membership.csv", newline="") as handle:
            return [(row["taxon"], row["ecotype"]) for row in csv.DictReader(handle)]

    def steps_8_and_9_with_the_gene_coordinates(self, text, **methods):
        """Step 7, then steps 8 and 9 with these methods once the gene coordinates beside the alignment hold this
        text instead (None: they go while EcoSim runs the replicates; a start at step 8 without them is
        refused). The run must end well, and without fastbaps being asked for a number. Returns (what it
        printed, its stderr)."""
        self.header.write_text(header())
        self.run_steps(7, 7)
        if text is not None:
            self.header.write_text(text)
        done = []
        answers = InTurn(ANSWERS) if text is not None else self.losing(self.header)
        with fake_ecosim(answers), mock.patch.object(pipeline, "fastbaps_rarefaction") as asked, \
                mock.patch.object(delimitation, "_run") as started:
            code, out, err = self.run_steps(8, 9, step_done=noting(done), **methods)
        self.assertIsNone(code, out + err)
        self.assertEqual(done, [8])
        asked.assert_not_called()
        started.assert_not_called()
        return out, err

    def assert_ecosims_result_is_as_without_the_other_methods(self):
        self.assertEqual(read_store(self.out / STORE), stored_rows(COUNTS, CHOSEN))
        self.assertEqual(self.table(COUNTS_TABLE), [counted(row) for row in stored_rows(COUNTS, CHOSEN)])
        result = parse_ecosim_xml(self.out / FULL_CORE_XML)
        self.assertEqual([ecotype["members"] for ecotype in result["ecotypes"]], clades(3))
        self.assertEqual([(row["file"], row["ecotype_count"]) for row in self.table("ecotype_summary.csv")],
                         [(FULL_CORE_XML, "3")])

    def test_med_with_gene_coordinates_that_are_not_the_alignments_fails_in_its_rarefaction_alone(self):
        # The header of another Panaroo run in the place of this alignment's. Its first gene ends four columns
        # early, so its genes do not tile the alignment; or it tiles the alignment with a gene of another name.
        # Either way the columns it gives for a gene subset are not those of the genes that were drawn.
        for text, problem in ((header().replace("1..64", "1..60"), self.DOES_NOT_TILE),
                              (header().replace("dnaK", "dnaJ"), self.OTHER_GENES)):
            with self.subTest(problem):
                out, err = self.steps_8_and_9_with_the_gene_coordinates(text, med=True)
                self.assertEqual(err, f"Warning: the rarefaction of MED failed: {problem}\n")
                self.assertNotIn("MED on the same gene subsets:", out)
                # MED itself does not read the gene coordinates: its own result is saved ...
                self.assertEqual(self.meds_own_result(), self.MED_NODES)
                # ... and EcoSim's is what it is in a run without MED.
                self.assert_ecosims_result_is_as_without_the_other_methods()

    def test_fastbaps_without_gene_coordinates_that_fit_is_not_asked_and_the_step_only_warns(self):
        for text, problem in ((None, self.HEADER_GONE), (header().replace("1..64", "1..60"), self.DOES_NOT_TILE),
                              (header().replace("dnaK", "dnaJ"), self.OTHER_GENES)):
            with self.subTest(problem):
                out, err = self.steps_8_and_9_with_the_gene_coordinates(text, fastbaps=True)
                self.assertEqual(err, f"Warning: the rarefaction of fastbaps failed: {problem}\n")
                self.assertNotIn("fastbaps on the same gene subsets:", out)
                self.assert_ecosims_result_is_as_without_the_other_methods()

    def test_each_method_that_reads_the_alignment_warns_for_itself(self):
        _, err = self.steps_8_and_9_with_the_gene_coordinates(header().replace("1..64", "1..60"), med=True,
                                                              fastbaps=True)
        self.assertEqual(err, f"Warning: the rarefaction of MED failed: {self.DOES_NOT_TILE}\n"
                              f"Warning: the rarefaction of fastbaps failed: {self.DOES_NOT_TILE}\n")
        self.assertEqual(self.meds_own_result(), self.MED_NODES)
        self.assert_ecosims_result_is_as_without_the_other_methods()

    def test_fastbaps_without_the_sorted_alignment_is_not_asked_and_the_step_only_warns(self):
        # Step 8 reads the tree and the genomes' names. The alignment that the columns are cut from is in the
        # folder of the tree steps, which a run that got to the end has removed. A start at step 8 without it is
        # refused (see below); here it goes while EcoSim runs the replicates.
        self.run_steps(7, 7)
        with fake_ecosim(self.losing(self.sorted_fasta)), mock.patch.object(pipeline, "fastbaps_rarefaction") as asked:
            code, out, err = self.run_steps(8, 9, fastbaps=True)
        self.assertIsNone(code, out + err)
        asked.assert_not_called()
        self.assertEqual(err, f"Warning: the rarefaction of fastbaps failed: {self.sorted_fasta} is gone; start at "
                              "step 4 or earlier with --fastbaps\n")
        self.assert_ecosims_result_is_as_without_the_other_methods()

    def finished_run_that_kept_its_inputs(self):
        """Steps 7 to 10 of a run that keeps the rarefaction inputs, so that step 8 can be started again. A run
        that finishes deletes the folder of the tree steps, and with it the sorted alignment. Returns the
        files of the species folder as files() lists them."""
        self.keep = DEFAULT_KEEP | {"rarefaction"}
        with fake_ecosim(InTurn(ANSWERS)):
            code, out, err = self.run_steps(7, 10, keep=self.keep)
        self.assertIsNone(code, out + err)
        self.assertFalse(self.sorted_fasta.exists())
        return self.files()

    def assert_step_8_is_refused(self, reason, before, **methods):
        """Asserts that a start at step 8 with these methods stops before it removes or runs anything, with
        exit status 1 and this reason."""
        with fake_ecosim(InTurn(ANSWERS)) as ecosim, mock.patch.object(pipeline, "fastbaps_rarefaction") as asked:
            code, out, err = self.run_steps(8, 9, keep=self.keep, **methods)
        self.assertEqual((code, err), (1, f"Error: cannot start at step 8: {reason}\n"), out)
        self.assertEqual((ecosim.prepared, ecosim.runs), ([], []))
        asked.assert_not_called()
        self.assert_untouched(before)

    def test_step_8_with_a_method_that_reads_the_sorted_alignment_is_refused_at_the_start_without_it(self):
        # Before, the start removed the results of the finished run, ran every replicate again and only then
        # warned that the method could not read its input.
        before = self.finished_run_that_kept_its_inputs()
        missing = (f"the sorted alignment {self.sorted_fasta} is missing (a run that finishes deletes "
                   "pipeline_temp_core_gene_alignment/), and ")
        for methods, named in (({"med": True}, "--med reads it"), ({"fastbaps": True}, "--fastbaps reads it")):
            with self.subTest(**methods):
                self.assert_step_8_is_refused(
                    missing + named + ". Start at step 4, or leave the option out to run step 8 without it.",
                    before, **methods)
        with self.subTest(med=True, fastbaps=True):
            self.assert_step_8_is_refused(
                missing + "--med and --fastbaps read it. Start at step 4, or leave the options out to run step 8 "
                "without them.", before, med=True, fastbaps=True)

    def test_the_same_start_without_those_methods_is_taken(self):
        self.finished_run_that_kept_its_inputs()
        with fake_ecosim(InTurn(STEADY)) as ecosim:
            code, out, err = self.run_steps(8, 9, keep=self.keep)
        self.assertEqual((code, err), (None, ""), out)
        self.assertEqual(len(ecosim.runs), 16 + 1)
        self.assertEqual(read_store(self.out / STORE), stored_rows(STEADY_COUNTS, "full_core_genome_t1"))

    def test_step_8_with_a_method_whose_rarefaction_needs_the_gene_coordinates_is_refused_without_them(self):
        # The sorted alignment is still there (the run before stopped at step 9), and Panaroo's output, with
        # the gene coordinates, is gone.
        self.keep = DEFAULT_KEEP | {"rarefaction"}
        self.run_to(stop=9, keep=self.keep)
        self.header.unlink()
        before = self.files()
        missing = (f"the gene coordinates (core_alignment_header.embl beside {self.alignment}) are missing (a run "
                   "that gets through step 8 deletes Panaroo's output unless it is told to keep it), and the "
                   "rarefaction of ")
        # Step 3 makes them again only from the annotations, which a run deletes too unless it keeps them.
        gone_too = ("Start at step 2 or earlier (Panaroo's core alignment and the annotations are gone as well; "
                    "--keep core_alignment or --keep annotations keeps them for a later start)")
        for methods, named in (({"med": True}, "--med"), ({"fastbaps": True}, "--fastbaps")):
            with self.subTest(**methods):
                self.assert_step_8_is_refused(
                    missing + named + f" cuts the gene subsets out of the alignment by them. {gone_too}, or "
                    "leave the option out to run step 8 without it.", before, **methods)
        with self.subTest(med=True, fastbaps=True):
            self.assert_step_8_is_refused(
                missing + f"--med and --fastbaps cuts the gene subsets out of the alignment by them. {gone_too}, "
                "or leave the options out to run step 8 without them.", before, med=True, fastbaps=True)
        annotations = self.base / "intermediate_bakta" / "GCA_1"
        annotations.mkdir(parents=True)
        (annotations / "GCA_1.gff3").write_text("##gff-version 3\n")
        with self.subTest("with the annotations kept"):
            self.assert_step_8_is_refused(
                missing + "--med cuts the gene subsets out of the alignment by them. Start at step 3, or leave the "
                "option out to run step 8 without it.", self.files(), med=True)


class BracketedFolderTest(Step7Test, Step8Test, Step8RerunTest, Step9Test, OtherMethodsTest):
    """The same in a folder whose name is a glob pattern, as that of a species with a bracketed genus is."""
    folder = "[Clostridium]_scindens"


class PerReplicateTreesTest(RarefactionFolder):
    """A tree per replicate (shared_tree=False): the stock EcoSim runs each replicate and leaves a result file
    for it, and step 9 counts those files."""

    BY_GENES = {1: 8, 3: 4, 10: 3}

    @staticmethod
    def build_trees(final_folder, tree_folder, **_):
        Path(tree_folder).mkdir(parents=True, exist_ok=True)
        for fasta in Path(final_folder).glob("*.fasta"):
            (Path(tree_folder) / f"{fasta.stem}_tree.nwk").write_text(TREE)

    @staticmethod
    def reroot(fasta, unrooted, rooted, outgroup_name=None):
        shutil.copy(unrooted, rooted)
        return True

    def stock_ecosim(self, fasta_dir, tree_dir, output_dir, **_):
        """Stands in for run_ecosim_batch: a result file per alignment, its ecotypes by the alignment's length."""
        steps = FakeEcoSimSteps(lambda length, names: clades(self.BY_GENES[genes_of(length)]))
        fastas = sorted(Path(fasta_dir).glob("*.fasta"))
        with tempfile.TemporaryDirectory() as scratch:
            base, project = Path(scratch) / "base.xml", Path(scratch) / "project.xml"
            for fasta in fastas:
                steps.prepare(fasta, Path(tree_dir) / f"{fasta.stem}_tree.nwk", base)
                project.write_text(replicate_project(base.read_text(), len(fasta.read_text().splitlines()[1])))
                steps.run("fit", project, Path(output_dir) / f"{fasta.stem}_results.xml")
        return len(fastas), 0

    def test_with_a_tree_per_replicate_the_counts_table_is_made_from_the_result_files(self):
        with mock.patch.object(pipeline, "make_trees_batch", side_effect=self.build_trees), \
                mock.patch.object(pipeline, "reroot_tree_by_first_fasta", side_effect=self.reroot), \
                mock.patch.object(pipeline, "run_ecosim_batch", side_effect=self.stock_ecosim) as stock, \
                mock.patch.object(pipeline, "run_rarefaction") as on_one_tree:
            code, out, err = self.run_steps(7, 9, shared_tree=False, gene_counts=[1, 3], replicates=2)
        self.assertIsNone(code, out + err)
        on_one_tree.assert_not_called()
        stock.assert_called_once()
        self.assertEqual(stock.call_args.kwargs["tree_dir"], str(self.base / "rarefaction_trees_core_gene_alignment"))
        self.assertIsNone(stock.call_args.kwargs["full_tree_path"])
        self.assertFalse((self.out / STORE).exists())
        self.assertEqual(sorted(path.name for path in self.out.glob("*.xml")),
                         ["full_core_genome_results.xml", "sim_species_g1_t1_results.xml",
                          "sim_species_g1_t2_results.xml", "sim_species_g3_t1_results.xml",
                          "sim_species_g3_t2_results.xml"])
        with open(self.out / COUNTS_TABLE, newline="") as handle:
            self.assertEqual(next(csv.reader(handle)), COUNT_COLUMNS)
        self.assertEqual([(row["method"], row["file"], row["level"], row["gene_count"], row["trial"],
                           row["ecotype_count"], row["fit"], row["chosen"]) for row in self.table(COUNTS_TABLE)],
                         [("ecosim", "full_core_genome", "all", "10", "1", "3", "own_tree", ""),
                          ("ecosim", "sim_species_g1_t1", "1", "1", "1", "8", "own_tree", ""),
                          ("ecosim", "sim_species_g1_t2", "1", "1", "2", "8", "own_tree", ""),
                          ("ecosim", "sim_species_g3_t1", "3", "3", "1", "4", "own_tree", ""),
                          ("ecosim", "sim_species_g3_t2", "3", "3", "2", "4", "own_tree", "")])
        self.assertIn(f"Ecotype numbers of 5 rarefaction replicate(s) saved to {self.out / COUNTS_TABLE}\n", out)
        # The comparison is of the replicates' files with the whole core genome's.
        self.assertEqual([(row["file"], row["ecotype_count"], row["adjusted_rand_index"])
                          for row in self.table("rarefaction_comparison.csv")],
                         [("sim_species_g1_t1_results.xml", "8", "0.0000"),
                          ("sim_species_g1_t2_results.xml", "8", "0.0000"),
                          ("sim_species_g3_t1_results.xml", "4", "0.5882"),
                          ("sim_species_g3_t2_results.xml", "4", "0.5882")])


    def test_with_a_tree_per_replicate_med_runs_and_step_8_says_that_it_is_not_counted_on_the_gene_subsets(self):
        with mock.patch.object(pipeline, "make_trees_batch", side_effect=self.build_trees), \
                mock.patch.object(pipeline, "reroot_tree_by_first_fasta", side_effect=self.reroot), \
                mock.patch.object(pipeline, "run_ecosim_batch", side_effect=self.stock_ecosim), \
                mock.patch.object(pipeline, "med_rarefaction_counts") as on_the_gene_subsets:
            code, out, err = self.run_steps(7, 9, shared_tree=False, gene_counts=[1, 3], replicates=2, med=True,
                                            fastbaps=True)
        self.assertEqual((code, err), (None, ""), out)
        on_the_gene_subsets.assert_not_called()
        # MED itself has run on the whole alignment: its two nodes are in its own folder.
        with open(self.base / "med_output_core_gene_alignment" / "ecotype_membership.csv", newline="") as handle:
            self.assertEqual([(row["taxon"], row["ecotype"]) for row in csv.DictReader(handle)],
                             [(name, "1" if number <= 4 else "2") for number, name in enumerate(INGROUP, start=1)])
        not_rarefied = ("With a tree per replicate the rarefaction is EcoSim's alone: {} is not counted on the gene "
                        "subsets. For that, run the rarefaction with --shared-tree, on the full core-genome tree "
                        "(every replicate is then run again there).\n")
        said = out[out.index("--- Minimum Entropy Decomposition on the core alignment ---"):]
        self.assertEqual([said.count(not_rarefied.format(method)) for method in ("MED", "fastbaps")], [1, 1], said)
        self.assertLess(said.index(not_rarefied.format("MED")), said.index(not_rarefied.format("fastbaps")))
        # The counts table holds EcoSim's replicates alone.
        self.assertEqual({row["method"] for row in self.table(COUNTS_TABLE)}, {"ecosim"})

    def test_step_9_makes_a_counts_table_that_is_not_text_again_from_the_result_files(self):
        # Step 10 and the page send the user to step 9 with a table they cannot read. This folder has no
        # stored replicates, so step 9 looks into the table for the mark of a run that had them, and a table
        # saved as UTF-16 or with the bytes of another file is not one it can read as text.
        with mock.patch.object(pipeline, "make_trees_batch", side_effect=self.build_trees), \
                mock.patch.object(pipeline, "reroot_tree_by_first_fasta", side_effect=self.reroot), \
                mock.patch.object(pipeline, "run_ecosim_batch", side_effect=self.stock_ecosim):
            code, out, err = self.run_steps(7, 9, shared_tree=False, gene_counts=[1, 3], replicates=2)
        self.assertIsNone(code, out + err)
        table = self.out / COUNTS_TABLE
        self.assertFalse((self.out / STORE).exists())

        def counts():
            return [(row["method"], row["file"], row["level"], row["ecotype_count"]) for row in self.table(COUNTS_TABLE)]

        written = counts()
        self.assertEqual(len(written), 5)
        for damage in ("method\tlevel\r\necosim\t1\r\n".encode("utf-16"), bytes(range(256))):
            with self.subTest(damage=damage[:8]):
                table.write_bytes(damage)
                code, out, err = self.run_steps(9, 9)
                self.assertEqual((code, err), (None, ""), out)
                # It goes by the result files, of which this folder has one for every replicate, and says so.
                self.assertIn(f"Ecotype numbers of 5 rarefaction replicate(s) saved to {table}\n", out)
                with open(table, newline="") as handle:
                    self.assertEqual(next(csv.reader(handle)), COUNT_COLUMNS)
                self.assertEqual(counts(), written)


class Step10Test(RarefactionFolder):
    def test_the_rarefaction_figure_of_each_method_is_drawn_from_the_counts_table_when_tree_plots_are_kept(self):
        draw = visualize_ecotypes.plot_rarefaction_counts
        with fake_ecosim(InTurn(ANSWERS)), \
                mock.patch.object(visualize_ecotypes, "plot_rarefaction_counts", wraps=draw) as drawn:
            code, out, err = self.run_steps(7, 10, med=True, keep={"tree_plots", "ecosim_xml", "ecotypes"})
        self.assertIsNone(code, out + err)
        plots = self.out / "ecotype_plots"
        self.assertEqual([Path(call.args[1]) for call in drawn.call_args_list],
                         [plots / "rarefaction_ecotype_counts.png", plots / "rarefaction_ecotype_counts_med.png"])
        for name in ("rarefaction_ecotype_counts.png", "rarefaction_ecotype_counts_med.png"):
            self.assertGreater((plots / name).stat().st_size, 0, name)
        ecosim, med = [call.args[0] for call in drawn.call_args_list]
        self.assertEqual([(level["level"], level["replicates"], level["counts"]) for level in ecosim["levels"]],
                         [("1", 4, {4: 1, 8: 3}), ("3", 4, {2: 1, 3: 1, 4: 2}), ("7", 4, {2: 1, 3: 3}),
                          ("all", 4, {2: 1, 3: 3})])
        self.assertEqual([(level["level"], level["replicates"], level["counts"]) for level in med["levels"]],
                         [("1", 4, {1: 4}), ("3", 4, {1: 2, 2: 2}), ("7", 4, {1: 1, 2: 3}), ("all", 1, {2: 1})])

    def test_no_rarefaction_figure_is_drawn_when_tree_plots_are_not_kept(self):
        with fake_ecosim(InTurn(ANSWERS)):
            code, out, err = self.run_steps(7, 10, keep={"pie_charts", "ecosim_xml", "ecotypes"})
        self.assertIsNone(code, out + err)
        self.assertEqual(self.names_in(self.out / "ecotype_plots"), ["full_core_genome_results_pie.png"])


class CommandLineTest(unittest.TestCase):
    """The same rarefaction from the command line (pipeline.main), from the draws to the interactive page."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.workdir = Path(tmp.name) / "work"
        species = self.workdir / "Toy_species"
        panaroo = species / "output_roary" / "results"
        panaroo.mkdir(parents=True)
        (panaroo / "core_gene_alignment.aln").write_text(alignment())
        (panaroo / "core_alignment_header.embl").write_text(header())
        sorted_folder = species / "pipeline_temp_core_gene_alignment" / "tree_rdy_fastas"
        sorted_folder.mkdir(parents=True)
        (sorted_folder / "core_gene_alignment_sorted.fasta").write_text(alignment())
        # The pipeline names the rooted tree after the species.
        (species / "rerooted_trees").mkdir()
        (species / "rerooted_trees" / "Toy species.nwk").write_text(TREE)
        self.ecosim_dir = Path(tmp.name) / "ecosim"
        (self.ecosim_dir / "bin").mkdir(parents=True)
        self.jar = Path(tmp.name) / "ecosim.jar"
        self.jar.write_text("")
        self.out = species / "ecosim_output_core_gene_alignment"

    def test_into_a_file_an_error_comes_after_the_lines_it_speaks_of(self):
        # As in a log of nohup or Modal: stdout and stderr into one file. Step 9 finds no result and says so.
        log = self.workdir / "log.txt"
        with open(log, "w") as handle:
            ran = subprocess.run([sys.executable, "-P", "-B", str(Path(pipeline.__file__)), "--species", "Toy species",
                                  "--workdir", str(self.workdir), "--outgroup-id", "outgroup", "--start-step", "9"],
                                 stdout=handle, stderr=subprocess.STDOUT, cwd=self.workdir,
                                 env={**os.environ, "PYTHONPATH": str(Path(pipeline.__file__).parent)})
        lines = log.read_text().splitlines()
        self.assertEqual(ran.returncode, 1, lines)
        self.assertTrue(lines[-1].startswith("Error: there is no EcoSim result with ecotypes in "), lines)
        self.assertIn("--- 9. Parsing EcoSim Output ---", lines)

    def run_main(self, *more, answers=None):
        """pipeline.main from step 7 on, with EcoSim's stand-in (answers: the numbers of ecotypes it gives, by
        the number of genes, where they are not the usual ones). Returns (exit code or None, what it printed)."""
        argv = ["pipeline.py", "--species", "Toy species", "--workdir", str(self.workdir), "--no-auto-outgroup",
                "--outgroup-id", "outgroup", "--start-step", "7", "--gene-counts", "1", "3", "--replicates", "2",
                "--threads", "1", *more]
        which = shutil.which
        said = io.StringIO()
        # No tool is asked for its version, and Java and its compiler, which the rarefaction needs, count as
        # installed whatever this machine has.
        with mock.patch.object(sys, "argv", argv), \
                mock.patch.object(pipeline, "collect_provenance", return_value={}), \
                mock.patch.object(pipeline, "ECOSIM_DIR", str(self.ecosim_dir)), \
                mock.patch.object(pipeline, "ECOSIM_JAR", str(self.jar)), \
                mock.patch.object(pipeline.shutil, "which",
                                  side_effect=lambda name, *a, **kw: f"/stand-in/{name}"
                                  if name in ("java", "javac") else which(name, *a, **kw)), \
                fake_ecosim(InTurn(answers or {1: [8], 3: [4], 10: [3]})), \
                contextlib.redirect_stdout(said), contextlib.redirect_stderr(said):
            try:
                pipeline.main()
            except SystemExit as stopped:
                return stopped.code, said.getvalue()
        return None, said.getvalue()

    def page_data(self):
        page = (self.out / "ecotype_plots" / "full_core_genome_results_interactive.html").read_text()
        return json.loads(re.search(r"const DATA = (.*);\n", page).group(1))

    def counted(self):
        with open(self.out / COUNTS_TABLE, newline="") as handle:
            return [(row["level"], row["ecotype_count"]) for row in csv.DictReader(handle)]

    def test_discarding_ecosims_files_removes_the_replicate_store_too_once_the_page_is_written(self):
        code, said = self.run_main("--discard", "ecosim_xml")
        self.assertIn(code, (None, 0), said)
        self.assertEqual(list(self.out.glob("*.xml")), [])
        self.assertFalse((self.out / STORE).exists())
        # What was made from them stays: the table, the figure and the page with its rarefaction view.
        self.assertEqual(self.counted(), [("1", "8"), ("1", "8"), ("3", "4"), ("3", "4"), ("all", "3"), ("all", "3")])
        self.assertGreater((self.out / "ecotype_plots" / "rarefaction_ecotype_counts.png").stat().st_size, 0)
        data = self.page_data()
        self.assertEqual(data["n_ecotypes"], 3)
        self.assertEqual([(level["level"], level["replicates"], level["counts"])
                          for method in data["rarefaction"] for level in method["levels"]],
                         [("1", 2, {"8": 2}), ("3", 2, {"4": 2}), ("all", 2, {"3": 2})])

    def test_a_run_that_keeps_ecosims_files_keeps_the_replicate_store(self):
        code, said = self.run_main()
        self.assertIn(code, (None, 0), said)
        self.assertEqual([path.name for path in self.out.glob("*.xml")], [FULL_CORE_XML])
        self.assertEqual([(row["level"], row["ecotype_count"]) for row in read_store(self.out / STORE)],
                         [("1", 8), ("1", 8), ("3", 4), ("3", 4), ("all", 3), ("all", 3)])
        self.assertEqual(self.counted(), [("1", "8"), ("1", "8"), ("3", "4"), ("3", "4"), ("all", "3"), ("all", "3")])

    def test_a_rarefaction_of_med_that_fails_is_a_warning_and_the_run_ends_with_exit_status_0(self):
        code, said = self.run_main("--stop-step", "7")
        self.assertIn(code, (None, 0), said)
        # The gene coordinates of another Panaroo run in the place of this alignment's: its first gene ends
        # four columns early.
        (self.workdir / "Toy_species" / "output_roary" / "results" / "core_alignment_header.embl").write_text(
            header().replace("1..64", "1..60"))
        code, said = self.run_main("--start-step", "8", "--med")
        self.assertIn(code, (None, 0), said)
        self.assertIn("Warning: the rarefaction of MED failed: Genes in core_alignment_header.embl do not tile the "
                      "1023 bp alignment; the header must come from the same Panaroo run as the alignment.\n", said)
        self.assertEqual(said.count("Warning: "), 1, said)
        self.assertIn("Pipeline for core_gene_alignment completed successfully!\n", said)
        # EcoSim's result is saved and counted, and so is MED's own.
        self.assertEqual([path.name for path in self.out.glob("*.xml")], [FULL_CORE_XML])
        self.assertEqual(self.counted(), [("1", "8"), ("1", "8"), ("3", "4"), ("3", "4"), ("all", "3"), ("all", "3")])
        with open(self.workdir / "Toy_species" / "med_output_core_gene_alignment" / "ecotype_membership.csv",
                  newline="") as handle:
            self.assertEqual([(row["taxon"], row["ecotype"]) for row in csv.DictReader(handle)],
                             [(name, "1" if number <= 4 else "2") for number, name in enumerate(INGROUP, start=1)])
        self.assertEqual(self.page_data()["n_ecotypes"], 3)

    def test_a_step_7_that_can_draw_nothing_ends_with_exit_status_1(self):
        code, said = self.run_main("--gene-counts", "20", "50", "--no-full-core")
        self.assertEqual(code, 1, said)
        self.assertIn(Step7Test.NOTHING_TO_DRAW, said)
        self.assertNotIn("--- 8. Running EcoSim ---", said)
        self.assertFalse(self.out.exists() and any(self.out.iterdir()))

    NOT_FINISHED = ("Error: there is no EcoSim result with ecotypes in {}, and no summary of an earlier one: step 8 "
                    "has not finished. Run it with --start-step 8.\n")

    def test_a_start_at_step_9_after_a_step_8_that_stopped_ends_with_exit_status_1(self):
        # No run of the whole core genome gives a result, so step 8 has none to choose the species' from.
        code, said = self.run_main(answers={1: [8], 3: [4], 10: [None]})
        self.assertEqual(code, 1, said)
        self.assertIn(NO_RESULT_FOR_THE_MOST_GENES, said)
        code, said = self.run_main("--start-step", "9")
        self.assertEqual(code, 1, said)
        self.assertIn(self.NOT_FINISHED.format(self.out.resolve()), said)
        self.assertNotIn("completed successfully", said)
        self.assertEqual([path.name for path in self.out.iterdir()], ["rarefaction_genes.csv"])
        # The start that the error names goes on from the replicates that were done, to the end of the run.
        code, said = self.run_main("--start-step", "8")
        self.assertIn(code, (None, 0), said)
        self.assertIn("Going on from an interrupted run: 4 replicate(s) are already done.\n", said)
        self.assertEqual(self.counted(), [("1", "8"), ("1", "8"), ("3", "4"), ("3", "4"), ("all", "3"), ("all", "3")])
        self.assertEqual(self.page_data()["n_ecotypes"], 3)

    def test_a_start_at_step_9_after_a_step_8_that_was_interrupted_leaves_the_start_at_step_8_it_names_open(self):
        # Step 8 with MED is interrupted in MED's rarefaction, once the species' result is saved. The start at
        # step 9 warns that step 8 did not finish and names --start-step 8, which reads the sorted alignment for
        # MED. The run goes on to its end, where it would delete the folder of the tree steps with that
        # alignment: the start it had named was then refused, and MED's numbers could only be had from step 4.
        with mock.patch.object(pipeline, "med_rarefaction_counts", side_effect=KeyboardInterrupt), \
                self.assertRaises(KeyboardInterrupt):
            self.run_main("--med")
        temp = self.workdir / "Toy_species" / "pipeline_temp_core_gene_alignment"
        code, said = self.run_main("--start-step", "9")
        self.assertIn(code, (None, 0), said)
        self.assertIn("--start-step 8 completes it and goes on from the replicates that are done.\n", said)
        self.assertIn("Pipeline for core_gene_alignment completed successfully!\n"
                      + Step8StoppedAfterItsResultTest.KEPT, said)
        self.assertTrue((temp / "tree_rdy_fastas" / "core_gene_alignment_sorted.fasta").exists())
        code, said = self.run_main("--start-step", "8", "--med")
        self.assertIn(code, (None, 0), said)
        self.assertNotIn("cannot start at step 8", said)
        self.assertIn("Going on from an interrupted run: 6 replicate(s) are already done.\n", said)
        # EcoSim's six replicates, and MED's number for each of the four gene subsets and the whole core genome.
        self.assertEqual([level for level, _ in self.counted()], ["1", "1", "3", "3", "all", "all"]
                         + ["1", "1", "3", "3", "all"])
        self.assertEqual(self.page_data()["n_ecotypes"], 3)
        # That run has completed step 8, and it finishes as any run does: the folder of the tree steps goes.
        self.assertIn("Cleaned up temporary tree directory.\n", said)
        self.assertFalse(temp.exists())

    def test_a_start_at_step_9_after_a_run_that_discarded_ecosims_files_goes_on(self):
        # The folder holds neither a result file nor the stored replicates, and the summary of the result that
        # there was: the run has finished, and what it made stays as it is.
        code, said = self.run_main("--discard", "ecosim_xml")
        self.assertIn(code, (None, 0), said)

        def made():
            return {str(path.relative_to(self.out)): path.read_bytes()
                    for path in self.out.rglob("*") if path.is_file()}

        before = made()
        for name in ("ecotype_summary.csv", COUNTS_TABLE, "ecotype_plots/full_core_genome_results_interactive.html",
                     "ecotype_plots/rarefaction_ecotype_counts.png"):
            self.assertIn(name, before)
        code, said = self.run_main("--start-step", "9", "--discard", "ecosim_xml")
        self.assertIn(code, (None, 0), said)
        self.assertNotIn("Error", said)
        self.assertIn(f"There is no EcoSim result file in {self.out.resolve()} (they were not kept), so the summary "
                      "and the tables of the run that made them are left as they are.\n", said)
        self.assertIn("Pipeline for core_gene_alignment completed successfully!\n", said)
        self.assertEqual(made(), before)

    def test_a_start_at_step_9_after_a_step_7_that_drew_anew_in_a_finished_folder_ends_with_exit_status_1(self):
        # The run before has finished here (it kept Panaroo's output, which step 7 reads the gene coordinates
        # from). Steps 4 to 6 were then run again, which leaves the sorted alignment once more, and step 7
        # has drawn anew; step 8 has not run on those draws.
        code, said = self.run_main("--keep", "panaroo")
        self.assertIn(code, (None, 0), said)
        self.assertIn("Pipeline for core_gene_alignment completed successfully!\n", said)
        sorted_fasta = (self.workdir / "Toy_species" / "pipeline_temp_core_gene_alignment" / "tree_rdy_fastas"
                        / "core_gene_alignment_sorted.fasta")
        self.assertFalse(sorted_fasta.exists())  # a run that finishes deletes it
        sorted_fasta.parent.mkdir(parents=True)
        sorted_fasta.write_text(alignment())
        code, said = self.run_main("--stop-step", "7", "--keep", "panaroo")
        self.assertIn(code, (None, 0), said)
        # Neither the summary nor the page of the run before is left to be taken for the new draws'.
        self.assertEqual(sorted(path.name for path in self.out.iterdir()), ["rarefaction_genes.csv"])
        code, said = self.run_main("--start-step", "9")
        self.assertEqual(code, 1, said)
        self.assertIn(self.NOT_FINISHED.format(self.out.resolve()), said)
        self.assertNotIn("completed successfully", said)


if __name__ == "__main__":
    unittest.main()
