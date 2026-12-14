"""Run from the repo root: python -m unittest steps.test_delimitation
Tool-backed tests skip when TreeCluster.py, mptp or Rscript+fastbaps is not on PATH."""
import contextlib
import csv
import functools
import io
import random
import re
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

from unittest import mock

import pipeline
from steps import delimitation, gmyc
from steps.delimitation import (TREECLUSTER_LADDER, fastbaps_rarefaction, find_memberships, parse_mptp, run_fastbaps,
                                run_mptp, run_poppunk, run_treecluster, treecluster_thresholds, write_membership)
from steps.gmyc import run_gmyc
from steps.med import rarefaction_counts as med_rarefaction_counts, read_variable_columns, run_med
from steps.niche_metadata import NICHE_TABLES, load_membership, run_niche_analysis
from steps.parsing import FULL_CORE_XML
from steps.rarefaction import create_rarefaction_fastas, load_gene_coordinates
from steps.rarefaction_counts import (ALL_GENES, COUNTS_TABLE, STORE, other_method_rows, read_manifest, read_store,
                                      replicate_plan)
from steps.test_rarefaction_counts import fake_ecosim

# Three clades of 4 tips, far apart, plus a tip named outgroup.
CLADE = "({0}0:0.001,({0}1:0.001,({0}2:0.001,{0}3:0.002):0.001):0.001)"
TREE = f"((({CLADE.format('A')}:0.2,{CLADE.format('B')}:0.2):0.1,{CLADE.format('C')}:0.3):0.5,outgroup:1.0);"


@functools.lru_cache(maxsize=None)  # two tests ask, and each asking starts R
def has_fastbaps():
    return shutil.which("Rscript") and not subprocess.run(
        ["Rscript", "-e", "quit(status = !requireNamespace('fastbaps', quietly = TRUE))"]).returncode


def same_partition(test, membership_csv):
    _, ecotype_of = load_membership(membership_csv)
    test.assertNotIn("outgroup", ecotype_of)
    test.assertEqual(len(ecotype_of), 12)
    for clade in "ABC":
        test.assertEqual(len({ecotype_of[f"{clade}{i}"] for i in range(4)}), 1, clade)
    test.assertEqual(len({ecotype_of[f"{c}0"] for c in "ABC"}), 3)


class WriteMembershipTest(unittest.TestCase):
    def test_expands_clones_and_drops_outgroup(self):
        with tempfile.TemporaryDirectory() as d:
            clones = Path(d) / "clone_groups.csv"
            clones.write_text("representative,member\nA0,A0\nA0,A9\n")
            out = write_membership(Path(d) / "m.csv", "x", {"A0": "1", "B0": "2", "outgroup": "3"}, clones, "outgroup")
            with open(out, newline="") as f:
                rows = {r["taxon"]: r for r in csv.DictReader(f)}
            self.assertEqual(set(rows), {"A0", "A9", "B0"})
            self.assertEqual((rows["A9"]["representative"], rows["A9"]["ecotype_size"]), ("A0", "2"))

    def test_parse_mptp(self):
        with tempfile.TemporaryDirectory() as d:
            txt = Path(d) / "mptp.txt"
            txt.write_text("Number of delimited species: 2\n\nSpecies 1:\nA0\nA1\n\nSpecies 2:\nB0\n")
            self.assertEqual(parse_mptp(txt), {"A0": "1", "A1": "1", "B0": "2"})

    def test_treecluster_thresholds(self):
        self.assertEqual(treecluster_thresholds([]), list(TREECLUSTER_LADDER))  # --treecluster alone: the ladder
        self.assertEqual(treecluster_thresholds([0.02, 0.005, 0.02]), [0.005, 0.02])


def write_ecosim_membership(path, ecotype_of):
    with open(path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["file", "gene_count", "trial", "ecotype", "ecotype_size", "taxon", "representative"])
        writer.writerows([FULL_CORE_XML, 900, 0, e, 0, a, a] for a, e in ecotype_of.items())


class PopPUNKTest(unittest.TestCase):
    def test_the_outgroup_stays_out_of_the_fit(self):
        """PopPUNK models one species: with C. muridarum in its fit it split 24 C. trachomatis into 10
        clusters, without it into 3. The outgroup must not reach --create-db at all."""
        seen = {}

        def fake_run(cmd, **kwargs):
            if "--create-db" in cmd:
                seen["rfile"] = Path(cmd[cmd.index("--r-files") + 1]).read_text()
            else:  # --fit-model: one cluster for every genome it was given
                db = Path(cmd[cmd.index("--output") + 1])
                names = [line.split("\t")[0] for line in seen["rfile"].splitlines()]
                (db / "db_clusters.csv").write_text("Taxon,Cluster\n" + "".join(f"{n},1\n" for n in names))

        with tempfile.TemporaryDirectory() as d, mock.patch.object(delimitation, "_run", fake_run):
            genomes = [Path(d) / f"{name}.fna" for name in ("GCA_1.1", "outgroup", "GCA_2.1")]
            (Path(d) / "delimitation" / "poppunk" / "db").mkdir(parents=True)
            out = run_poppunk(genomes, Path(d) / "delimitation", threads=1)
            self.assertNotIn("outgroup", seen["rfile"])
            self.assertEqual(len(seen["rfile"].splitlines()), 2)
            self.assertEqual(sorted(load_membership(out)[1]), ["GCA_1.1", "GCA_2.1"])


class PopCOGenTTest(unittest.TestCase):
    def test_the_cluster_table_is_found_in_a_folder_named_with_brackets(self):
        """NCBI writes some species as "[Clostridium] scindens", and the run folder takes that name."""
        def fake_run(cmd, **kwargs):
            if "--output_directory" in cmd:  # cluster.py, which names its table after the clonal cutoff
                out = Path(cmd[cmd.index("--output_directory") + 1])
                (out / "popcogent_0.000355362.txt.cluster.tab.txt").write_text(
                    "Strain\tMain_cluster\nGCA_1.1\t0\nGCA_2.1\t1\n")

        tools = dict.fromkeys(("POPCOGENT_DIR", "MUGSY_PATH", "MUGSY_ENV", "INFOMAP_PATH"), "/not/used")
        with tempfile.TemporaryDirectory() as d, mock.patch.object(delimitation, "_run", fake_run), \
                mock.patch.dict("os.environ", tools):
            run = Path(d) / "[Clostridium]_scindens"
            genomes = [run / "input" / f"{name}.fna" for name in ("GCA_1.1", "outgroup", "GCA_2.1")]
            out = delimitation.run_popcogent(genomes, run / "delimitation", threads=1)
            self.assertEqual(load_membership(out)[1], {"GCA_1.1": "0", "GCA_2.1": "1"})


class FastbapsIngroupTest(unittest.TestCase):
    def test_the_outgroup_is_left_out_of_the_alignment(self):
        seen = {}

        def fake_run(cmd, **kwargs):  # Rscript -e <script> <alignment> <out csv>
            seen["fasta"] = Path(cmd[3]).read_text()
            Path(cmd[4]).write_text("genome,cluster\nGCA_1.1,1\nGCA_2.1,2\n")

        with tempfile.TemporaryDirectory() as d, mock.patch.object(delimitation, "_run", fake_run):
            aln = Path(d) / "aln.fasta"
            aln.write_text(">GCA_1.1\nACGT\n>outgroup\nTTTT\n>GCA_2.1 a description\nACGA\n")
            out = run_fastbaps(aln, d, outgroup="outgroup")
            self.assertEqual(seen["fasta"], ">GCA_1.1\nACGT\n>GCA_2.1 a description\nACGA\n")
            self.assertEqual(sorted(load_membership(out)[1]), ["GCA_1.1", "GCA_2.1"])
            run_fastbaps(aln, d)  # without an outgroup (a type strain root) every record stays
            self.assertIn(">outgroup", seen["fasta"])

    def test_the_ingroup_copy_of_the_alignment_is_not_left_in_the_results(self):
        """R reads a copy of the alignment without the outgroup. It stayed in delimitation/fastbaps/, nearly
        the size of the alignment, which a run deletes at its end unless asked to keep it."""
        def fake_run(cmd, **kwargs):
            Path(cmd[4]).write_text("genome,cluster\nGCA_1.1,1\nGCA_2.1,2\n")

        def broken(cmd, **kwargs):
            raise RuntimeError("Rscript failed")

        with tempfile.TemporaryDirectory() as d:
            aln = Path(d) / "aln.fasta"
            aln.write_text(">GCA_1.1\nACGT\n>outgroup\nTTTT\n>GCA_2.1\nACGA\n")
            with mock.patch.object(delimitation, "_run", fake_run):
                run_fastbaps(aln, d, outgroup="outgroup")
            self.assertEqual(sorted(p.name for p in (Path(d) / "fastbaps").iterdir()), ["fastbaps_clusters.csv"])
            with mock.patch.object(delimitation, "_run", broken), self.assertRaises(RuntimeError):
                run_fastbaps(aln, d, outgroup="outgroup")
            self.assertEqual(list((Path(d) / "fastbaps").glob("*.fasta")), [])  # nor by a run that failed


class StaleOutputTest(unittest.TestCase):
    def test_a_failed_rerun_leaves_no_earlier_membership(self):
        def broken(cmd, **kwargs):
            raise RuntimeError("Rscript not found")

        with tempfile.TemporaryDirectory() as d, mock.patch.object(delimitation, "_run", broken):
            old = write_membership(Path(d) / "fastbaps_membership.csv", "fastbaps", {"GCA_1.1": "1"})
            with self.assertRaises(RuntimeError):
                run_fastbaps(Path(d) / "aln.fasta", d)
            self.assertFalse(old.exists())  # the niche tests would otherwise read the earlier run's clusters
            write_membership(Path(d) / "treecluster_t0.5_membership.csv", "treecluster_t0.5", {"GCA_1.1": "1"})
            delimitation.clear_treecluster(d)
            self.assertEqual(list(Path(d).glob("treecluster_*")), [])

    def test_a_failed_gmyc_rerun_leaves_no_earlier_outputs(self):
        def no_r():
            raise RuntimeError("Rscript not found on PATH")

        with tempfile.TemporaryDirectory() as d:
            failing_r = Path(d) / "Rscript"  # stands in for an R whose gmyc.R stops on an error
            failing_r.write_text("#!/bin/sh\necho 'Error in gmyc(tr): singular' >&2\nexit 1\n")
            failing_r.chmod(0o755)
            for failure, check_r in (("no R", no_r), ("gmyc.R fails", lambda: str(failing_r))):
                old = [write_membership(Path(d) / "gmyc_membership.csv", "gmyc", {"GCA_1.1": "1"}),
                       Path(d) / "gmyc_clusters.csv", Path(d) / "gmyc_summary.csv"]
                old[1].write_text("genome,cluster\nGCA_1.1,1\n")
                old[2].write_text("entities\n1\n")
                with self.subTest(failure), mock.patch.object(gmyc, "check_r", check_r):
                    with self.assertRaises(RuntimeError):
                        run_gmyc(Path(d) / "tree.nwk", d)
                    self.assertEqual([p.name for p in old if p.exists()], [])
                    self.assertEqual(find_memberships(d, d, {"gmyc"}), {})

    def test_a_failed_med_rerun_leaves_no_earlier_outputs(self):
        with tempfile.TemporaryDirectory() as d:
            med = Path(d) / "med_output_x"
            med.mkdir()
            old = [write_membership(med / "ecotype_membership.csv", "med", {"GCA_1.1": "1"}), med / "med_summary.txt"]
            old[1].write_text("med_nodes\t1\n")
            aln = Path(d) / "aln.fasta"  # three ingroup genomes: fewer than MED's minimum node size
            aln.write_text(">outgroup\nTTTT\n>GCA_1.1\nACGT\n>GCA_2.1\nACGA\n>GCA_3.1\nACCA\n")
            with self.assertRaisesRegex(ValueError, "fewer than M"):
                run_med(aln, med, outgroup="outgroup")
            self.assertEqual([p.name for p in old if p.exists()], [])


class NicheTest(unittest.TestCase):
    """Every method's clusters reach the ecotype x niche tests, beside EcoSim's ecotypes."""

    def test_find_memberships_and_test_each_method(self):
        with tempfile.TemporaryDirectory() as d:
            run = Path(d)
            ecosim, delim, med = run / "ecosim_output_x", run / "delimitation", run / "med_output_x"
            for folder in (ecosim, delim, med):
                folder.mkdir()
            # Six genomes: EcoSim lumps them, TreeCluster splits blood (1) from soil (2).
            genomes = [f"GCA_{i}.1" for i in range(6)]
            write_ecosim_membership(ecosim / "ecotype_membership.csv", {a: "1" for a in genomes})
            write_membership(delim / "treecluster_t0.01_membership.csv", "treecluster_t0.01",
                             {a: "1" if i < 3 else "2" for i, a in enumerate(genomes)})
            write_membership(med / "ecotype_membership.csv", "med", {a: "1" for a in genomes})
            found = find_memberships(run, ecosim)
            self.assertEqual(sorted(found), ["med", "treecluster_t0.01"])
            # Only the methods a run asked for: another run's files in the folder are not tested again.
            self.assertEqual(sorted(find_memberships(run, ecosim, {"treecluster", "fastbaps"})), ["treecluster_t0.01"])

            def fetcher(accessions):
                return {a: {"isolation_source": "blood" if a < "GCA_3" else "soil"} for a in accessions}

            def labeler(species, keys):
                return {k: ("human", dict(k)["isolation_source"]) for k in keys}

            run_niche_analysis(ecosim, "X x", labeler=labeler, fetcher=fetcher, memberships=found)
            with open(ecosim / "method_niche_association.csv", newline="") as f:
                rows = {(r["method"], r["variable"]): r for r in csv.DictReader(f)}
            self.assertEqual({m for m, _ in rows}, {"ecosim", "treecluster_t0.01", "med"})
            split = rows[("treecluster_t0.01", "niche")]
            self.assertEqual((split["clusters"], split["cramers_v"]), ("2", "1.0"))
            self.assertEqual(rows[("ecosim", "niche")]["chi2"], "")  # one ecotype: nothing to test
            with open(ecosim / "method_niche_crosstab.csv", newline="") as f:
                table = [r for r in csv.DictReader(f) if r["method"] == "treecluster_t0.01" and r["variable"] == "niche"]
            self.assertEqual(sorted((r["cluster"], r["category"], r["genomes"]) for r in table),
                             [("1", "blood", "3"), ("2", "soil", "3")])
            with open(ecosim / "genome_metadata.csv", newline="") as f:
                self.assertEqual(len(list(csv.DictReader(f))), 6)


NICHE_OUTPUTS = (*NICHE_TABLES, "genome_metadata.csv")


class StaleNicheOutputTest(unittest.TestCase):
    """A rerun in the same species folder must not leave an earlier run's niche tables beside its own ecotypes."""

    GENOMES = [f"GCA_{i}.1" for i in range(6)]

    @staticmethod
    def fetcher(accessions):
        return {a: {"isolation_source": "blood" if a < "GCA_3" else "soil"} for a in accessions}

    @staticmethod
    def labeler(species, keys):
        return {k: ("human", dict(k)["isolation_source"]) for k in keys}

    def first_run(self, run):
        """EcoSim and TreeCluster both split blood (1) from soil (2); every niche file is written."""
        ecosim, delim = run / "ecosim_output_x", run / "delimitation"
        ecosim.mkdir()
        delim.mkdir()
        split = {a: "1" if i < 3 else "2" for i, a in enumerate(self.GENOMES)}
        write_ecosim_membership(ecosim / "ecotype_membership.csv", split)
        write_membership(delim / "treecluster_t0.01_membership.csv", "treecluster_t0.01", split)
        found = find_memberships(run, ecosim)
        run_niche_analysis(ecosim, "X x", labeler=self.labeler, fetcher=self.fetcher, memberships=found)
        self.assertEqual([name for name in NICHE_OUTPUTS if not (ecosim / name).exists()], [])
        return ecosim, found

    def test_a_failed_rerun_leaves_no_earlier_niche_tables(self):
        def no_key(species, keys):
            raise RuntimeError("ANTHROPIC_API_KEY is not set")

        with tempfile.TemporaryDirectory() as d:
            ecosim, found = self.first_run(Path(d))
            # The rerun demarcates one ecotype, then its labelling call fails.
            write_ecosim_membership(ecosim / "ecotype_membership.csv", {a: "1" for a in self.GENOMES})
            with self.assertRaises(RuntimeError):
                run_niche_analysis(ecosim, "X x", labeler=no_key, fetcher=self.fetcher, memberships=found)
            self.assertEqual([name for name in NICHE_OUTPUTS if (ecosim / name).exists()], [])

    def test_a_rerun_without_other_methods_leaves_no_earlier_method_tables(self):
        with tempfile.TemporaryDirectory() as d:
            ecosim, _ = self.first_run(Path(d))
            write_ecosim_membership(ecosim / "ecotype_membership.csv", {a: "1" for a in self.GENOMES})
            run_niche_analysis(ecosim, "X x", labeler=self.labeler, fetcher=self.fetcher)
            # Their 'ecosim' rows would still describe the first run's two ecotypes.
            self.assertFalse((ecosim / "method_niche_association.csv").exists())
            self.assertFalse((ecosim / "method_niche_crosstab.csv").exists())
            with open(ecosim / "ecotype_niche_association.csv", newline="") as f:
                self.assertEqual({r["variable"]: r["ecotypes"] for r in csv.DictReader(f)}["niche"], "1")


class FailedNicheRerunTest(unittest.TestCase):
    """A second --niche run on ecotypes that have not changed, as in a re-plot with --start-step 9 or 10.
    Until it has its own tables it must leave the earlier run's: the labels are paid for and differ from one
    request to the next, and --adaptml and the interactive tree read genome_metadata.csv."""

    GENOMES = StaleNicheOutputTest.GENOMES
    fetcher = staticmethod(StaleNicheOutputTest.fetcher)
    labeler = staticmethod(StaleNicheOutputTest.labeler)
    first_run = StaleNicheOutputTest.first_run

    def rerun(self, ecosim, **stand_ins):
        """The same membership again. Returns {file name: bytes} before and after."""
        before = {path.name: path.read_bytes() for path in ecosim.iterdir()}
        try:
            run_niche_analysis(ecosim, "X x", **{"labeler": self.labeler, "fetcher": self.fetcher, **stand_ins})
        except RuntimeError:
            pass
        return before, {path.name: path.read_bytes() for path in ecosim.iterdir()}

    def test_a_failed_request_to_claude_leaves_the_earlier_results(self):
        def no_answer(species, keys):
            raise RuntimeError("Claude stopped early: max_tokens")

        with tempfile.TemporaryDirectory() as d:
            ecosim, found = self.first_run(Path(d))
            before, after = self.rerun(ecosim, labeler=no_answer, memberships=found)
            self.assertEqual(sorted(before), sorted([*NICHE_OUTPUTS, "ecotype_membership.csv"]))
            self.assertEqual(after, before)  # only ecotype_membership.csv was left

    def test_a_failed_request_to_ncbi_leaves_the_earlier_results(self):
        def no_biosamples(accessions):
            raise RuntimeError("datasets: 429 Too Many Requests")

        with tempfile.TemporaryDirectory() as d:
            ecosim, found = self.first_run(Path(d))
            before, after = self.rerun(ecosim, fetcher=no_biosamples, memberships=found)
            self.assertEqual(after, before)

    def test_a_rerun_that_succeeds_replaces_every_table_and_nothing_else_is_left(self):
        def other_labels(species, keys):  # a new request words its labels differently
            return {k: ("human", f"{dict(k)['isolation_source']} sample") for k in keys}

        with tempfile.TemporaryDirectory() as d:
            ecosim, _ = self.first_run(Path(d))
            before, after = self.rerun(ecosim, labeler=other_labels)
            # Without other methods the method tables are not written again, and the earlier ones hold
            # statistics of the first request's labels.
            self.assertEqual(sorted(set(before) - set(after)), ["method_niche_association.csv", "method_niche_crosstab.csv"])
            self.assertEqual(sorted(set(after) - set(before)), [])  # no scratch file or folder stays behind
            for name in ("genome_metadata.csv", "ecotype_x_niche.csv"):
                self.assertIn(b"blood sample", after[name])
            self.assertEqual(after["ecotype_membership.csv"], before["ecotype_membership.csv"])


# A core alignment of three genes as step 4 leaves it: the outgroup first, then four groups of four genomes.
# Each group has a G in one column of its own, and those are the first and the last column of two genes:
#   geneA.aln  columns 0-5    group A's column is its first, group B's its last
#   geneB.aln  columns 6-9    the same in every genome but the outgroup
#   geneC.aln  columns 10-15  group C's column is its first, group D's its last
# A gene off by one column at either end therefore gains or loses a group.
CORE = {"outgroup": "TTTTTTCCCCTTTTTT",
        **{f"A{i}": "GTTTTTTTTTTTTTTT" for i in range(4)},
        **{f"B{i}": "TTTTTGTTTTTTTTTT" for i in range(4)},
        **{f"C{i}": "TTTTTTTTTTGTTTTT" for i in range(4)},
        **{f"D{i}": "TTTTTTTTTTTTTTTG" for i in range(4)}}
CORE_HEADER = ("FT   feature         1..6\nFT                   /label=geneA.aln\n"
               "FT   feature         7..10\nFT                   /label=geneB.aln\n"
               "FT   feature         11..16\nFT                   /label=geneC.aln\n")
GENE_A, GENE_B, GENE_C = (0, 6), (6, 10), (10, 16)  # as steps.rarefaction.load_gene_coordinates reads the header
# MED's number of nodes on each set of genes, by the names a row of rarefaction_genes.csv gives for it: a node
# for each group whose column is among the genes, and one for the groups that are left.
CORE_NODES = {"geneA.aln": 3, "geneB.aln": 1, "geneC.aln": 3, "geneA.aln;geneB.aln": 3, "geneA.aln;geneC.aln": 4,
              "geneB.aln;geneC.aln": 3, "all": 4}


def write_alignment(path, sequences):
    """Writes {genome: sequence} as an aligned FASTA and returns its path."""
    path = Path(path)
    path.write_text("".join(f">{name}\n{sequence}\n" for name, sequence in sequences.items()))
    return path


def med_nodes(alignment, **settings):
    """The number of nodes run_med finds on an alignment, without what it prints and writes."""
    with tempfile.TemporaryDirectory() as out, contextlib.redirect_stdout(io.StringIO()):
        return run_med(alignment, Path(out) / "med", **settings)


def columns_of(sequences, ranges):
    """{genome: its columns inside the ranges, in the alignment's order}: a gene subset as an alignment of its own."""
    inside = sorted({column for start, end in ranges for column in range(start, end)})
    return {name: "".join(sequence[column] for column in inside) for name, sequence in sequences.items()}


class MedVariableColumnsTest(unittest.TestCase):
    """read_variable_columns also says where in the alignment each variable column is: a gene subset of the
    rarefaction is the variable columns inside its genes."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.alignment = Path(tmp.name) / "alignment.fasta"

    def test_each_variable_column_comes_with_its_place_in_the_alignment(self):
        #                                       0123456789
        write_alignment(self.alignment, {"g1": "ACGTACGTAC", "g2": "ACGAACGTAC", "g3": "TCGTACGTAG",
                                         "g4": "ACGTACGTAC"})
        names, length, matrix, positions = read_variable_columns(self.alignment, with_positions=True)
        self.assertEqual((names, length), (["g1", "g2", "g3", "g4"], 10))
        self.assertEqual(positions.tolist(), [0, 3, 9])  # counted from 0, in the alignment's order
        self.assertEqual([row.tobytes().decode() for row in matrix], ["ATC", "AAC", "TTG", "ATC"])

    def test_without_the_positions_the_answer_is_the_three_values_run_med_reads(self):
        write_alignment(self.alignment, CORE)
        names, length, matrix = read_variable_columns(self.alignment, "outgroup")
        with_positions = read_variable_columns(self.alignment, "outgroup", with_positions=True)
        self.assertEqual(len(with_positions), 4)
        self.assertEqual((names, length, matrix.tolist()),
                         (with_positions[0], with_positions[1], with_positions[2].tolist()))
        self.assertEqual((len(names), length, matrix.shape), (16, 16, (16, 4)))

    def test_a_column_that_differs_only_in_the_outgroup_has_no_place_among_them(self):
        write_alignment(self.alignment, CORE)
        self.assertEqual(read_variable_columns(self.alignment, "outgroup", with_positions=True)[3].tolist(),
                         [0, 5, 10, 15])
        # With no outgroup named every genome is read, and geneB's columns differ as well.
        self.assertEqual(read_variable_columns(self.alignment, with_positions=True)[3].tolist(),
                         [0, 5, 6, 7, 8, 9, 10, 15])

    def test_genomes_that_do_not_differ_have_no_variable_column(self):
        write_alignment(self.alignment, {f"g{i}": "ACGT" for i in range(4)})
        names, length, matrix, positions = read_variable_columns(self.alignment, with_positions=True)
        self.assertEqual((len(names), length, matrix.shape, positions.tolist()), (4, 4, (4, 0), []))


class MedRarefactionTest(unittest.TestCase):
    """steps.med.rarefaction_counts: MED's number of nodes on parts of an alignment, beside what run_med finds."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.alignment = write_alignment(self.folder / "core.fasta", CORE)

    def test_the_whole_alignment_gives_the_number_of_nodes_run_med_finds(self):
        self.assertEqual(med_rarefaction_counts(self.alignment, [None], outgroup="outgroup"), [4])
        self.assertEqual(med_nodes(self.alignment, outgroup="outgroup"), 4)

    def test_m_d_and_M_change_the_answer_as_they_change_run_meds(self):
        # Two groups of four set apart by the third column; one genome of each has a G in the sixth.
        #   as it is:  both columns split at once, into groups of 1, 3, 1 and 3: none of four, so one node
        #   m = 0.9:   the sixth column (entropy 0.81) does not split, and the two groups of four are nodes
        #   d = 1:     the third column splits alone, and neither group of four can be split further
        #   M = 3:     the two groups of three are nodes; M = 1: all four groups
        genomes = {f"g{i}": "TT" + ("A" if i < 4 else "C") + "TT" + ("G" if i % 4 == 0 else "A") + "TT"
                   for i in range(8)}
        alignment = write_alignment(self.folder / "settings.fasta", genomes)
        for settings, nodes in (({}, 1), ({"m": 0.9}, 2), ({"d": 1}, 2), ({"M": 3}, 2), ({"M": 1}, 4),
                                ({"m": 0.9, "M": 1}, 2), ({"d": 1, "M": 3}, 2)):
            with self.subTest(settings):
                self.assertEqual(med_rarefaction_counts(alignment, [None], **settings), [nodes])
                self.assertEqual(med_nodes(alignment, **settings), nodes)

    def test_a_genome_run_med_relocates_as_an_outlier_adds_no_node(self):
        # X is a group B genome with a base of its own in group A's column: alone after the first split, so
        # run_med moves it to the nearest node. The count needs no such step.
        with_outlier = {**CORE, "X": "CTTTTGTTTTTTTTTT"}
        alignment = write_alignment(self.folder / "outlier.fasta", with_outlier)
        self.assertEqual(med_rarefaction_counts(alignment, [None, [GENE_A]], outgroup="outgroup"), [4, 3])
        self.assertEqual(med_nodes(alignment, outgroup="outgroup"), 4)
        gene_a = write_alignment(self.folder / "geneA.fasta", columns_of(with_outlier, [GENE_A]))
        self.assertEqual(med_nodes(gene_a, outgroup="outgroup"), 3)

    def test_a_subset_is_the_variable_columns_from_the_start_of_a_range_to_before_its_end(self):
        # Columns are counted from 0. The alignment's variable columns are 0, 5, 10 and 15, one for each group.
        for ranges, nodes in (([(0, 1)], 2),    # the alignment's first column: group A and the others
                              ([(1, 5)], 1),    # between geneA's two variable columns, with neither
                              ([(5, 6)], 2),
                              ([(0, 6)], 3),
                              ([(6, 10)], 1),   # geneB ends before geneC's first column
                              ([(6, 11)], 2),
                              ([(10, 11)], 2),
                              ([(11, 15)], 1),
                              ([(15, 16)], 2),  # the alignment's last column
                              ([(10, 16)], 3),
                              ([(1, 5), (6, 10), (11, 15)], 1),
                              ([(0, 6), (10, 16)], 4),
                              ([(0, 16)], 4)):
            with self.subTest(ranges=ranges):
                self.assertEqual(med_rarefaction_counts(self.alignment, [ranges], outgroup="outgroup"), [nodes])

    def test_a_subset_gives_the_nodes_run_med_finds_on_its_columns_alone(self):
        subsets = [[GENE_A], [GENE_C], [GENE_A, GENE_B], [GENE_B, GENE_C], [GENE_A, GENE_C],
                   [GENE_A, GENE_B, GENE_C], [(0, 1)], [(5, 11)], [(3, 8), (13, 16)]]
        counts = med_rarefaction_counts(self.alignment, subsets, outgroup="outgroup")
        for ranges, count in zip(subsets, counts):
            with self.subTest(ranges=ranges):
                part = write_alignment(self.folder / "part.fasta", columns_of(CORE, ranges))
                self.assertEqual(count, med_nodes(part, outgroup="outgroup"))
        self.assertEqual(counts, [3, 3, 3, 3, 4, 4, 2, 3, 3])

    def test_the_ranges_can_be_the_gene_coordinates_step_7_reads(self):
        header = self.folder / "core_alignment_header.embl"
        header.write_text(CORE_HEADER)
        genes = load_gene_coordinates(header)
        self.assertEqual(genes, [("geneA.aln", *GENE_A), ("geneB.aln", *GENE_B), ("geneC.aln", *GENE_C)])
        one_gene_each = [[(start, end)] for _, start, end in genes]
        self.assertEqual(med_rarefaction_counts(self.alignment, one_gene_each, outgroup="outgroup"), [3, 1, 3])

    def test_there_is_one_answer_for_each_subset_in_the_order_given(self):
        subsets = [[GENE_C], [GENE_B], None, [GENE_A, GENE_B], [GENE_B], [(0, 1)], None]
        self.assertEqual(med_rarefaction_counts(self.alignment, subsets, outgroup="outgroup"), [3, 1, 4, 3, 1, 2, 4])
        self.assertEqual(med_rarefaction_counts(self.alignment, [], outgroup="outgroup"), [])

    def test_columns_keep_the_alignments_order_whatever_order_the_ranges_come_in(self):
        # Four columns of the same entropy, and MED splits on the first three. Those are geneX's, which all
        # set the same two groups of four apart. geneY's column cuts across both: put first, it would split
        # the genomes into four groups of two, none large enough for a node, and the answer would be one.
        genomes = {f"g{i}": ("AAA" if i < 4 else "CCC") + "T" + ("A" if i % 4 < 2 else "C") + "T" for i in range(8)}
        alignment = write_alignment(self.folder / "ties.fasta", genomes)
        gene_x, gene_y = (0, 4), (4, 6)
        self.assertEqual(med_rarefaction_counts(alignment, [None, [gene_x, gene_y], [gene_y, gene_x]]), [2, 2, 2])
        y_first = {name: sequence[4:6] + sequence[0:4] for name, sequence in genomes.items()}
        self.assertEqual(med_nodes(write_alignment(self.folder / "y_first.fasta", y_first)), 1)

    def test_the_outgroup_is_left_out_as_run_med_leaves_it_out(self):
        # Four genomes of one kind, three of another, and an outgroup that looks like the three. Without it
        # the three are fewer than a node needs, so there is one node; counted in, there would be two.
        genomes = {"outgroup": "CT", **{f"a{i}": "AT" for i in range(4)}, **{f"b{i}": "CT" for i in range(3)}}
        alignment = write_alignment(self.folder / "rooted.fasta", genomes)
        self.assertEqual(med_rarefaction_counts(alignment, [None, [(0, 1)]], outgroup="outgroup"), [1, 1])
        self.assertEqual(med_nodes(alignment, outgroup="outgroup"), 1)
        # With no outgroup named every genome counts, here as there.
        self.assertEqual(med_rarefaction_counts(alignment, [None, [(0, 1)]]), [2, 2])
        self.assertEqual(med_nodes(alignment), 2)
        # The outgroup is matched as step 4 matches it: by its accession inside the record's name.
        renamed = {"GCF_000009999.1_outgroup" if name == "outgroup" else name: sequence
                   for name, sequence in genomes.items()}
        by_accession = write_alignment(self.folder / "accession.fasta", renamed)
        self.assertEqual(med_rarefaction_counts(by_accession, [None], outgroup="GCF_000009999.1"), [1])
        self.assertEqual(med_nodes(by_accession, outgroup="GCF_000009999.1"), 1)

    def test_fewer_genomes_than_a_node_needs_are_refused_as_run_med_refuses_them(self):
        few = write_alignment(self.folder / "few.fasta", {"outgroup": "TT", "a": "AT", "b": "CT", "c": "AT"})
        for subsets in ([None], [[(0, 1)]]):
            with self.subTest(subsets=subsets), self.assertRaisesRegex(ValueError, "fewer than M"):
                med_rarefaction_counts(few, subsets, outgroup="outgroup")
        with self.assertRaisesRegex(ValueError, "fewer than M"):
            med_nodes(few, outgroup="outgroup")
        self.assertEqual(med_rarefaction_counts(few, [None], outgroup="outgroup", M=3), [1])

    def test_without_M_a_node_needs_four_genomes_as_for_run_med(self):
        # Groups of four, four and three genomes: the three are too few for a node of their own.
        genomes = {**{f"a{i}": "AT" for i in range(4)}, **{f"b{i}": "CT" for i in range(4)},
                   **{f"c{i}": "GT" for i in range(3)}}
        alignment = write_alignment(self.folder / "sizes.fasta", genomes)
        self.assertEqual(med_rarefaction_counts(alignment, [None, [(0, 1)]]), [2, 2])
        self.assertEqual(med_nodes(alignment), 2)
        self.assertEqual([med_rarefaction_counts(alignment, [None], M=M) for M in (3, 4, 5)], [[3], [2], [1]])

    def test_with_tens_of_thousands_of_genomes_a_node_needs_more_of_them_as_for_run_med(self):
        # max(4, round(N / 5000)) genomes: five for these 25,000, so the four with a G are no node.
        genomes = {"outgroup": "T", **{f"a{i}": "A" for i in range(12498)}, **{f"c{i}": "C" for i in range(12498)},
                   **{f"g{i}": "G" for i in range(4)}}
        alignment = write_alignment(self.folder / "many.fasta", genomes)
        self.assertEqual(med_rarefaction_counts(alignment, [None], outgroup="outgroup"), [2])
        self.assertEqual(med_nodes(alignment, outgroup="outgroup"), 2)
        self.assertEqual(med_rarefaction_counts(alignment, [None], outgroup="outgroup", M=4), [3])

    def test_the_alignment_is_read_once_for_all_the_subsets_and_nothing_is_written(self):
        # A rarefaction asks for hundreds of subsets of an alignment of megabases.
        with mock.patch("steps.med.read_variable_columns", wraps=read_variable_columns) as read:
            med_rarefaction_counts(self.alignment, [None, [GENE_A], [GENE_C], [GENE_A, GENE_C]], outgroup="outgroup")
        read.assert_called_once()
        self.assertEqual([path.name for path in self.folder.iterdir()], ["core.fasta"])

    def test_genomes_that_differ_in_no_column_are_one_node_for_run_med_as_well(self):
        # The rarefaction gives one node where no genome differs: on a gene such as geneB, and on a whole
        # alignment without a variable column. run_med has to agree on the latter.
        same = write_alignment(self.folder / "same.fasta", {f"g{i}": "ACGTAC" for i in range(5)})
        self.assertEqual(med_rarefaction_counts(same, [None, [(0, 3)]]), [1, 1])
        self.assertEqual(med_nodes(same), 1)


class MedRarefactionRowsTest(unittest.TestCase):
    """pipeline._med_rarefaction: MED's number of nodes for the gene subsets step 7 drew, as rows for the store
    of replicates."""

    DRAWN = ("file,gene_count,trial,alignment_bp,genes,sampled_from\n"
             "sim_species_g1_t1,1,1,6,geneA.aln,3\n"
             "sim_species_g1_t2,1,2,4,geneB.aln,3\n"
             "sim_species_g1_t3,1,3,6,geneC.aln,3\n"
             "sim_species_g2_t1,2,1,12,geneA.aln;geneC.aln,3\n"
             "sim_species_g2_t2,2,2,10,geneA.aln;geneB.aln,3\n")
    WHOLE = "full_core_genome,3,,16,all,3\n"

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.alignment = write_alignment(self.folder / "core_gene_alignment_sorted.fasta", CORE)
        self.header = self.folder / "core_alignment_header.embl"
        self.header.write_text(CORE_HEADER)
        self.manifest = self.folder / "rarefaction_genes.csv"  # as step 7 writes it
        self.manifest.write_text(self.DRAWN + self.WHOLE)

    def med_rows(self, outgroup="outgroup"):
        """The rows for the manifest as it is now, and what was printed on the way."""
        said = io.StringIO()
        with contextlib.redirect_stdout(said):
            found = pipeline._med_rarefaction(str(self.alignment), str(self.header), str(self.manifest), outgroup)
        return found, said.getvalue()

    def test_there_is_a_row_for_every_drawn_subset_and_one_for_the_whole_core_genome(self):
        found, _ = self.med_rows()
        self.assertEqual([(row["file"], row["level"], row["gene_count"], row["trial"], row["alignment_bp"],
                           row["ecotype_count"]) for row in found],
                         [("sim_species_g1_t1", "1", 1, 1, 6, 3), ("sim_species_g1_t2", "1", 1, 2, 4, 1),
                          ("sim_species_g1_t3", "1", 1, 3, 6, 3), ("sim_species_g2_t1", "2", 2, 1, 12, 4),
                          ("sim_species_g2_t2", "2", 2, 2, 10, 3),
                          # MED has no random element: the whole core genome has one answer, not one per run.
                          ("full_core_genome_t1", ALL_GENES, 3, 1, 16, 4)])

    def test_the_rows_are_those_of_another_method_for_the_same_replicates(self):
        found, _ = self.med_rows()
        plan = replicate_plan(read_manifest(self.manifest), 1)
        self.assertEqual(found, other_method_rows("med", zip(plan, [3, 1, 3, 4, 3, 4])))
        self.assertEqual({row["method"] for row in found}, {"med"})
        self.assertEqual({row["ecotypes"] for row in found}, {None})  # a number of nodes, not their members

    def test_the_genes_of_a_subset_are_the_names_its_row_joins_with_semicolons(self):
        # Without the whole core genome (--no-full-core) a subset of all three genes is a level as any other.
        self.manifest.write_text("file,gene_count,trial,alignment_bp,genes,sampled_from\n"
                                 "sim_species_g2_t1,2,1,10,geneB.aln;geneC.aln,3\n"
                                 "sim_species_g2_t2,2,2,12,geneC.aln;geneA.aln,3\n"
                                 "sim_species_g3_t1,3,1,16,geneA.aln;geneB.aln;geneC.aln,3\n")
        found, said = self.med_rows()
        self.assertEqual([(row["file"], row["ecotype_count"]) for row in found],
                         [("sim_species_g2_t1", 3), ("sim_species_g2_t2", 4), ("sim_species_g3_t1", 4)])
        self.assertNotIn("whole core genome", said)

    def test_a_drawn_level_of_every_gene_is_left_to_the_whole_core_genome(self):
        # As among EcoSim's replicates: all three genes, drawn without replacement, are the whole core genome.
        self.manifest.write_text(self.DRAWN + "sim_species_g3_t1,3,1,16,geneA.aln;geneB.aln;geneC.aln,3\n"
                                 + self.WHOLE)
        found, _ = self.med_rows()
        self.assertEqual([row["level"] for row in found], ["1", "1", "1", "2", "2", ALL_GENES])

    def test_it_says_what_each_gene_number_gave(self):
        _, said = self.med_rows()
        self.assertEqual(said, "MED on the same gene subsets:\n"
                               "  1 gene: 3 replicates, clusters 3 x2, 1 x1; mode 3\n"
                               "  2 genes: 2 replicates, clusters 3 x1, 4 x1; mode 3\n"
                               "  whole core genome (3 genes): 1 replicate, clusters 4 x1; mode 4\n")

    def test_each_subsets_number_is_run_meds_on_the_fasta_step_7_can_write_of_its_genes(self):
        # With --per-replicate-trees step 7 writes each subset's genes as an alignment of its own: here twelve
        # draws of two of the three genes, and the whole core genome.
        fastas = self.folder / "rarefaction_fastas"
        with contextlib.redirect_stdout(io.StringIO()):
            create_rarefaction_fastas(str(self.alignment), str(fastas), gene_header=str(self.header), gene_counts=[2],
                                      trials_per_count=12, manifest_path=str(self.manifest))
        found, _ = self.med_rows()
        self.assertEqual([row["level"] for row in found], ["2"] * 12 + [ALL_GENES])
        for row in found:
            name = "full_core_genome" if row["level"] == ALL_GENES else row["file"]
            with self.subTest(name):
                self.assertEqual(row["ecotype_count"], med_nodes(fastas / f"{name}.fasta", outgroup="outgroup"))
        # Which genes were drawn matters to MED: geneA with geneC sets all four groups apart, another pair three.
        self.assertEqual({row["ecotype_count"] for row in found[:-1]}, {3, 4})

    def test_the_outgroup_is_left_out(self):
        # Four genomes of one kind, three of another, and an outgroup that looks like the three: counted in,
        # there would be two groups of four and so two nodes.
        write_alignment(self.alignment, {"outgroup": "CT", **{f"a{i}": "AT" for i in range(4)},
                                         **{f"b{i}": "CT" for i in range(3)}})
        self.header.write_text("FT   feature         1..1\nFT                   /label=geneA.aln\n"
                               "FT   feature         2..2\nFT                   /label=geneB.aln\n")
        self.manifest.write_text("file,gene_count,trial,alignment_bp,genes,sampled_from\n"
                                 "sim_species_g1_t1,1,1,1,geneA.aln,2\nfull_core_genome,2,,2,all,2\n")
        self.assertEqual([row["ecotype_count"] for row in self.med_rows()[0]], [1, 1])
        self.assertEqual([row["ecotype_count"] for row in self.med_rows(outgroup=None)[0]], [2, 2])

    def test_without_the_gene_coordinates_it_raises_and_names_them(self):
        # A start at step 8 looks for them beside the alignment, which a finished run may have deleted.
        for header in (None, ""):
            with self.subTest(header=header), self.assertRaisesRegex(FileNotFoundError, "gene coordinates"):
                pipeline._med_rarefaction(str(self.alignment), header, str(self.manifest), "outgroup")

    def test_a_header_that_names_a_gene_twice_is_refused(self):
        # A subset's row gives only names, and this name would stand for two places in the alignment.
        self.header.write_text(CORE_HEADER.replace("geneC.aln", "geneA.aln"))
        with self.assertRaisesRegex(ValueError, "names a gene twice"):
            self.med_rows()

    def test_a_header_of_another_alignment_is_refused(self):
        # Step 7 refuses a header whose genes do not tile the alignment: it is another Panaroo run's. A start
        # at step 8 reads the header again, and with the same names at other places MED would be counted on
        # columns that are not the subsets' genes.
        self.header.write_text("FT   feature         1..2\nFT                   /label=geneA.aln\n"
                               "FT   feature         3..4\nFT                   /label=geneB.aln\n"
                               "FT   feature         5..8\nFT                   /label=geneC.aln\n")
        with self.assertRaises(ValueError):
            self.med_rows()


class AlignmentRarefactionTest(unittest.TestCase):
    """pipeline._alignment_rarefaction, which the rarefactions of MED and of fastbaps share: it asks a method for
    its number of clusters on the columns of every gene subset step 7 drew, and makes the store's rows of the
    answers. The method here is a stand-in that keeps what it was asked.

    The header is read again long after step 7 drew the subsets, and a manifest row gives only gene names: a
    header that is not the one the subsets were drawn with is refused before the method is asked, as its
    columns would be other genes'."""

    DRAWN, WHOLE = MedRarefactionRowsTest.DRAWN, MedRarefactionRowsTest.WHOLE
    FEATURE = "FT   feature         {}..{}\nFT                   /label={}\n"

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.alignment = write_alignment(self.folder / "core_gene_alignment_sorted.fasta", CORE)
        self.header = self.folder / "core_alignment_header.embl"
        self.header.write_text(CORE_HEADER)
        self.manifest = self.folder / "rarefaction_genes.csv"  # as step 7 writes it
        self.manifest.write_text(self.DRAWN + self.WHOLE)
        self.asked = []  # what the method was asked: a list of column ranges for each time it was called

    def rarefy(self, answers=(3, 1, 3, 4, 3, 4), method="fastbaps", name="fastbaps"):
        """The rows for the manifest as it is now, from a method that gives these answers, and what was printed."""
        def count(column_ranges):
            self.asked.append(column_ranges)
            return list(answers)

        said = io.StringIO()
        with contextlib.redirect_stdout(said):
            rows = pipeline._alignment_rarefaction(method, name, count, str(self.alignment), str(self.header),
                                                   str(self.manifest))
        return rows, said.getvalue()

    def assert_refused(self, problem):
        """Asserts that the files as they are now are refused with a message that holds `problem`, and that the
        method is not asked first: fastbaps would start R, and its numbers would be those of other columns."""
        with self.assertRaisesRegex(ValueError, re.escape(problem)):
            self.rarefy()
        self.assertEqual(self.asked, [])

    def test_the_method_is_asked_once_for_the_columns_of_each_subsets_genes(self):
        self.rarefy()
        self.assertEqual(len(self.asked), 1)  # fastbaps starts R each time it is asked
        # A list of (start, end) for each drawn subset, in the manifest's order, and None, every column, for
        # the whole core genome.
        self.assertEqual([ranges and sorted(ranges) for ranges in self.asked[0]],
                         [[GENE_A], [GENE_B], [GENE_C], [GENE_A, GENE_C], [GENE_A, GENE_B], None])

    def test_the_rows_carry_the_method_and_what_the_manifest_states_of_each_subset(self):
        rows, _ = self.rarefy(answers=(11, 12, 13, 14, 15, 16))
        self.assertEqual([(row["method"], row["file"], row["level"], row["gene_count"], row["trial"],
                           row["alignment_bp"], row["ecotype_count"]) for row in rows],
                         [("fastbaps", "sim_species_g1_t1", "1", 1, 1, 6, 11),
                          ("fastbaps", "sim_species_g1_t2", "1", 1, 2, 4, 12),
                          ("fastbaps", "sim_species_g1_t3", "1", 1, 3, 6, 13),
                          ("fastbaps", "sim_species_g2_t1", "2", 2, 1, 12, 14),
                          ("fastbaps", "sim_species_g2_t2", "2", 2, 2, 10, 15),
                          # One answer for the whole core genome, under the name of its first run.
                          ("fastbaps", "full_core_genome_t1", ALL_GENES, 3, 1, 16, 16)])
        plan = replicate_plan(read_manifest(self.manifest), 1)
        self.assertEqual(rows, other_method_rows("fastbaps", zip(plan, (11, 12, 13, 14, 15, 16))))

    def test_what_each_gene_number_gave_is_printed_under_the_name_given_for_the_method(self):
        _, said = self.rarefy(method="fastbaps", name="fastbaps (BAPS)")
        self.assertEqual(said, "fastbaps (BAPS) on the same gene subsets:\n"
                               "  1 gene: 3 replicates, clusters 3 x2, 1 x1; mode 3\n"
                               "  2 genes: 2 replicates, clusters 3 x1, 4 x1; mode 3\n"
                               "  whole core genome (3 genes): 1 replicate, clusters 4 x1; mode 4\n")

    def test_a_subset_the_method_has_no_number_for_keeps_its_row_without_one(self):
        # fastbaps_rarefaction gives None for a subset fastbaps cannot be run on.
        rows, said = self.rarefy(answers=(3, None, 3, 4, None, 4))
        self.assertEqual([(row["file"], row["ecotype_count"]) for row in rows],
                         [("sim_species_g1_t1", 3), ("sim_species_g1_t2", None), ("sim_species_g1_t3", 3),
                          ("sim_species_g2_t1", 4), ("sim_species_g2_t2", None), ("full_core_genome_t1", 4)])
        self.assertIn("  1 gene: 2 replicates, clusters 3 x2; mode 3; 1 without a result\n", said)

    def test_a_gene_of_a_subset_that_the_header_does_not_name_is_refused(self):
        # Panaroo numbers the genes it cannot name, and not the same way from one run to the next.
        self.header.write_text(CORE_HEADER.replace("geneC.aln", "group_77.aln"))
        self.assert_refused("core_alignment_header.embl does not name geneC.aln, a gene of sim_species_g1_t3")

    def test_a_header_whose_genes_do_not_tile_the_alignment_is_refused(self):
        # The alignment has 16 columns. In the first header every gene a subset names is where it was drawn
        # and as long, so nothing but the alignment's own length gives the header away.
        for problem, genes in (("a gene beyond the alignment's end", [(1, 6, "geneA.aln"), (7, 10, "geneB.aln"),
                                                                      (11, 16, "geneC.aln"), (17, 20, "geneD.aln")]),
                               ("the last gene ends before the alignment", [(1, 6, "geneA.aln"), (7, 10, "geneB.aln"),
                                                                             (11, 15, "geneC.aln")]),
                               ("a column between two genes", [(1, 6, "geneA.aln"), (8, 10, "geneB.aln"),
                                                               (11, 16, "geneC.aln")]),
                               ("a column in two genes", [(1, 6, "geneA.aln"), (6, 10, "geneB.aln"),
                                                          (11, 16, "geneC.aln")]),
                               ("no gene at the first column", [(2, 6, "geneA.aln"), (7, 10, "geneB.aln"),
                                                                (11, 16, "geneC.aln")]),
                               ("no gene at all", [])):
            with self.subTest(problem):
                self.header.write_text("".join(self.FEATURE.format(*gene) for gene in genes))
                self.assert_refused("Genes in core_alignment_header.embl do not tile the 16 bp alignment")

    def test_genes_that_are_not_as_long_as_the_manifest_states_are_refused(self):
        # The same names at other places. This header tiles the alignment, so only the lengths tell that it is
        # not the one the subsets were drawn with: geneA has 4 columns in it, and 6 where it was drawn.
        self.header.write_text("".join(self.FEATURE.format(*gene) for gene in (
            (1, 4, "geneA.aln"), (5, 10, "geneB.aln"), (11, 16, "geneC.aln"))))
        self.assert_refused("the genes of sim_species_g1_t1 are 4 bp long in core_alignment_header.embl and 6 bp in "
                            "the list of gene subsets")

    def test_a_manifest_of_other_lengths_than_the_headers_is_refused(self):
        # And the other way round: the header is the alignment's, the list of gene subsets another run's.
        self.manifest.write_text(self.DRAWN.replace("sim_species_g2_t2,2,2,10,", "sim_species_g2_t2,2,2,11,")
                                 + self.WHOLE)
        self.assert_refused("the genes of sim_species_g2_t2 are 10 bp long in core_alignment_header.embl and 11 bp "
                            "in the list of gene subsets")

    def test_an_alignment_without_a_sequence_is_refused(self):
        self.alignment.write_text("")
        self.assert_refused(f"{self.alignment} holds no sequence")


class MedInStep8Test(unittest.TestCase):
    """Step 8 on the shared tree with MED asked for, EcoSim stood in for: MED's numbers for the same gene
    subsets join EcoSim's replicates."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        results = self.base / "output_roary" / "results"
        results.mkdir(parents=True)
        self.alignment = results / "core_gene_alignment.aln"
        self.header = results / "core_alignment_header.embl"
        self.header.write_text(CORE_HEADER)
        tree_rdy = self.base / "pipeline_temp_core_gene_alignment" / "tree_rdy_fastas"
        self.sorted = tree_rdy / "core_gene_alignment_sorted.fasta"
        self.rooted = self.base / "rerooted_trees" / "core_gene_alignment.nwk"
        tree_rdy.mkdir(parents=True)
        self.rooted.parent.mkdir()
        self.write_genomes(CORE)
        self.out = self.base / "ecosim_output_core_gene_alignment"
        self.jar = self.base / "ecosim.jar"
        self.jar.write_text("")

    def write_genomes(self, sequences):
        """The core alignment of these genomes, and what steps 4-6 leave behind for it: the sorted alignment
        and the rooted tree."""
        write_alignment(self.alignment, sequences)
        write_alignment(self.sorted, sequences)
        ingroup = ",".join(f"{name}:0.1" for name in sequences if name != "outgroup")
        self.rooted.write_text(f"(outgroup:1.0,({ingroup}):0.5);\n")

    def run_steps(self, start_step, stop_step=8, **ecosim):
        """Runs these steps with MED asked for; returns what they printed and what they warned of.
        ecosim: handed to the stand-in for EcoSim (ecotypes=...: what its runs answer)."""
        said, warned = io.StringIO(), io.StringIO()
        with mock.patch.object(pipeline, "ECOSIM_JAR", str(self.jar)), fake_ecosim(**ecosim), \
                contextlib.redirect_stdout(said), contextlib.redirect_stderr(warned):
            pipeline.run_tree_pipeline(str(self.alignment), start_step, "outgroup", str(self.base), threads=1,
                                       stop_step=stop_step, gene_counts=[1, 2], replicates=3, med=True)
        return said.getvalue(), warned.getvalue()

    def stored(self, method):
        return [row for row in read_store(self.out / STORE) if row["method"] == method]

    def test_meds_number_for_every_gene_subset_is_stored_beside_ecosims_replicates(self):
        said, warned = self.run_steps(7)
        self.assertEqual(warned, "")
        self.assertIn("MED on the same gene subsets:", said)
        manifest = read_manifest(self.out / "rarefaction_genes.csv")
        self.assertEqual(len(manifest), 7)  # three subsets of one gene, three of two, and the whole core genome
        self.assertEqual([(row["file"], row["ecotype_count"]) for row in self.stored("med")],
                         [("full_core_genome_t1" if row["genes"] == "all" else row["file"], CORE_NODES[row["genes"]])
                          for row in manifest])
        # EcoSim's replicates stay as they were: the whole core genome as often as a gene number, one chosen.
        ecosim = self.stored("ecosim")
        self.assertEqual([row["level"] for row in ecosim], ["1"] * 3 + ["2"] * 3 + [ALL_GENES] * 3)
        self.assertEqual([row["chosen"] for row in ecosim].count(True), 1)

    def test_meds_numbers_are_in_step_9s_table_of_every_replicate(self):
        self.run_steps(7, stop_step=9)
        with open(self.out / COUNTS_TABLE, newline="") as handle:
            table = [row for row in csv.DictReader(handle) if row["method"] == "med"]
        self.assertEqual([(row["level"], row["ecotype_count"]) for row in table],
                         [(row["level"], str(row["ecotype_count"])) for row in self.stored("med")])
        self.assertEqual((table[-1]["level"], table[-1]["file"], table[-1]["ecotype_count"]),
                         (ALL_GENES, "full_core_genome_t1", "4"))

    def test_the_outgroup_is_left_out_of_meds_numbers(self):
        # Three more genomes, with the outgroup's bases in geneB. Too few for a node of their own, they stay
        # with the genomes around them; counted in, the outgroup would make them four, and a node more.
        self.write_genomes({**CORE, **{f"E{i}": CORE["outgroup"] for i in range(3)}})
        self.run_steps(7)
        manifest = read_manifest(self.out / "rarefaction_genes.csv")
        self.assertEqual([row["ecotype_count"] for row in self.stored("med")],
                         [CORE_NODES[row["genes"]] for row in manifest])
        with_outgroup = med_rarefaction_counts(self.sorted, [None, [GENE_B]])
        self.assertEqual(with_outgroup, [CORE_NODES["all"] + 1, CORE_NODES["geneB.aln"] + 1])

    def test_a_start_at_step_8_finds_the_gene_coordinates_beside_the_alignment(self):
        self.run_steps(7, stop_step=7)
        _, warned = self.run_steps(8)
        self.assertEqual(warned, "")
        self.assertEqual(len(self.stored("med")), 7)

    def test_a_start_at_step_8_without_the_gene_coordinates_is_refused_before_anything_runs(self):
        self.run_steps(7, stop_step=7)
        self.header.unlink()
        with self.assertRaises(SystemExit) as stopped:
            self.run_steps(8)
        self.assertEqual(stopped.exception.code, 1)
        self.assertEqual(self.stored("ecosim"), [])  # no replicate was run

    def test_without_the_gene_coordinates_meds_rarefaction_only_warns(self):
        # A start without them is refused (above). Here they go while EcoSim's replicates run, so it is
        # step 8's own check, after the replicates, that finds them gone.
        self.run_steps(7, stop_step=7)

        def losing(length, names):
            self.header.unlink(missing_ok=True)
            return [names[:1], names[1:]]

        _, warned = self.run_steps(8, ecotypes=losing)
        self.assertIn("Warning: the rarefaction of MED failed: the gene coordinates", warned)
        self.assertNotIn("Warning: MED failed", warned)  # MED did not
        self.assertEqual(self.stored("med"), [])
        # MED itself has run, and EcoSim's replicates and the species' result are saved as without MED.
        self.assertTrue((self.base / "med_output_core_gene_alignment" / "ecotype_membership.csv").exists())
        self.assertEqual(len(self.stored("ecosim")), 9)
        self.assertTrue((self.out / FULL_CORE_XML).exists())


# Five genomes and the downloaded outgroup over three genes, as step 4 leaves a core alignment: the outgroup first.
#   first gene   columns 0-3    g1 and g2 have a G in its first column, g5 a T in its last;
#                               in its second column the outgroup alone differs
#   middle gene  columns 4-6    the same in the five genomes; the outgroup alone differs, in its middle column
#   last gene    columns 7-11   g3 has a G in its first column, g1 and g4 a T in its third, g4 and g5 a G in its last
# The five differ among themselves in columns 0, 3, 7, 9 and 11, which are the sites 1 to 5 that R is given.
# A gene off by one column at either end gains or loses a site.
FEW = {"outgroup": "AGCA" "TGT" "ACACA",
       "g1": "GCCA" "TTT" "ACTCA",
       "g2": "GCCA" "TTT" "ACACA",
       "g3": "ACCA" "TTT" "GCACA",
       "g4": "ACCA" "TTT" "ACTCG",
       "g5": "ACCT" "TTT" "ACACG"}
FIRST_GENE, MIDDLE_GENE, LAST_GENE = (0, 4), (4, 7), (7, 12)  # as steps.rarefaction.load_gene_coordinates gives them


class FakeR:
    """Stands in for steps.delimitation._run where fastbaps_rarefaction starts R. As the R script does, it takes
    the last three arguments for the FASTA of the variable sites, the file with a line for each gene subset and
    the table to write. It keeps what the first two held, and answers 2 for every line, or with the answers it
    was made with, one for each line in turn. With `fails` it then ends as _run ends for an R that failed."""

    def __init__(self, *answers, fails=None):
        self.answers = answers
        self.fails = fails
        self.commands = []
        self.paths = ()

    def __call__(self, cmd, **kwargs):
        self.commands.append(cmd)
        self.paths = sites, wanted, table = [Path(path) for path in cmd[-3:]]
        self.sites = sites.read_text()
        self.lines = wanted.read_text().splitlines()  # as R's readLines: a line for each subset, an empty one too
        answers = self.answers or ["2"] * len(self.lines)
        table.write_text("replicate,clusters\n" + "".join(f"{n},{answer}\n" for n, answer in enumerate(answers, 1)))
        if self.fails:
            raise RuntimeError(self.fails)

    def left_behind(self):
        """Which of the three files are still there, by name."""
        return [path.name for path in self.paths if path.exists()]


def r_must_not_start(cmd, **kwargs):
    raise AssertionError(f"R was started: {cmd[0]} ... {cmd[-3:]}")


class FastbapsRarefactionTest(unittest.TestCase):
    """steps.delimitation.fastbaps_rarefaction with R stood in for: what R is given to read, how its answers are
    read, and what is left in the results folder."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.alignment = write_alignment(self.folder / "core.fasta", FEW)
        # Not there yet: a run that starts at step 8 has not run fastbaps itself, which makes the folder.
        self.out = self.folder / "delimitation"

    def ask(self, column_ranges, r=None, alignment=None, outgroup="outgroup"):
        """fastbaps_rarefaction with r (a FakeR) in R's place; returns (its answers, r)."""
        r = r or FakeR()
        with mock.patch.object(delimitation, "_run", r):
            return fastbaps_rarefaction(alignment or self.alignment, column_ranges, self.out, outgroup), r

    def files_in_the_folder(self):
        return sorted(str(path.relative_to(self.folder)) for path in self.folder.rglob("*") if path.is_file())

    def test_r_is_given_the_ingroup_and_only_the_columns_that_vary_among_it(self):
        _, r = self.ask([None])
        # Not the outgroup, and not columns 1 and 5, where the outgroup alone differs: another species'
        # sequence takes over BAPS's partition (see run_fastbaps).
        self.assertEqual(r.sites, ">g1\nGAATA\n>g2\nGAAAA\n>g3\nAAGAA\n>g4\nAAATG\n>g5\nATAAG\n")

    def test_without_an_outgroup_every_genome_is_read_and_every_column_in_which_one_differs(self):
        # A type strain root is a genome of the species: the pipeline names no outgroup then.
        _, r = self.ask([None, [FIRST_GENE], [MIDDLE_GENE], [LAST_GENE]], outgroup=None)
        self.assertEqual(r.sites, ">outgroup\nAGAGAAA\n>g1\nGCATATA\n>g2\nGCATAAA\n>g3\nACATGAA\n>g4\nACATATG\n"
                                  ">g5\nACTTAAG\n")
        self.assertEqual(r.lines, ["all", "1-3", "4-4", "5-7"])  # columns 0, 1, 3, 5, 7, 9 and 11 are sites 1 to 7

    def test_only_the_genome_named_as_the_outgroup_is_left_out(self):
        # Wherever it is in the alignment and whatever follows its name there. A genome whose name only begins
        # like the outgroup's is one of the ingroup, as it is for run_fastbaps.
        alignment = self.folder / "names.fasta"
        alignment.write_text(">g1\nAC\n>outgroup Listeria innocua\nTT\n>outgroup2\nAG\n>g2 a description\nAG\n")
        _, r = self.ask([None], alignment=alignment)
        self.assertEqual(r.sites, ">g1\nC\n>outgroup2\nG\n>g2\nG\n")
        _, r = self.ask([None], alignment=alignment, outgroup="g2")
        self.assertEqual(r.sites, ">g1\nAC\n>outgroup\nTT\n>outgroup2\nAG\n")

    def test_each_subset_is_a_line_of_the_sites_inside_its_genes(self):
        # Sites are counted from 1, and a span names its first and its last site. A range of columns runs from
        # its start to before its end, both counted from 0: columns 0, 3, 7, 9 and 11 are sites 1 to 5.
        asked = (([FIRST_GENE], "1-2"),
                 ([MIDDLE_GENE], ""),  # no genome of the ingroup differs in it: an empty line
                 ([LAST_GENE], "3-5"),
                 ([FIRST_GENE, LAST_GENE], "1-2;3-5"),
                 ([FIRST_GENE, MIDDLE_GENE], "1-2"),
                 ([FIRST_GENE, MIDDLE_GENE, LAST_GENE], "1-2;3-5"),
                 (None, "all"),  # every column
                 ([(0, 1)], "1-1"), ([(1, 3)], ""), ([(3, 4)], "2-2"), ([(4, 7)], ""), ([(7, 8)], "3-3"),
                 ([(8, 9)], ""), ([(9, 10)], "4-4"), ([(10, 11)], ""), ([(11, 12)], "5-5"),
                 ([(1, 11)], "2-4"), ([(0, 12)], "1-5"),
                 ([MIDDLE_GENE], ""))  # the last line as well
        _, r = self.ask([ranges for ranges, _ in asked])
        self.assertEqual(r.lines, [line for _, line in asked])

    def test_the_spans_follow_the_alignment_whatever_order_the_genes_come_in(self):
        # A row of rarefaction_genes.csv names its genes in the order of their names, not of their places.
        _, r = self.ask([[LAST_GENE, FIRST_GENE], [LAST_GENE, MIDDLE_GENE, FIRST_GENE], [(9, 12), (0, 1), (3, 8)]])
        self.assertEqual(r.lines, ["1-2;3-5", "1-2;3-5", "1-1;2-3;4-5"])

    def test_r_is_started_once_for_all_the_subsets_with_the_rarefactions_script(self):
        # A rarefaction asks for hundreds of subsets, and R takes seconds to start.
        _, r = self.ask([None, [FIRST_GENE], [LAST_GENE], [MIDDLE_GENE]] * 50)
        self.assertEqual(len(r.commands), 1)
        self.assertEqual(r.commands[0][:3], ["Rscript", "-e", delimitation.FASTBAPS_RAREFACTION_R])
        self.assertEqual(r.lines, ["all", "1-2", "3-5", ""] * 50)

    def test_rs_answers_are_the_numbers_of_the_subsets_in_turn(self):
        answers, _ = self.ask([[FIRST_GENE], [LAST_GENE], None, [MIDDLE_GENE]], FakeR("2", "3", "12", "1"))
        self.assertEqual(answers, [2, 3, 12, 1])
        # Whole numbers, as EcoSim's numbers of ecotypes are: they go into the store's rows as they are.
        self.assertEqual({type(answer) for answer in answers}, {int})
        self.assertEqual(self.ask([], FakeR())[0], [])

    def test_a_subset_r_has_no_number_for_gets_none(self):
        # The R script answers NA where fastbaps fails on a subset, as it does on a single site.
        answers, _ = self.ask([[FIRST_GENE], [(0, 1)], [(3, 4)], None], FakeR("2", "NA", "", "3"))
        self.assertEqual(answers, [2, None, None, 3])

    def test_where_no_genome_of_the_ingroup_differs_every_answer_is_one_and_r_is_not_started(self):
        # fastbaps has nothing to read there, and R would only fail.
        same = dict.fromkeys(FEW, FEW["g1"])
        for name, sequences in (("no genome differs", same),
                                ("the outgroup alone differs", {**same, "outgroup": FEW["outgroup"]})):
            with self.subTest(name), mock.patch.object(delimitation, "_run", r_must_not_start):
                alignment = write_alignment(self.folder / "same.fasta", sequences)
                subsets = [None, [FIRST_GENE], [LAST_GENE, FIRST_GENE], [MIDDLE_GENE]]
                self.assertEqual(fastbaps_rarefaction(alignment, subsets, self.out, "outgroup"), [1, 1, 1, 1])
                self.assertEqual(fastbaps_rarefaction(alignment, [], self.out, "outgroup"), [])
        # Read as one of the genomes, that outgroup does differ from the others, and R is asked.
        _, r = self.ask([None], alignment=alignment, outgroup=None)
        self.assertEqual((len(r.commands), r.lines), (1, ["all"]))

    def test_an_alignment_without_an_ingroup_genome_is_refused(self):
        root_alone = write_alignment(self.folder / "root.fasta", {"outgroup": FEW["outgroup"]})
        empty = self.folder / "empty.fasta"
        empty.write_text("")
        for alignment in (root_alone, empty):
            with self.subTest(alignment.name), mock.patch.object(delimitation, "_run", r_must_not_start), \
                    self.assertRaisesRegex(ValueError, "no ingroup sequences"):
                fastbaps_rarefaction(alignment, [None, [FIRST_GENE]], self.out, "outgroup")

    def test_what_r_reads_and_writes_is_in_the_folder_given_and_gone_afterwards(self):
        # What run_fastbaps left there after step 6 stays: its clusters are a result, R's work files are not.
        clusters = self.out / "fastbaps" / "fastbaps_clusters.csv"
        clusters.parent.mkdir(parents=True)
        clusters.write_text("genome,cluster\ng1,1\n")
        before = self.files_in_the_folder()
        answers, r = self.ask([[FIRST_GENE], None])
        self.assertEqual(answers, [2, 2])
        self.assertEqual(len(r.paths), 3)
        self.assertEqual([path for path in r.paths if self.out not in path.parents], [])
        self.assertEqual(r.left_behind(), [])
        self.assertEqual(self.files_in_the_folder(), before)
        self.assertEqual(clusters.read_text(), "genome,cluster\ng1,1\n")

    def test_in_a_folder_that_is_not_there_yet_nothing_is_left_either(self):
        self.assertFalse(self.out.exists())
        answers, r = self.ask([[FIRST_GENE], None])
        self.assertEqual((answers, r.left_behind()), ([2, 2], []))
        self.assertEqual(self.files_in_the_folder(), ["core.fasta"])

    def test_a_failure_of_r_reaches_the_caller_and_leaves_none_of_its_files(self):
        # The pipeline warns of it by its message. R may have written a part of its table before it failed.
        clusters = self.out / "fastbaps" / "fastbaps_clusters.csv"
        clusters.parent.mkdir(parents=True)
        clusters.write_text("genome,cluster\ng1,1\n")
        r = FakeR("2", fails="Rscript -e ... failed:\nthere is no package called 'fastbaps'")
        with self.assertRaisesRegex(RuntimeError, "there is no package called 'fastbaps'"):
            self.ask([[FIRST_GENE], None], r)
        self.assertEqual(len(r.paths), 3)
        self.assertEqual(r.left_behind(), [])
        self.assertEqual(self.files_in_the_folder(), ["core.fasta", "delimitation/fastbaps/fastbaps_clusters.csv"])

    def test_answers_for_another_number_of_subsets_than_were_asked_are_refused(self):
        # Taken in turn, they would be given to the wrong subsets.
        for given, said in ((("2", "3"), "2 of 3"), (("2", "3", "4", "5"), "4 of 3")):
            with self.subTest(given=given):
                r = FakeR(*given)
                with self.assertRaisesRegex(RuntimeError, f"fastbaps answered for {said} gene subsets"):
                    self.ask([[FIRST_GENE], [LAST_GENE], None], r)
                self.assertEqual(r.left_behind(), [])


class ToolTest(unittest.TestCase):
    def setUp(self):
        self.dir = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.dir)
        (self.dir / "tree.nwk").write_text(TREE)

    @unittest.skipUnless(shutil.which("TreeCluster.py"), "TreeCluster.py not on PATH")
    def test_treecluster(self):
        same_partition(self, run_treecluster(self.dir / "tree.nwk", self.dir, 0.05, "outgroup"))
        # Thresholds sit side by side: at 0.0001 every tip is its own cluster.
        fine = run_treecluster(self.dir / "tree.nwk", self.dir, 0.0001, "outgroup")
        self.assertEqual(sorted(p.name for p in self.dir.glob("treecluster_*_membership.csv")),
                         ["treecluster_t0.0001_membership.csv", "treecluster_t0.05_membership.csv"])
        self.assertEqual(len(set(load_membership(fine)[1].values())), 12)

    @unittest.skipUnless(shutil.which("mptp"), "mptp not on PATH")
    def test_mptp(self):
        same_partition(self, run_mptp(self.dir / "tree.nwk", self.dir, "outgroup"))

    @unittest.skipUnless(has_fastbaps(), "Rscript with fastbaps not available")
    def test_fastbaps(self):
        rng = random.Random(1)
        seqs = {c: [rng.choice("ACGT") for _ in range(300)] for c in "ABC"}
        with open(self.dir / "aln.fasta", "w") as f:
            for c in "ABC":
                for i in range(4):
                    s = list(seqs[c])
                    s[rng.randrange(300)] = rng.choice("ACGT")  # a little within-clade variation
                    f.write(f">{c}{i}\n{''.join(s)}\n")
        same_partition(self, run_fastbaps(self.dir / "aln.fasta", self.dir))

    @unittest.skipUnless(has_fastbaps(), "Rscript with fastbaps not available")
    def test_fastbaps_rarefaction(self):
        # Three clades of four genomes that each of three genes of 100 columns sets apart, and an outgroup unlike
        # any of them. After the genes, three short parts:
        #   columns 300-319  the outgroup alone differs
        #   columns 320-324  one variant fastbaps can use, clade A's G in the first column, and one it cannot,
        #                    a single genome's (A0's T in the third)
        #   columns 325-328  two variants it can use, at either end: clade A's G and clade B's G
        rng = random.Random(1)
        clades = {c: [rng.choice("ACGT") for _ in range(300)] for c in "ABC"}
        sequences = {"outgroup": "".join(rng.choice("ACGT") for _ in range(300)) + "C" * 20 + "AAAAA" + "AAAA"}
        for c in "ABC":
            for i in range(4):
                s = list(clades[c])
                s[rng.randrange(300)] = rng.choice("ACGT")  # a little within-clade variation
                sequences[f"{c}{i}"] = ("".join(s) + "A" * 20
                                        + ("G" if c == "A" else "A") + "A" + ("T" if (c, i) == ("A", 0) else "A") + "AA"
                                        + ("G" if c == "A" else "A") + "AA" + ("G" if c == "B" else "A"))
        genes, no_site, one_site, two_sites = [(0, 100), (100, 200), (200, 300)], (300, 320), (320, 325), (325, 329)
        alignment = write_alignment(self.dir / "aln.fasta", sequences)

        def clusters(membership_csv):
            return len(set(load_membership(membership_csv)[1].values()))

        whole = run_fastbaps(alignment, self.dir, "outgroup")
        same_partition(self, whole)  # the three clades
        counts = fastbaps_rarefaction(alignment, [None, [genes[0]], [genes[2], genes[1]], [no_site], [one_site],
                                                  [two_sites], [no_site, genes[0]]], self.dir, "outgroup")
        self.assertEqual(counts[0], clusters(whole))  # every column: as many clusters as run_fastbaps finds
        self.assertEqual(counts[0], 3)
        # A subset of the genes: as many as run_fastbaps finds on those genes as an alignment of their own.
        pair = write_alignment(self.dir / "pair.fasta", columns_of(sequences, genes[1:]))
        self.assertEqual(counts[2], clusters(run_fastbaps(pair, self.dir / "pair", "outgroup")))
        self.assertEqual((counts[1], counts[2]), (3, 3))  # the clades are as plain in one gene, and in two
        self.assertEqual(counts[3], 1)  # no genome of the ingroup differs there: R is asked, and says one
        self.assertIsNone(counts[4])  # fastbaps cannot be run on a single variant
        # Both variants of the last part are read, the first column of its range and the last: with either
        # left out it would be a single variant, and with both the three clades differ.
        self.assertEqual(counts[5], 3)
        self.assertEqual(counts[6], counts[1])  # columns without a variant change nothing
        # R's work files are gone; the clusters run_fastbaps wrote into the same folder are still there.
        self.assertEqual(sorted(path.name for path in (self.dir / "fastbaps").iterdir()), ["fastbaps_clusters.csv"])

    @unittest.skipUnless(has_fastbaps(), "Rscript with fastbaps not available")
    def test_fastbaps_rarefaction_has_no_answer_on_an_alignment_fastbaps_cannot_read(self):
        # In the whole alignment one variant that two genomes share (a's and b's G) and one of a single
        # genome (b's T): fewer than two sites for fastbaps, which cannot read it. No part has an answer
        # then, not the parts without a site either, as run_fastbaps has none on that alignment.
        one_site = write_alignment(self.dir / "one.fasta", {"outgroup": "CCCCCCCC", "a": "GAAAAAAA", "b": "GAAAAAAT",
                                                            "c": "AAAAAAAA", "d": "AAAAAAAA"})
        with self.assertRaisesRegex(RuntimeError, "At least two variants"):
            fastbaps_rarefaction(one_site, [None, [(0, 4)], [(4, 8)]], self.dir, "outgroup")
        with self.assertRaisesRegex(RuntimeError, "At least two variants"):
            run_fastbaps(one_site, self.dir, "outgroup")

    def test_fastbaps_rarefaction_does_not_ask_r_where_the_ingroup_does_not_vary(self):
        same = write_alignment(self.dir / "same.fasta", {"outgroup": "CCCC", "a": "AAAA", "b": "AAAA", "c": "AAAA"})
        with mock.patch.object(delimitation, "_run", side_effect=AssertionError("R is not started")):
            self.assertEqual(fastbaps_rarefaction(same, [None, [(0, 2)]], self.dir, "outgroup"), [1, 1])


if __name__ == "__main__":
    unittest.main()
