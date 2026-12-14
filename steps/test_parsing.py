"""Run from the repo root: python -m unittest steps.test_parsing"""
import contextlib
import csv
import io
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import pipeline
from pipeline import run_tree_pipeline
from steps import parsing
from steps.parsing import classify_ecotype, reference_position
from steps.parsing import (FULL_CORE_XML, _replicates_in_folder, compare_to_full_core, parse_ecosim_xml,
                           write_tree_support)
from steps.rarefaction_counts import (ALL_GENES, COUNTS_TABLE, STORE, other_method_rows, read_manifest, read_store,
                                      write_store)
from steps.test_rarefaction_counts import fake_ecosim

TWO_ECOTYPES = (("a", "b", "c"), ("d", "e", "f"))
ONE_ECOTYPE = (("a", "b", "c", "d", "e", "f"),)
THREE_ECOTYPES = (("a", "b", "c"), ("d", "e"), ("f",))
# Hill-climb results as EcoSim 2.1.7 writes them: fitted at the default tolerance, fitted only after EcoSim
# loosened it once, and never fitted (zero likelihood at the loosest tolerance, with a NaN sigma).
FITTED = dict(criterion=3, sigma="0.15709", likelihood="0.0084000")
FITTED_LOOSER = dict(criterion=2, sigma="0.15709", likelihood="0.053700")
NOT_FITTED = dict(criterion=1, sigma="NaN", likelihood="-0.0000")


def result_xml(ecotypes, criterion=3, npop=2, omega="0.00747", sigma="0.15709", likelihood="0.0084000",
               hillclimb=True):
    """A result as EcoSim 2.1.7 saves it, cut down to the elements the pipeline reads."""
    members = "".join(
        f'      <ecotype number="{number}" size="{len(names)}">\n'
        + "".join(f'        <member name="{name}"/>\n' for name in names)
        + "      </ecotype>\n"
        for number, names in enumerate(ecotypes, start=1))
    stated = "" if likelihood is None else f' likelihood="{likelihood}"'  # None: a result that states none
    fit = (f'  <hillclimb>\n    <result npop="{npop}" omega="{omega}" sigma="{sigma}"{stated}/>\n'
           "  </hillclimb>\n") if hillclimb else ""
    return ('<?xml version="1.0" encoding="UTF-8"?>\n<ecosim type="savefile" version="2.1.7+48b2499">\n'
            + ("" if criterion is None else f'  <criterion value="{criterion}"/>\n')
            + '  <phylogeny size="7" length="10">\n    <outgroup value="outgroup"/>\n'
              '    <tree value="(outgroup:1,((a:0.1,b:0.1,c:0.1):0.1,(d:0.1,e:0.1,f:0.1):0.1):0.1);"/>\n'
              "  </phylogeny>\n"
            + fit
            + f'  <demarcation>\n    <ecotypes size="{len(ecotypes)}">\n{members}    </ecotypes>\n  </demarcation>\n'
              "</ecosim>\n")


def rows(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


def step_9(base):
    """Runs step 9 alone in the species folder base; returns what it printed to stderr."""
    # From step 8 on the alignment path only names the folders, so it need not exist.
    alignment = base / "output_roary" / "results" / "core_gene_alignment.aln"
    warnings = io.StringIO()
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(warnings):
        run_tree_pipeline(str(alignment), 9, "outgroup", str(base), threads=1, stop_step=9)
    return warnings.getvalue()


def replicate(gene_count, trial, ecotypes, criterion="1.50x", fit_ok=True, whole=False, chosen=None):
    """A rarefaction replicate as a run on the shared tree stores it (steps/rarefaction_counts.py).
    ecotypes None: EcoSim gave no result. whole: one of the whole core genome's own replicates, which has
    gene_count genes. chosen: step 8's mark, True on the replicate whose demarcation is the species' result
    and False on every other; None for a row without the mark."""
    name = f"full_core_genome_t{trial}" if whole else f"sim_species_g{gene_count}_t{trial}"
    found = ecotypes is not None
    row = {"method": "ecosim", "file": name, "level": ALL_GENES if whole else str(gene_count),
           "gene_count": gene_count, "trial": trial, "alignment_bp": 300 * gene_count, "fit": "each",
           "ecotype_count": len(ecotypes) if found else None, "criterion": criterion if found else None,
           "fit_ok": fit_ok if found else None,
           "ecotypes": [sorted(members) for members in ecotypes] if found else None}
    return row if chosen is None else {**row, "chosen": chosen}


class FitMarkersTest(unittest.TestCase):
    """EcoSim's own record of how well it fitted: <criterion> and the hill climb's likelihood."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)

    def parse(self, **fit):
        path = self.folder / "x_results.xml"
        path.write_text(result_xml(TWO_ECOTYPES, **fit))
        return parse_ecosim_xml(path)

    def test_fit_at_the_default_tolerance(self):
        result = self.parse(**FITTED)
        self.assertEqual((result["criterion"], result["likelihood"], result["fit_ok"]), ("1.50x", "0.0084000", True))

    def test_fit_after_ecosim_loosened_the_tolerance_is_still_a_fit(self):
        result = self.parse(**FITTED_LOOSER)
        self.assertEqual((result["criterion"], result["likelihood"], result["fit_ok"]), ("2.00x", "0.053700", True))

    def test_zero_likelihood_is_not_a_fit(self):
        result = self.parse(criterion=1, likelihood="-0.0000")
        self.assertEqual((result["criterion"], result["likelihood"], result["fit_ok"]), ("5.00x", "-0.0000", False))

    def test_a_non_finite_parameter_is_not_a_fit(self):
        for name in ("omega", "sigma"):
            with self.subTest(parameter=name):
                self.assertIs(self.parse(**{name: "NaN"})["fit_ok"], False)

    def test_no_hill_climb_result_is_not_a_fit(self):
        result = self.parse(hillclimb=False)
        self.assertEqual((result["criterion"], result["likelihood"], result["fit_ok"]), ("1.50x", None, False))

    def test_a_result_that_states_no_likelihood_is_unknown_not_a_failed_fit(self):
        # A file from another EcoSim version may not carry the attribute. Marking it False would tell the
        # reader not to trust a count that nothing shows to be wrong.
        result = self.parse(likelihood=None)
        self.assertEqual((result["likelihood"], result["fit_ok"]), (None, None))
        self.assertIs(self.parse(likelihood=None, sigma="NaN")["fit_ok"], False)

    def test_a_criterion_without_a_known_label_is_kept_as_ecosim_wrote_it(self):
        self.assertEqual(self.parse(criterion=7)["criterion"], "7")
        self.assertIsNone(self.parse(criterion=None)["criterion"])


class RarefactionTablesTest(unittest.TestCase):
    """Step 9's tables over a full-core fit, one replicate that agrees with it and one that never fitted."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        self.folder = self.base / "ecosim_output_core_gene_alignment"
        self.folder.mkdir()
        self.write(FULL_CORE_XML, TWO_ECOTYPES, FITTED)
        self.write("sim_species_g1_t1_results.xml", TWO_ECOTYPES, FITTED_LOOSER)
        self.write("sim_species_g1_t2_results.xml", ONE_ECOTYPE, NOT_FITTED)

    def write(self, name, ecotypes, fit):
        (self.folder / name).write_text(result_xml(ecotypes, **fit))

    def step_9(self):
        return step_9(self.base)

    def test_comparison_table_marks_each_replicate(self):
        compare_to_full_core(self.folder)
        table = {row["file"]: row for row in rows(self.folder / "rarefaction_comparison.csv")}
        self.assertEqual((table["sim_species_g1_t1_results.xml"]["criterion"],
                          table["sim_species_g1_t1_results.xml"]["fit_ok"]), ("2.00x", "True"))
        self.assertEqual((table["sim_species_g1_t2_results.xml"]["criterion"],
                          table["sim_species_g1_t2_results.xml"]["fit_ok"]), ("5.00x", "False"))

    def test_per_gene_count_table_counts_the_replicates_that_did_not_fit(self):
        compare_to_full_core(self.folder)
        (row,) = rows(self.folder / "rarefaction_by_gene_count.csv")
        self.assertEqual(row["failed_fits"], "1")

    def test_a_replicate_of_unknown_fit_is_not_counted_as_failed_or_warned_about(self):
        self.write("sim_species_g1_t2_results.xml", ONE_ECOTYPE, dict(likelihood=None))
        warnings = self.step_9()
        (row,) = rows(self.folder / "rarefaction_by_gene_count.csv")
        self.assertEqual(row["failed_fits"], "0")
        table = {row["file"]: row for row in rows(self.folder / "ecotype_summary.csv")}
        self.assertEqual(table["sim_species_g1_t2_results.xml"]["fit_ok"], "")
        self.assertNotIn("zero likelihood", warnings)

    def test_replicates_that_did_not_fit_still_count_in_the_averages_and_support(self):
        # Whether to leave them out is the lab's decision; until then the numbers must not move.
        compare_to_full_core(self.folder)
        (row,) = rows(self.folder / "rarefaction_by_gene_count.csv")
        self.assertEqual((row["replicates"], row["mean_ecotypes"], row["mean_adjusted_rand_index"],
                          row["mean_full_core_ecotypes_recovered"]), ("2", "1.5000", "0.5000", "0.5000"))
        self.assertEqual([row["support_g1"] for row in rows(self.folder / "ecotype_support.csv")],
                         ["0.5000", "0.5000"])

    def test_summary_table_records_criterion_likelihood_and_fit_status(self):
        self.step_9()
        table = {row["file"]: row for row in rows(self.folder / "ecotype_summary.csv")}
        self.assertEqual({name: (row["criterion"], row["likelihood"], row["fit_ok"]) for name, row in table.items()},
                         {FULL_CORE_XML: ("1.50x", "0.0084000", "True"),
                          "sim_species_g1_t1_results.xml": ("2.00x", "0.053700", "True"),
                          "sim_species_g1_t2_results.xml": ("5.00x", "-0.0000", "False")})
        # The columns that were there before are unchanged.
        self.assertEqual((table[FULL_CORE_XML]["ecotype_count"], table[FULL_CORE_XML]["npop"],
                          table[FULL_CORE_XML]["sigma"]), ("2", "2", "0.15709"))

    def test_step_9_warns_about_results_that_did_not_fit(self):
        warning = self.step_9()
        self.assertIn("1 of 3 EcoSim result(s)", warning)
        self.assertIn("zero likelihood or non-finite parameters", warning)
        self.assertNotIn("full core genome", warning)

    def test_step_9_warning_names_the_full_core_genome_result(self):
        self.write(FULL_CORE_XML, TWO_ECOTYPES, NOT_FITTED)
        warning = self.step_9()
        self.assertIn("2 of 3 EcoSim result(s)", warning)
        self.assertIn("full core genome", warning)

    def test_step_9_does_not_warn_when_every_result_fitted(self):
        self.write("sim_species_g1_t2_results.xml", ONE_ECOTYPE, FITTED)
        self.assertEqual(self.step_9(), "")


class MissingFullCoreResultTest(unittest.TestCase):
    """Step 9 in a folder that holds a replicate's result but none for the full core genome."""

    SUPPORT_HEADER = "ecotype,size,is_clade,sh_support\n"

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        self.folder = self.base / "ecosim_output_core_gene_alignment"
        self.folder.mkdir()
        (self.folder / "sim_species_g1_t1_results.xml").write_text(result_xml(TWO_ECOTYPES, **FITTED))
        self.tree_support = self.folder / "ecotype_tree_support.csv"

    def write_manifest(self, full_core):
        """rarefaction_genes.csv as step 7 writes it, with or without the full core genome row."""
        (self.folder / "rarefaction_genes.csv").write_text(
            "file,gene_count,trial,alignment_bp,genes,sampled_from\nsim_species_g1_t1,1,1,4,geneA.aln,2\n"
            + ("full_core_genome,2,,10,all,2\n" if full_core else ""))

    def test_stops_when_the_full_core_run_step_7_set_up_has_no_result(self):
        # The plots, the interactive tree and --niche would show the replicate as the species' result.
        self.write_manifest(full_core=True)
        with self.assertRaises(SystemExit) as stopped:
            step_9(self.base)
        self.assertEqual(stopped.exception.code, 1)

    def test_a_run_made_without_the_full_core_genome_is_summarised(self):
        self.write_manifest(full_core=False)
        step_9(self.base)
        self.assertEqual([row["file"] for row in rows(self.folder / "ecotype_summary.csv")],
                         ["sim_species_g1_t1_results.xml"])

    def test_clade_support_left_by_an_earlier_full_core_run_is_removed(self):
        # Its ecotype numbers belong to that run's demarcation; the interactive tree joins on them.
        self.write_manifest(full_core=False)
        self.tree_support.write_text(self.SUPPORT_HEADER + "1,5,True,0.268\n")
        step_9(self.base)
        self.assertFalse(self.tree_support.exists())

    def test_clade_support_is_rewritten_when_there_is_a_full_core_result(self):
        self.write_manifest(full_core=True)
        (self.folder / FULL_CORE_XML).write_text(result_xml(TWO_ECOTYPES, **FITTED))
        (self.folder / "full_core_tree_support.nwk").write_text(
            "(outgroup:1,(a:0.1,b:0.1,c:0.1)0.950:0.1,(d:0.1,e:0.1,f:0.1)0.900:0.1);\n")
        self.tree_support.write_text(self.SUPPORT_HEADER + "1,5,True,0.268\n")
        step_9(self.base)
        self.assertEqual(self.tree_support.read_text().splitlines(),
                         [self.SUPPORT_HEADER.strip(), "1,3,True,0.950", "2,3,True,0.900"])


class StoredReplicatesTest(unittest.TestCase):
    """compare_to_full_core on the replicates a run on the shared tree stores. Its folder holds one result
    file, the species', so the replicates' ecotypes are handed over instead of read from files."""

    # gene number, trial, ecotypes, the fit as EcoSim saves it in a result file, and as the store holds it
    REPLICATES = ((1, 1, TWO_ECOTYPES, FITTED_LOOSER, ("2.00x", True)),
                  (1, 2, ONE_ECOTYPE, NOT_FITTED, ("5.00x", False)),
                  (1, 3, THREE_ECOTYPES, FITTED, ("1.50x", True)),
                  (1, 10, ONE_ECOTYPE, dict(likelihood=None), ("1.50x", None)),
                  (20, 1, TWO_ECOTYPES, FITTED, ("1.50x", True)),
                  (20, 2, THREE_ECOTYPES, FITTED, ("1.50x", True)))

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name) / "ecosim_output"
        self.folder.mkdir()
        (self.folder / FULL_CORE_XML).write_text(result_xml(TWO_ECOTYPES, **FITTED))

    def compare(self, replicates):
        """compare_to_full_core for these replicates, read back from the store as step 9 reads them."""
        return compare_to_full_core(self.folder, read_store(write_store(self.folder / STORE, replicates)))

    def table(self, name):
        return rows(self.folder / name)

    def test_the_tables_are_those_of_the_same_replicates_kept_as_result_files(self):
        files = self.folder.parent / "a_result_file_per_replicate"
        files.mkdir()
        (files / FULL_CORE_XML).write_text(result_xml(TWO_ECOTYPES, **FITTED))
        for gene_count, trial, ecotypes, fit, _ in self.REPLICATES:
            (files / f"sim_species_g{gene_count}_t{trial}_results.xml").write_text(result_xml(ecotypes, **fit))
        from_files = compare_to_full_core(files)
        from_store = self.compare([replicate(gene_count, trial, ecotypes, *held)
                                   for gene_count, trial, ecotypes, _, held in self.REPLICATES])
        self.assertEqual([path.name for path in from_store],
                         ["rarefaction_comparison.csv", "rarefaction_by_gene_count.csv", "ecotype_support.csv"])
        self.assertEqual([path.name for path in from_files], [path.name for path in from_store])
        for name in ("rarefaction_by_gene_count.csv", "ecotype_support.csv"):
            self.assertEqual((self.folder / name).read_text(), (files / name).read_text(), name)
        # Per replicate as well, but for its name: a stored replicate goes by the name step 7 gave it, one
        # kept as a result file by the name of that file.
        self.assertEqual(self.table("rarefaction_comparison.csv"),
                         [{**row, "file": row["file"].removesuffix("_results.xml")}
                          for row in rows(files / "rarefaction_comparison.csv")])
        self.assertEqual([(row["file"], row["ecotype_count"], row["criterion"], row["fit_ok"])
                          for row in self.table("rarefaction_comparison.csv")],
                         [("sim_species_g1_t1", "2", "2.00x", "True"), ("sim_species_g1_t2", "1", "5.00x", "False"),
                          ("sim_species_g1_t3", "3", "1.50x", "True"), ("sim_species_g1_t10", "1", "1.50x", ""),
                          ("sim_species_g20_t1", "2", "1.50x", "True"), ("sim_species_g20_t2", "3", "1.50x", "True")])

    def test_the_per_gene_count_table_gives_the_most_frequent_number_of_ecotypes(self):
        ecotypes_of = {1: ONE_ECOTYPE, 2: TWO_ECOTYPES, 3: THREE_ECOTYPES}
        counts = {1: (2, 1, 3, 1), 3: (3, 2), 7: (3, 3, 2, 2, 1)}  # at 3 and at 7 genes two numbers tie
        self.compare([replicate(gene_count, trial, ecotypes_of[count])
                      for gene_count, of_level in counts.items() for trial, count in enumerate(of_level, start=1)])
        table = self.table("rarefaction_by_gene_count.csv")
        self.assertEqual([(row["gene_count"], row["modal_ecotypes"], row["modal_replicates"]) for row in table],
                         [("1", "1", "2"), ("3", "2", "1"), ("7", "2", "2")])  # of a tie, the smallest number
        # The two columns are added at the end: those that were there keep their places.
        self.assertEqual(list(table[0]),
                         ["gene_count", "replicates", "mean_ecotypes", "median_ecotypes", "min_ecotypes",
                          "max_ecotypes", "full_core_ecotype_count", "mean_adjusted_rand_index",
                          "mean_full_core_ecotypes_recovered", "failed_fits", "modal_ecotypes", "modal_replicates"])

    def test_result_files_get_the_same_two_columns(self):
        (self.folder / "sim_species_g1_t1_results.xml").write_text(result_xml(THREE_ECOTYPES, **FITTED))
        (self.folder / "sim_species_g1_t2_results.xml").write_text(result_xml(ONE_ECOTYPE, **FITTED))
        (self.folder / "sim_species_g1_t3_results.xml").write_text(result_xml(THREE_ECOTYPES, **FITTED))
        compare_to_full_core(self.folder)
        (level,) = self.table("rarefaction_by_gene_count.csv")
        self.assertEqual((level["modal_ecotypes"], level["modal_replicates"]), ("3", "2"))

    def test_the_whole_core_genomes_own_replicates_are_a_level_under_the_number_of_its_genes(self):
        # Rows without step 8's mark: none of them is known to be the species' result itself, so each is
        # compared with it.
        self.compare([replicate(1, 1, ONE_ECOTYPE), replicate(1, 2, TWO_ECOTYPES),
                      *(replicate(9, trial, ecotypes, whole=True)
                        for trial, ecotypes in enumerate((TWO_ECOTYPES, THREE_ECOTYPES, TWO_ECOTYPES), start=1))])
        self.assertEqual([(row["file"], row["gene_count"], row["trial"], row["ecotype_count"])
                          for row in self.table("rarefaction_comparison.csv")],
                         [("sim_species_g1_t1", "1", "1", "1"), ("sim_species_g1_t2", "1", "2", "2"),
                          ("full_core_genome_t1", "9", "1", "2"), ("full_core_genome_t2", "9", "2", "3"),
                          ("full_core_genome_t3", "9", "3", "2")])
        whole = self.table("rarefaction_by_gene_count.csv")[-1]
        self.assertEqual((whole["gene_count"], whole["replicates"], whole["mean_ecotypes"], whole["modal_ecotypes"],
                          whole["modal_replicates"]), ("9", "3", "2.3333", "2", "2"))
        self.assertEqual((whole["mean_adjusted_rand_index"], whole["mean_full_core_ecotypes_recovered"]),
                         ("0.9020", "0.8333"))
        # Two of its replicates are the species' two ecotypes again; the third splits the second of them.
        # Their column is named for what they are, not for a number of genes that were drawn.
        self.assertEqual([(row["support_g1"], row["support_all"]) for row in self.table("ecotype_support.csv")],
                         [("0.5000", "1.0000"), ("0.5000", "0.6667")])
        self.assertNotIn("support_g9", self.table("ecotype_support.csv")[0])

    def marked(self, whole_core=(TWO_ECOTYPES, THREE_ECOTYPES, TWO_ECOTYPES), chosen=1, genes=9, **of_the_chosen):
        """The replicates of a run on the shared tree as step 8 stores them, every one with its mark: at one
        gene and at 20 genes, and a run of the whole core genome (9 genes) for each entry of whole_core, of
        which the `chosen`-th is the species' result."""
        return [replicate(1, 1, ONE_ECOTYPE, chosen=False), replicate(1, 2, TWO_ECOTYPES, chosen=False),
                replicate(20, 1, TWO_ECOTYPES, chosen=False),
                *(replicate(genes, trial, ecotypes, whole=True, chosen=trial == chosen,
                            **(of_the_chosen if trial == chosen else {}))
                  for trial, ecotypes in enumerate(whole_core, start=1))]

    def test_the_whole_core_genomes_column_is_support_all_and_the_last_support_column(self):
        self.compare(self.marked())
        # After the 20 genes, though the whole core genome here has nine: it is no number of drawn genes.
        self.assertEqual(list(self.table("ecotype_support.csv")[0]),
                         ["ecotype", "size", "support_g1", "support_g20", "support_all", "members"])
        self.assertEqual((parsing.WHOLE_CORE_SUPPORT, parsing.WHOLE_CORE_LEVEL), ("support_all", "all"))

    def test_the_whole_core_level_is_the_one_the_replicate_store_names(self):
        self.assertEqual(parsing.WHOLE_CORE_LEVEL, ALL_GENES)

    def test_the_chosen_run_keeps_its_row_in_the_comparison_table(self):
        self.compare(self.marked())
        self.assertEqual([(row["file"], row["gene_count"], row["ecotype_count"], row["adjusted_rand_index"],
                           row["full_core_ecotypes_recovered"])
                          for row in self.table("rarefaction_comparison.csv")][-3:],
                         [("full_core_genome_t1", "9", "2", "1.0000", "1.0000"),  # the species' result itself
                          ("full_core_genome_t2", "9", "3", "0.7059", "0.5000"),
                          ("full_core_genome_t3", "9", "2", "1.0000", "1.0000")])

    def test_the_table_by_gene_number_counts_the_chosen_run_and_averages_the_comparison_over_the_others(self):
        # The chosen run is one that did not fit here, so that it shows where it is counted.
        self.compare(self.marked(criterion="5.00x", fit_ok=False))
        one_gene, twenty, whole = self.table("rarefaction_by_gene_count.csv")
        self.assertEqual((whole["gene_count"], whole["replicates"], whole["mean_ecotypes"], whole["median_ecotypes"],
                          whole["min_ecotypes"], whole["max_ecotypes"], whole["modal_ecotypes"],
                          whole["modal_replicates"], whole["failed_fits"]),
                         ("9", "3", "2.3333", "2", "2", "3", "2", "2", "1"))
        # A result is not compared with itself: over all three runs these would be 0.9020 and 0.8333.
        self.assertEqual((whole["mean_adjusted_rand_index"], whole["mean_full_core_ecotypes_recovered"]),
                         ("0.8529", "0.7500"))
        # And support_all is the share of the two other runs: one splits the species' second ecotype.
        self.assertEqual([(row["ecotype"], row["support_all"]) for row in self.table("ecotype_support.csv")],
                         [("1", "1.0000"), ("2", "0.5000")])
        # The gene numbers that were drawn are compared as they were: none of their replicates is the result.
        self.assertEqual([(row["gene_count"], row["replicates"], row["mean_adjusted_rand_index"],
                           row["mean_full_core_ecotypes_recovered"]) for row in (one_gene, twenty)],
                         [("1", "2", "0.5000", "0.5000"), ("20", "1", "1.0000", "1.0000")])

    def test_which_run_is_left_out_of_the_comparison_is_the_one_that_is_marked(self):
        # The run that splits an ecotype is the chosen one here (the species' result is given apart in these
        # tests, so the mark alone says which run it is): the two others are compared.
        self.compare(self.marked(chosen=2))
        whole = self.table("rarefaction_by_gene_count.csv")[-1]
        self.assertEqual((whole["replicates"], whole["mean_adjusted_rand_index"],
                          whole["mean_full_core_ecotypes_recovered"]), ("3", "1.0000", "1.0000"))
        self.assertEqual([row["support_all"] for row in self.table("ecotype_support.csv")], ["1.0000", "1.0000"])

    def test_a_single_run_of_the_whole_core_genome_has_no_support_column_and_no_averages(self):
        # The chosen run is the only one: there is no other run to compare with the species' result.
        self.compare(self.marked(whole_core=(TWO_ECOTYPES,)))
        self.assertEqual(list(self.table("ecotype_support.csv")[0]),
                         ["ecotype", "size", "support_g1", "support_g20", "members"])
        whole = self.table("rarefaction_by_gene_count.csv")[-1]
        self.assertEqual((whole["gene_count"], whole["replicates"], whole["mean_ecotypes"], whole["modal_ecotypes"],
                          whole["modal_replicates"], whole["failed_fits"]), ("9", "1", "2.0000", "2", "1", "0"))
        self.assertEqual((whole["mean_adjusted_rand_index"], whole["mean_full_core_ecotypes_recovered"]), ("", ""))
        # It has its row all the same.
        self.assertEqual(self.table("rarefaction_comparison.csv")[-1]["file"], "full_core_genome_t1")

    def test_a_drawn_gene_number_equal_to_the_whole_core_genomes_stays_a_level_of_its_own(self):
        # Twenty genes were drawn, and the whole core genome has twenty: two levels, the drawn one first.
        self.compare(self.marked(genes=20))
        levels = self.table("rarefaction_by_gene_count.csv")
        self.assertEqual([(row["gene_count"], row["replicates"]) for row in levels],
                         [("1", "2"), ("20", "1"), ("20", "3")])
        self.assertEqual(list(self.table("ecotype_support.csv")[0]),
                         ["ecotype", "size", "support_g1", "support_g20", "support_all", "members"])
        self.assertEqual([(row["support_g20"], row["support_all"]) for row in self.table("ecotype_support.csv")],
                         [("1.0000", "1.0000"), ("1.0000", "0.5000")])

    def test_replicates_without_level_and_mark_give_the_tables_they_gave_before(self):
        # As the replicates' result files are read (a tree per replicate, and every folder from before the
        # replicates were stored): no level, no mark. The tables' text is that of the version before the
        # whole core genome's runs became a level of their own.
        for gene_count, trial, ecotypes, fit, _ in self.REPLICATES:
            (self.folder / f"sim_species_g{gene_count}_t{trial}_results.xml").write_text(result_xml(ecotypes, **fit))
        given = _replicates_in_folder(self.folder)
        self.assertEqual({key for row in given for key in row},
                         {"file", "gene_count", "trial", "ecotypes", "criterion", "fit_ok"})
        compare_to_full_core(self.folder)
        tables = {name: (self.folder / name).read_bytes().decode().split("\r\n") for name in RAREFACTION_TABLES}
        self.assertEqual(tables["rarefaction_comparison.csv"], [
            "file,gene_count,trial,ecotype_count,full_core_ecotype_count,difference,adjusted_rand_index,"
            "full_core_ecotypes_recovered,criterion,fit_ok",
            "sim_species_g1_t1_results.xml,1,1,2,2,0,1.0000,1.0000,2.00x,True",
            "sim_species_g1_t2_results.xml,1,2,1,2,-1,0.0000,0.0000,5.00x,False",
            "sim_species_g1_t3_results.xml,1,3,3,2,1,0.7059,0.5000,1.50x,True",
            "sim_species_g1_t10_results.xml,1,10,1,2,-1,0.0000,0.0000,1.50x,",
            "sim_species_g20_t1_results.xml,20,1,2,2,0,1.0000,1.0000,1.50x,True",
            "sim_species_g20_t2_results.xml,20,2,3,2,1,0.7059,0.5000,1.50x,True", ""])
        self.assertEqual(tables["rarefaction_by_gene_count.csv"], [
            "gene_count,replicates,mean_ecotypes,median_ecotypes,min_ecotypes,max_ecotypes,full_core_ecotype_count,"
            "mean_adjusted_rand_index,mean_full_core_ecotypes_recovered,failed_fits,modal_ecotypes,modal_replicates",
            "1,4,1.7500,1.5,1,3,2,0.4265,0.3750,1,1,2", "20,2,2.5000,2.5,2,3,2,0.8529,0.7500,0,2,1", ""])
        self.assertEqual(tables["ecotype_support.csv"], [
            "ecotype,size,support_g1,support_g20,members", "1,3,0.5000,1.0000,a;b;c", "2,3,0.2500,0.5000,d;e;f", ""])
        # Handed over as they were read, they give the same.
        again = self.folder.parent / "handed_over"
        again.mkdir()
        (again / FULL_CORE_XML).write_text(result_xml(TWO_ECOTYPES, **FITTED))
        compare_to_full_core(again, given)
        for name in RAREFACTION_TABLES:
            self.assertEqual((again / name).read_bytes(), (self.folder / name).read_bytes(), name)

    def test_a_replicate_without_a_result_is_left_out(self):
        self.compare([replicate(1, 1, TWO_ECOTYPES), replicate(1, 2, None),
                      {**replicate(1, 3, None), "ecotypes": []},
                      replicate(3, 1, None)])  # at 3 genes no replicate gave a result
        self.assertEqual([row["file"] for row in self.table("rarefaction_comparison.csv")], ["sim_species_g1_t1"])
        (level,) = self.table("rarefaction_by_gene_count.csv")
        self.assertEqual((level["gene_count"], level["replicates"], level["failed_fits"]), ("1", "1", "0"))
        self.assertEqual(list(self.table("ecotype_support.csv")[0]), ["ecotype", "size", "support_g1", "members"])

    def test_replicates_that_all_gave_no_result_leave_no_table(self):
        self.assertEqual(self.compare([replicate(1, 1, None), replicate(1, 2, None)]), [])
        self.assertEqual(sorted(path.name for path in self.folder.iterdir()), sorted([FULL_CORE_XML, STORE]))

    def test_given_the_replicates_the_result_files_in_the_folder_are_not_read(self):
        (self.folder / "sim_species_g7_t1_results.xml").write_text(result_xml(ONE_ECOTYPE, **FITTED))
        self.compare([replicate(1, 1, TWO_ECOTYPES)])
        self.assertEqual([row["gene_count"] for row in self.table("rarefaction_by_gene_count.csv")], ["1"])
        compare_to_full_core(self.folder)  # and without them, as before the store, those files alone
        self.assertEqual([row["gene_count"] for row in self.table("rarefaction_by_gene_count.csv")], ["7"])

    def test_the_result_files_in_a_folder_are_read_as_replicates_of_the_same_form(self):
        (self.folder / "sim_species_g20_t3_results.xml").write_text(result_xml(THREE_ECOTYPES, **NOT_FITTED))
        (self.folder / "notes.xml").write_text("<notes/>")  # no replicate, as the species' own result is none
        self.assertEqual(_replicates_in_folder(self.folder),
                         [{"file": "sim_species_g20_t3_results.xml", "gene_count": 20, "trial": 3,
                           "ecotypes": [["a", "b", "c"], ["d", "e"], ["f"]], "criterion": "5.00x", "fit_ok": False}])

    def test_a_result_file_without_ecotypes_is_left_out_as_a_replicate_without_a_result_is(self):
        (self.folder / "sim_species_g1_t1_results.xml").write_text(result_xml(TWO_ECOTYPES, **FITTED))
        (self.folder / "sim_species_g1_t2_results.xml").write_text(result_xml((), **FITTED))
        compare_to_full_core(self.folder)
        self.assertEqual([row["file"] for row in self.table("rarefaction_comparison.csv")],
                         ["sim_species_g1_t1_results.xml"])
        self.assertEqual(self.table("rarefaction_by_gene_count.csv")[0]["replicates"], "1")


class SharedTreeStep9Test(unittest.TestCase):
    """Step 9 in the folder a run on the shared tree leaves: one result file, the species', and the store of
    every replicate. What RarefactionTablesTest checks where each replicate is a result file, for this layout."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        self.folder = self.base / "ecosim_output_core_gene_alignment"
        self.folder.mkdir()
        (self.folder / FULL_CORE_XML).write_text(result_xml(TWO_ECOTYPES, **FITTED))
        # One gene: a replicate that agrees with the species' result and one that never fitted. The whole
        # core genome (9 genes): three replicates, of which the species' result is one (step 8 marks it).
        self.replicates = [replicate(1, 1, TWO_ECOTYPES, "2.00x", True, chosen=False),
                           replicate(1, 2, ONE_ECOTYPE, "5.00x", False, chosen=False),
                           *(replicate(9, trial, TWO_ECOTYPES, whole=True, chosen=trial == 2) for trial in (1, 2, 3))]
        self.store(self.replicates)

    def store(self, replicates):
        write_store(self.folder / STORE, replicates)

    def step_9(self):
        return step_9(self.base)

    def test_comparison_table_marks_each_stored_replicate(self):
        self.step_9()
        table = {row["file"]: row for row in rows(self.folder / "rarefaction_comparison.csv")}
        self.assertEqual(list(table), ["sim_species_g1_t1", "sim_species_g1_t2", "full_core_genome_t1",
                                       "full_core_genome_t2", "full_core_genome_t3"])
        self.assertEqual((table["sim_species_g1_t1"]["criterion"], table["sim_species_g1_t1"]["fit_ok"]),
                         ("2.00x", "True"))
        self.assertEqual((table["sim_species_g1_t2"]["criterion"], table["sim_species_g1_t2"]["fit_ok"]),
                         ("5.00x", "False"))

    def test_per_gene_count_table_counts_the_stored_replicates_that_did_not_fit(self):
        self.step_9()
        one_gene, whole = rows(self.folder / "rarefaction_by_gene_count.csv")
        self.assertEqual((one_gene["gene_count"], one_gene["failed_fits"]), ("1", "1"))
        self.assertEqual((whole["gene_count"], whole["failed_fits"]), ("9", "0"))

    def test_a_stored_replicate_of_unknown_fit_is_not_counted_as_failed_or_warned_about(self):
        self.store([replicate(1, 1, TWO_ECOTYPES), replicate(1, 2, ONE_ECOTYPE, fit_ok=None)])
        warnings = self.step_9()
        (level,) = rows(self.folder / "rarefaction_by_gene_count.csv")
        self.assertEqual(level["failed_fits"], "0")
        self.assertNotIn("zero likelihood", warnings)

    def test_stored_replicates_that_did_not_fit_still_count_in_the_averages_and_support(self):
        self.step_9()
        one_gene = rows(self.folder / "rarefaction_by_gene_count.csv")[0]
        self.assertEqual((one_gene["replicates"], one_gene["mean_ecotypes"], one_gene["mean_adjusted_rand_index"],
                          one_gene["mean_full_core_ecotypes_recovered"]), ("2", "1.5000", "0.5000", "0.5000"))
        self.assertEqual([(row["support_g1"], row["support_all"]) for row in rows(self.folder / "ecotype_support.csv")],
                         [("0.5000", "1.0000"), ("0.5000", "1.0000")])

    def test_the_species_result_among_the_stored_replicates_is_counted_and_not_compared_with_itself(self):
        # Of the whole core genome's three runs the second is the species' result. The two others split its
        # second ecotype here, so the level's averages and its support tell whether the result is among them.
        self.store([*self.replicates[:2], replicate(9, 1, THREE_ECOTYPES, whole=True, chosen=False),
                    replicate(9, 2, TWO_ECOTYPES, whole=True, chosen=True),
                    replicate(9, 3, THREE_ECOTYPES, whole=True, chosen=False)])
        self.step_9()
        self.assertEqual([row["file"] for row in rows(self.folder / "rarefaction_comparison.csv")][-3:],
                         ["full_core_genome_t1", "full_core_genome_t2", "full_core_genome_t3"])
        whole = rows(self.folder / "rarefaction_by_gene_count.csv")[-1]
        self.assertEqual((whole["gene_count"], whole["replicates"], whole["mean_ecotypes"], whole["modal_ecotypes"],
                          whole["modal_replicates"]), ("9", "3", "2.6667", "3", "2"))
        self.assertEqual((whole["mean_adjusted_rand_index"], whole["mean_full_core_ecotypes_recovered"]),
                         ("0.7059", "0.5000"))
        self.assertEqual([row["support_all"] for row in rows(self.folder / "ecotype_support.csv")],
                         ["1.0000", "0.0000"])

    def test_summary_table_holds_the_species_result_alone(self):
        self.step_9()
        (row,) = rows(self.folder / "ecotype_summary.csv")
        self.assertEqual((row["file"], row["ecotype_count"], row["criterion"], row["likelihood"], row["fit_ok"]),
                         (FULL_CORE_XML, "2", "1.50x", "0.0084000", "True"))

    def test_the_table_of_every_replicate_records_each_stored_replicates_fit(self):
        # Where the summary table has no row for a replicate, this one says how each was fitted.
        self.step_9()
        self.assertEqual([(row["file"], row["criterion"], row["fit_ok"]) for row in rows(self.folder / COUNTS_TABLE)],
                         [("sim_species_g1_t1", "2.00x", "True"), ("sim_species_g1_t2", "5.00x", "False")]
                         + [(f"full_core_genome_t{trial}", "1.50x", "True") for trial in (1, 2, 3)])

    def test_step_9_warns_when_the_species_result_did_not_fit(self):
        (self.folder / FULL_CORE_XML).write_text(result_xml(TWO_ECOTYPES, **NOT_FITTED))
        warning = self.step_9()
        self.assertIn("zero likelihood or non-finite parameters", warning)
        self.assertIn("full core genome", warning)

    def test_step_9_does_not_warn_when_the_species_result_and_every_replicate_fitted(self):
        self.store([row for row in self.replicates if row["fit_ok"]])
        self.assertEqual(self.step_9(), "")

    def test_only_ecosims_stored_replicates_are_compared_with_the_species_result(self):
        # With --med the store also holds MED's number of nodes for the same gene subsets.
        subsets = [{key: row[key] for key in ("file", "level", "gene_count", "trial", "alignment_bp")}
                   for row in self.replicates[:3]]
        self.store(self.replicates + other_method_rows("med", [(subset, 3) for subset in subsets]))
        given = []

        def comparing(folder, replicates=None):
            given.append(replicates)
            return compare_to_full_core(folder, replicates)

        with mock.patch.object(pipeline, "compare_to_full_core", comparing):
            self.step_9()
        self.assertEqual(given, [self.replicates])
        self.assertEqual(len(rows(self.folder / "rarefaction_comparison.csv")), 5)

    def test_a_run_made_without_the_whole_core_genome_is_summarised_by_its_chosen_replicate(self):
        # --no-full-core: the species' result is the chosen replicate's, saved under that replicate's name.
        (self.folder / FULL_CORE_XML).unlink()
        (self.folder / "sim_species_g1_t1_results.xml").write_text(result_xml(TWO_ECOTYPES, **FITTED_LOOSER))
        self.store(self.replicates[:2])
        (self.folder / "rarefaction_genes.csv").write_text(
            "file,gene_count,trial,alignment_bp,genes,sampled_from\nsim_species_g1_t1,1,1,4,geneA.aln,2\n"
            "sim_species_g1_t2,1,2,6,geneB.aln,2\n")
        self.step_9()
        self.assertEqual([row["file"] for row in rows(self.folder / "ecotype_summary.csv")],
                         ["sim_species_g1_t1_results.xml"])
        self.assertEqual([row["file"] for row in rows(self.folder / COUNTS_TABLE)],
                         ["sim_species_g1_t1", "sim_species_g1_t2"])
        # There is no whole core genome result to compare the replicates with.
        self.assertFalse((self.folder / "rarefaction_comparison.csv").exists())


class SharedTreeRunTablesTest(unittest.TestCase):
    """Steps 7 to 9 on the shared tree, EcoSim stood in for: step 9's tables are made from what step 8 stored."""

    SEQUENCES = {"outgroup": "TTTTTTTTTT", "a": "ACGTACGTAC", "b": "ACGTACGTAA", "c": "ACGTACGTCC",
                 "d": "CCGTACGTAC", "e": "CAGTACGTAC", "f": "CCCTACGTAC"}
    TREE = "(outgroup:1,((a:0.1,b:0.1,c:0.1):0.1,(d:0.1,e:0.1,f:0.1):0.1):0.1);\n"

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        results = self.base / "output_roary" / "results"
        results.mkdir(parents=True)
        self.alignment = results / "core_gene_alignment.aln"
        self.alignment.write_text("".join(f">{name}\n{sequence}\n" for name, sequence in self.SEQUENCES.items()))
        (results / "core_alignment_header.embl").write_text(
            "FT   feature         1..4\nFT                   /label=geneA.aln\n"
            "FT   feature         5..10\nFT                   /label=geneB.aln\n")
        # What steps 4-6 leave behind: the sorted alignment and the rooted tree.
        tree_rdy = self.base / "pipeline_temp_core_gene_alignment" / "tree_rdy_fastas"
        tree_rdy.mkdir(parents=True)
        (tree_rdy / "core_gene_alignment_sorted.fasta").write_text(self.alignment.read_text())
        rooted = self.base / "rerooted_trees" / "core_gene_alignment.nwk"
        rooted.parent.mkdir()
        rooted.write_text(self.TREE)
        self.folder = self.base / "ecosim_output_core_gene_alignment"
        self.jar = self.base / "ecosim.jar"
        self.jar.write_text("")

    @staticmethod
    def ecotypes(length, names):
        """EcoSim's answer by the replicate's alignment length: on geneA's four columns every genome is an
        ecotype of its own, on geneB's six and on the whole alignment's ten there are TWO_ECOTYPES."""
        return [[name] for name in names] if length == 4 else [names[:3], names[3:]]

    def run_steps_7_to_9(self):
        # each_gene: the two replicates of one gene are geneA and geneB, whatever a seed would draw.
        with mock.patch.object(pipeline, "ECOSIM_JAR", str(self.jar)), fake_ecosim(self.ecotypes), \
                contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            run_tree_pipeline(str(self.alignment), 7, "outgroup", str(self.base), threads=1, stop_step=9,
                              gene_counts=[1], replicates=3, each_gene=True)

    def test_the_comparison_table_holds_every_replicate_step_8_stored(self):
        self.run_steps_7_to_9()
        self.assertEqual([(row["genes"], row["alignment_bp"])
                          for row in read_manifest(self.folder / "rarefaction_genes.csv")],
                         [("geneA.aln", "4"), ("geneB.aln", "6"), ("all", "10")])
        table = rows(self.folder / "rarefaction_comparison.csv")
        self.assertEqual([(row["file"], row["gene_count"], row["trial"], row["ecotype_count"]) for row in table],
                         [("sim_species_g1_t1", "1", "1", "6"), ("sim_species_g1_t2", "1", "2", "2")]
                         + [(f"full_core_genome_t{trial}", "2", str(trial), "2") for trial in (1, 2, 3)])
        self.assertEqual([(row["file"], row["ecotype_count"], row["criterion"], str(row["fit_ok"]))
                          for row in read_store(self.folder / STORE)],
                         [(row["file"], int(row["ecotype_count"]), row["criterion"], row["fit_ok"]) for row in table])
        # geneB's replicate and the whole core genome's three are the species' two ecotypes again.
        self.assertEqual([row["adjusted_rand_index"] for row in table], ["0.0000"] + ["1.0000"] * 4)

    def test_each_gene_number_and_the_whole_core_genome_are_summarised(self):
        self.run_steps_7_to_9()
        one_gene, whole = rows(self.folder / "rarefaction_by_gene_count.csv")
        # At one gene 6 and 2 ecotypes are as frequent, and of a tie the smallest number is given.
        self.assertEqual((one_gene["gene_count"], one_gene["replicates"], one_gene["mean_ecotypes"],
                          one_gene["modal_ecotypes"], one_gene["modal_replicates"]), ("1", "2", "4.0000", "2", "1"))
        self.assertEqual((whole["gene_count"], whole["replicates"], whole["mean_ecotypes"], whole["modal_ecotypes"],
                          whole["modal_replicates"]), ("2", "3", "2.0000", "2", "3"))
        # The whole core genome has its own column, the last: the share of its runs other than the one step 8
        # chose as the species' result.
        support = rows(self.folder / "ecotype_support.csv")
        self.assertEqual(list(support[0]), ["ecotype", "size", "support_g1", "support_all", "members"])
        self.assertEqual([(row["support_g1"], row["support_all"]) for row in support],
                         [("0.5000", "1.0000"), ("0.5000", "1.0000")])
        self.assertEqual(sorted(row["chosen"] for row in read_store(self.folder / STORE) if row["level"] == ALL_GENES),
                         [False, False, True])  # one of its three runs is the species' result
        self.assertEqual([row["file"] for row in rows(self.folder / "ecotype_summary.csv")], [FULL_CORE_XML])


# The folder the repository's commands are run from.
ROOT = Path(__file__).resolve().parent.parent
RAREFACTION_TABLES = ("rarefaction_comparison.csv", "rarefaction_by_gene_count.csv", "ecotype_support.csv")


class CommandTest(unittest.TestCase):
    """The module as a command, run from the repository's folder in a process of its own, each way it is
    started: `python steps/parsing.py <folder>` finds the other modules beside itself, and
    `python -m steps.parsing <folder>` in the package."""

    WAYS = (("steps/parsing.py",), ("-m", "steps.parsing"))

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)

    def folder_of(self, name, results):
        """A folder of EcoSim result files, {file name: text}."""
        folder = self.base / name
        folder.mkdir()
        for file_name, text in results.items():
            (folder / file_name).write_text(text)
        return folder

    @staticmethod
    def compared(folder):
        """Of each replicate in the comparison table: file, gene number, ecotypes, tolerance, fit."""
        return [(row["file"], row["gene_count"], row["ecotype_count"], row["criterion"], row["fit_ok"])
                for row in rows(folder / "rarefaction_comparison.csv")]

    def run_command(self, way, folder):
        """What the command printed for this folder. Where Python looks for modules is left to the command:
        the path of the test run is not handed on to it."""
        env = {name: value for name, value in os.environ.items() if name not in ("PYTHONPATH", "PYTHONSAFEPATH")}
        env["PYTHONDONTWRITEBYTECODE"] = "1"  # as python -B: no __pycache__ is left in the repository
        done = subprocess.run([sys.executable, *way, str(folder)], cwd=ROOT, env=env, capture_output=True, text=True)
        self.assertEqual(done.returncode, 0, done.stderr)
        return done.stdout.splitlines()

    def stores_without_a_replicate(self):
        """{what happened to it: its content} of stores that give no replicate: an empty file, one that was cut
        off while it was copied, and another file under its name."""
        whole = Path(write_store(self.base / STORE, [replicate(7, trial, THREE_ECOTYPES) for trial in range(1, 40)]))
        self.assertEqual(len(read_store(whole)), 39)  # as it was written it is read
        whole = whole.read_bytes()
        return {"empty": b"", "cut_off": whole[:len(whole) // 2], "another_file": b"not the replicates\n"}

    def test_in_a_folder_with_the_stored_replicates_the_tables_are_made_from_ecosims_rows(self):
        # What a run on the shared tree leaves: the species' result and the store of every replicate.
        species = {FULL_CORE_XML: result_xml(TWO_ECOTYPES, **FITTED)}
        ecosim = [replicate(1, 1, TWO_ECOTYPES, "2.00x", True, chosen=False),
                  replicate(1, 2, ONE_ECOTYPE, "5.00x", False, chosen=False),
                  replicate(3, 1, THREE_ECOTYPES, chosen=False),
                  *(replicate(9, trial, TWO_ECOTYPES, whole=True, chosen=trial == 1) for trial in (1, 2, 3))]
        # With --med the store also holds MED's number of nodes for the same gene subsets. And the rows of a
        # method that stored its clusters as EcoSim stores its ecotypes are no more EcoSim's than MED's are.
        subsets = [{key: row[key] for key in ("file", "level", "gene_count", "trial", "alignment_bp")}
                   for row in ecosim[:3]]
        others = other_method_rows("med", [(subset, 3) for subset in subsets])
        others.append({**replicate(3, 2, ONE_ECOTYPE), "method": "another_method"})
        expected = self.folder_of("expected", species)
        compare_to_full_core(expected, ecosim)
        for number, way in enumerate(self.WAYS):
            with self.subTest(" ".join(way)):
                folder = self.folder_of(f"stored_{number}", species)
                write_store(folder / STORE, ecosim + others)
                printed = self.run_command(way, folder)
                for name in RAREFACTION_TABLES:
                    self.assertEqual((folder / name).read_text(), (expected / name).read_text(), name)
                self.assertEqual(self.compared(folder),
                                 [("sim_species_g1_t1", "1", "2", "2.00x", "True"),
                                  ("sim_species_g1_t2", "1", "1", "5.00x", "False"),
                                  ("sim_species_g3_t1", "3", "3", "1.50x", "True")]
                                 + [(f"full_core_genome_t{trial}", "9", "2", "1.50x", "True") for trial in (1, 2, 3)])
                self.assertEqual([(row["gene_count"], row["replicates"], row["modal_ecotypes"])
                                  for row in rows(folder / "rarefaction_by_gene_count.csv")],
                                 [("1", "2", "1"), ("3", "1", "3"), ("9", "3", "2")])
                self.assertEqual(list(rows(folder / "ecotype_support.csv")[0]),
                                 ["ecotype", "size", "support_g1", "support_g3", "support_all", "members"])
                self.assertEqual(printed[-3:], [f"Saved {folder / name}" for name in RAREFACTION_TABLES])
                self.assertIn(f"{FULL_CORE_XML}: 2 ecotypes", printed)
                self.assertEqual(sorted(path.name for path in folder.iterdir()),
                                 sorted([FULL_CORE_XML, STORE, "ecotype_membership.csv", *RAREFACTION_TABLES]))

    def test_in_a_folder_with_a_result_file_per_replicate_the_tables_are_made_from_the_files_as_before(self):
        # What a run with a tree for every replicate leaves, and every run before the replicates were stored.
        results = {FULL_CORE_XML: result_xml(TWO_ECOTYPES, **FITTED),
                   "sim_species_g1_t1_results.xml": result_xml(TWO_ECOTYPES, **FITTED_LOOSER),
                   "sim_species_g1_t2_results.xml": result_xml(ONE_ECOTYPE, **NOT_FITTED),
                   "sim_species_g20_t1_results.xml": result_xml(THREE_ECOTYPES, **FITTED)}
        expected = self.folder_of("expected", results)
        compare_to_full_core(expected)
        for number, way in enumerate(self.WAYS):
            with self.subTest(" ".join(way)):
                folder = self.folder_of(f"files_{number}", results)
                printed = self.run_command(way, folder)
                for name in RAREFACTION_TABLES:
                    self.assertEqual((folder / name).read_text(), (expected / name).read_text(), name)
                self.assertEqual(self.compared(folder),
                                 [("sim_species_g1_t1_results.xml", "1", "2", "2.00x", "True"),
                                  ("sim_species_g1_t2_results.xml", "1", "1", "5.00x", "False"),
                                  ("sim_species_g20_t1_results.xml", "20", "3", "1.50x", "True")])
                # The number of ecotypes of every result file, and which genome is in which ecotype of each.
                self.assertEqual(printed[:5], ["Ecotype Counts per File:", f"{FULL_CORE_XML}: 2 ecotypes",
                                               "sim_species_g1_t1_results.xml: 2 ecotypes",
                                               "sim_species_g1_t2_results.xml: 1 ecotype",
                                               "sim_species_g20_t1_results.xml: 3 ecotypes"])
                membership = rows(folder / "ecotype_membership.csv")
                self.assertEqual(sorted({row["file"] for row in membership}), sorted(results))
                self.assertEqual([(row["taxon"], row["ecotype"]) for row in membership
                                  if row["file"] == "sim_species_g20_t1_results.xml"],
                                 [("a", "1"), ("b", "1"), ("c", "1"), ("d", "2"), ("e", "2"), ("f", "3")])
                self.assertEqual(printed[-3:], [f"Saved {folder / name}" for name in RAREFACTION_TABLES])
                self.assertFalse([line for line in printed if "stored replicates" in line])  # there is no store

    def test_stored_replicates_that_cannot_be_read_are_reported_and_the_result_files_are_compared(self):
        # The store is in the folder and gives no replicate: an empty file, one that was cut off while it was
        # copied, or another file under its name. The folder's result files are then all there is to compare.
        results = {FULL_CORE_XML: result_xml(TWO_ECOTYPES, **FITTED),
                   "sim_species_g1_t1_results.xml": result_xml(TWO_ECOTYPES, **FITTED_LOOSER),
                   "sim_species_g1_t2_results.xml": result_xml(ONE_ECOTYPE, **NOT_FITTED)}
        expected = self.folder_of("expected", results)
        compare_to_full_core(expected)
        for damage, content in self.stores_without_a_replicate().items():
            for number, way in enumerate(self.WAYS):
                with self.subTest(damage, way=" ".join(way)):
                    folder = self.folder_of(f"{damage}_{number}", results)
                    (folder / STORE).write_bytes(content)
                    self.assertEqual(read_store(folder / STORE), [])
                    printed = self.run_command(way, folder)
                    self.assertIn(f"No replicate can be read from the stored replicates ({STORE}): the replicates' "
                                  "result files in this folder are compared instead.", printed)
                    for name in RAREFACTION_TABLES:
                        self.assertEqual((folder / name).read_text(), (expected / name).read_text(), name)
                    self.assertEqual(self.compared(folder),
                                     [("sim_species_g1_t1_results.xml", "1", "2", "2.00x", "True"),
                                      ("sim_species_g1_t2_results.xml", "1", "1", "5.00x", "False")])
                    self.assertEqual(printed[-3:], [f"Saved {folder / name}" for name in RAREFACTION_TABLES])

    def test_stored_replicates_that_are_read_are_not_reported(self):
        species = {FULL_CORE_XML: result_xml(TWO_ECOTYPES, **FITTED)}
        folder = self.folder_of("stored", species)
        write_store(folder / STORE, [replicate(1, 1, TWO_ECOTYPES)])
        printed = self.run_command(self.WAYS[0], folder)
        self.assertFalse([line for line in printed if "stored replicates" in line])
        self.assertEqual(self.compared(folder), [("sim_species_g1_t1", "1", "2", "1.50x", "True")])

    def test_where_the_store_cannot_be_read_and_no_replicate_has_a_result_file_the_tables_are_left_as_they_are(self):
        # What a run on the shared tree leaves has no result file of a replicate: the species' result, the
        # store, and the tables step 9 made from the store. With the store damaged there is nothing to
        # compare. The command must not say that result files are compared: it says that the tables stay as
        # they are, and they do.
        species = {FULL_CORE_XML: result_xml(TWO_ECOTYPES, **FITTED)}
        ecosim = [replicate(1, 1, TWO_ECOTYPES, chosen=False), replicate(1, 2, ONE_ECOTYPE, chosen=False),
                  *(replicate(9, trial, TWO_ECOTYPES, whole=True, chosen=trial == 1) for trial in (1, 2, 3))]
        for damage, content in self.stores_without_a_replicate().items():
            for number, way in enumerate(self.WAYS):
                with self.subTest(damage, way=" ".join(way)):
                    folder = self.folder_of(f"shared_tree_{damage}_{number}", species)
                    self.assertEqual(len(compare_to_full_core(folder, ecosim)), len(RAREFACTION_TABLES))
                    tables = {name: (folder / name).read_bytes() for name in RAREFACTION_TABLES}
                    (folder / STORE).write_bytes(content)
                    self.assertEqual(read_store(folder / STORE), [])
                    printed = self.run_command(way, folder)
                    self.assertIn(f"No replicate can be read from the stored replicates ({STORE}), and this folder "
                                  "has no replicate result file either: the rarefaction's tables are left as they "
                                  "are.", printed)
                    self.assertFalse([line for line in printed if "compared" in line or line.startswith("Saved ")])
                    self.assertEqual({name: (folder / name).read_bytes() for name in RAREFACTION_TABLES}, tables)
                    # The rest of the command is done as ever.
                    self.assertEqual(printed[:2], ["Ecotype Counts per File:", f"{FULL_CORE_XML}: 2 ecotypes"])

    def test_a_result_of_one_ecotype_is_listed_in_the_singular(self):
        folder = self.folder_of("one_ecotype", {FULL_CORE_XML: result_xml(ONE_ECOTYPE, **FITTED),
                                                "sim_species_g1_t1_results.xml": result_xml(TWO_ECOTYPES, **FITTED)})
        printed = self.run_command(self.WAYS[0], folder)
        self.assertEqual(printed[:3], ["Ecotype Counts per File:", f"{FULL_CORE_XML}: 1 ecotype",
                                       "sim_species_g1_t1_results.xml: 2 ecotypes"])


# Unrooted, as step 5 saves it: the outgroup hangs off a three-way root and only internal branches
# carry a support value, so the branch between the outgroup and the whole ingroup has none.
SUPPORT_TREE = ("(outgroup:0.05,(a:0.001,b:0.001)0.990:0.002,"
                "((c:0.001,d:0.001)0.120:0.002,(e:0.001,f:0.001)0.870:0.002)0.650:0.001);")


def tree_support(ecotypes):
    """ecotype_tree_support.csv for {number: members}, as {number: (size, is_clade, sh_support)}."""
    xml = "".join(f'<ecotype number="{n}">' + "".join(f'<member name="{m}"/>' for m in members) + "</ecotype>"
                  for n, members in ecotypes.items())
    with tempfile.TemporaryDirectory() as d:
        folder = Path(d)
        (folder / "results.xml").write_text(
            '<root><phylogeny><outgroup value="outgroup"/></phylogeny>'
            f"<demarcation><ecotypes>{xml}</ecotypes></demarcation></root>")
        (folder / "support.nwk").write_text(SUPPORT_TREE)
        with open(write_tree_support(folder / "results.xml", folder / "support.nwk", folder / "out.csv"),
                  newline="") as f:
            return {int(r["ecotype"]): (int(r["size"]), r["is_clade"], r["sh_support"]) for r in csv.DictReader(f)}


class TreeSupportTest(unittest.TestCase):
    def test_whole_ingroup_in_one_ecotype_is_a_clade_without_a_support_value(self):
        self.assertEqual(tree_support({1: "abcdef"}), {1: (6, "True", "")})

    def test_clades_split_ecotypes_and_single_members_are_told_apart(self):
        self.assertEqual(tree_support({1: "ab", 2: "ce", 3: "d", 4: "f"}),
                         {1: (2, "True", "0.990"), 2: (2, "False", ""), 3: (1, "", ""), 4: (1, "", "")})
        self.assertEqual(tree_support({1: "ab", 2: "cdef"}), {1: (2, "True", "0.990"), 2: (4, "True", "0.650")})


class ClassifyEcotypeTest(unittest.TestCase):
    """What one replicate did with one full-core ecotype: (outcome, pieces, best Jaccard overlap)."""

    ECOTYPE = frozenset("abcd")

    def classify(self, *replicate):
        return classify_ecotype(self.ECOTYPE, {frozenset(members) for members in replicate})

    def test_the_same_members_are_exact(self):
        self.assertEqual(self.classify("abcd", "ef"), ("exact", 1, 1.0))

    def test_whole_replicate_ecotypes_that_add_up_to_it_are_a_split_with_that_many_pieces(self):
        self.assertEqual(self.classify("ab", "cd", "ef"), ("split", 2, 0.5))
        self.assertEqual(self.classify("a", "b", "cd", "ef"), ("split", 3, 0.5))

    def test_an_ecotype_wholly_inside_a_larger_one_is_lumped(self):
        self.assertEqual(self.classify("abcde", "f"), ("lumped", 1, 0.8))
        self.assertEqual(classify_ecotype({"e"}, {frozenset("abcde"), frozenset("f")}), ("lumped", 1, 0.2))

    def test_members_grouped_with_outsiders_in_part_are_mixed(self):
        outcome, pieces, jaccard = self.classify("abe", "cd", "f")
        self.assertEqual((outcome, pieces), ("mixed", 2))
        self.assertEqual(jaccard, 0.5)  # {c, d}: 2 shared of 4; {a, b, e} has 2 shared of 5

    def test_members_the_replicate_left_out_are_mixed_not_split(self):
        self.assertEqual(self.classify("ab", "c")[0], "mixed")
        self.assertEqual(self.classify("ef"), ("mixed", 0, 0.0))


class ReferencePositionTest(unittest.TestCase):
    """Where the full core result's ecotype count lies among the draws' (parsing.reference_position)."""

    def test_position_is_outside_when_fewer_than_one_draw_in_twenty_is_on_its_side(self):
        self.assertEqual(reference_position(27, [29] * 20), "coarser")
        self.assertEqual(reference_position(27, [25] + [29] * 19), "within")  # 1 of 20 is as coarse
        self.assertEqual(reference_position(27, [27] + [29] * 19), "within")  # a draw equal to it counts
        self.assertEqual(reference_position(62, [30] * 20), "finer")
        self.assertEqual(reference_position(45, [36, 45, 62] * 7), "within")


if __name__ == "__main__":
    unittest.main()
