"""Run from the repo root: python -m unittest steps.test_parsing"""
import contextlib
import csv
import io
import tempfile
import unittest
from pathlib import Path

from pipeline import run_tree_pipeline
from steps.parsing import FULL_CORE_XML, compare_to_full_core, parse_ecosim_xml, write_tree_support

TWO_ECOTYPES = (("a", "b", "c"), ("d", "e", "f"))
ONE_ECOTYPE = (("a", "b", "c", "d", "e", "f"),)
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


if __name__ == "__main__":
    unittest.main()
