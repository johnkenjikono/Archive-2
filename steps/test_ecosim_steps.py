"""Run from the repo root: python -m unittest steps.test_ecosim_steps"""
import contextlib
import io
import os
import random
import re
import shutil
import subprocess
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path
from unittest import mock

import pipeline
from steps import ecosim_steps
from steps.ecosim_steps import (EcoSimSteps, EcoSimStepsError, MODES, START_CRITERION, _complete, project_length,
                                read_fit, replicate_project)
from steps.parsing import parse_ecosim_xml
from steps.run_ecosim import jar_beside_the_right_helpers

# A project as EcoSim saves it after every stage, cut down to what the pipeline reads and writes.
PROJECT = """<?xml version="1.0" encoding="UTF-8"?>
<ecosim type="savefile" version="2.1.8">
  <criterion value="1"/>
  <phylogeny size="3" length="91030">
    <outgroup value="outgroup"/>
    <tree value="(outgroup:1,(a:0.1,(b:0.1,c:0.1):0.1):0.1);"/>
  </phylogeny>
  <binning>
    <bins size="2">
      <bin crit="0.999000" value="2"/>
      <bin crit="1.000000" value="3"/>
    </bins>
  </binning>
  <estimate>
    <result npop="2" omega="0.002" sigma="0.1"/>
    <omega slope="-0.002" intercept="5.0"/>
    <sigma slope="-0.1" intercept="6.7"/>
  </estimate>
  <hillclimb>
    <result npop="3" omega="0.004" sigma="0.25" likelihood="0.015000"/>
  </hillclimb>
  <npopCI>
    <lower value="2" likelihood="0.005"/>
    <upper value="5" likelihood="0.008"/>
  </npopCI>
  <omegaCI>
    <lower value="0.004" likelihood="0.015"/>
    <upper value="0.004" likelihood="0.015"/>
  </omegaCI>
  <sigmaCI>
    <lower value="0.08" likelihood="0.009"/>
    <upper value="2.3" likelihood="0.003"/>
  </sigmaCI>
  <demarcation>
    <method value="monophyly"/>
    <ecotypes size="2">
      <ecotype number="1" size="1">
        <member name="a"/>
      </ecotype>
      <ecotype number="2" size="2">
        <member name="b"/>
        <member name="c"/>
      </ecotype>
    </ecotypes>
  </demarcation>
</ecosim>
"""
FIT = {"npop": 3, "omega": 0.004, "sigma": 0.25, "likelihood": 0.015, "criterion": 1, "length": 91030}
# The starting estimate in PROJECT, as read_fit hands it on with the fit: its two lines as (slope, intercept).
ESTIMATE = {"npop": 2, "omega": 0.002, "sigma": 0.1, "omega_line": (-0.002, 5.0), "sigma_line": (-0.1, 6.7)}
# The hill climb's result in PROJECT, and the tree PROJECT holds.
FITTED = '    <result npop="3" omega="0.004" sigma="0.25" likelihood="0.015000"/>\n'
PROJECT_TREE = "(outgroup:1,(a:0.1,(b:0.1,c:0.1):0.1):0.1);"


def sections(text):
    return [child.tag for child in ET.fromstring(text)]


def the_fit(read):
    """What read_fit gave, without the starting estimate that comes with it."""
    return {name: value for name, value in read.items() if name != "estimate"}


def estimate_in(text):
    """The starting estimate a project holds, as numbers: (npop, omega, sigma, omega's line, sigma's line)."""
    estimate = ET.fromstring(text).find("estimate")
    result = estimate.find("result")
    return (int(result.get("npop")), float(result.get("omega")), float(result.get("sigma")),
            *((float(estimate.find(line).get("slope")), float(estimate.find(line).get("intercept")))
              for line in ("omega", "sigma")))


def fitted_as(**stated):
    """PROJECT with these values in its hill climb's result; None leaves the attribute out."""
    values = {"npop": "3", "omega": "0.004", "sigma": "0.25", "likelihood": "0.015000", **stated}
    result = " ".join(f'{name}="{value}"' for name, value in values.items() if value is not None)
    assert PROJECT.count(FITTED) == 1
    return PROJECT.replace(FITTED, f"    <result {result}/>\n")


class ReplicateProjectTest(unittest.TestCase):
    def test_a_replicate_is_the_tree_and_its_bins_at_another_length_and_nothing_fitted(self):
        text = replicate_project(PROJECT, 910)
        self.assertEqual(sections(text), ["criterion", "phylogeny", "binning"])
        self.assertEqual(project_length(text), 910)
        root = ET.fromstring(text)
        # The tolerance a new run starts at, whatever the saved project had ended at.
        self.assertEqual(root.find("criterion").get("value"), str(START_CRITERION))
        self.assertEqual(root.find("phylogeny/tree").get("value"), "(outgroup:1,(a:0.1,(b:0.1,c:0.1):0.1):0.1);")
        self.assertEqual(root.find("phylogeny").get("size"), "3")
        self.assertEqual(len(root.findall("binning/bins/bin")), 2)

    def test_with_a_fit_the_replicate_holds_it_for_the_demarcation(self):
        text = replicate_project(PROJECT, 91030, FIT)
        self.assertEqual(sections(text), ["criterion", "phylogeny", "binning", "estimate", "hillclimb"])
        root = ET.fromstring(text)
        self.assertEqual(root.find("criterion").get("value"), "1")  # the fit's own tolerance
        result = root.find("hillclimb/result")
        self.assertEqual((result.get("npop"), float(result.get("omega")), float(result.get("sigma")),
                          float(result.get("likelihood"))), ("3", 0.004, 0.25, 0.015))
        self.assertEqual(the_fit(read_fit_text(text)), FIT)

    def test_the_fits_rates_are_converted_to_the_replicates_length(self):
        # EcoSim counts time in substitutions over the whole sequence: on a tenth of the alignment the same
        # history is a tenth of the substitutions, so its rates per substitution are ten times as large.
        result = ET.fromstring(replicate_project(PROJECT, 9103, FIT)).find("hillclimb/result")
        self.assertAlmostEqual(float(result.get("omega")), 0.04)
        self.assertAlmostEqual(float(result.get("sigma")), 2.5)
        self.assertEqual(result.get("npop"), "3")

    def test_with_a_fit_the_replicate_states_its_own_length_and_keeps_the_tree_and_its_bins(self):
        text = replicate_project(PROJECT, 9103, FIT)
        root = ET.fromstring(text)
        self.assertEqual((project_length(text), root.find("phylogeny").get("length")), (9103, "9103"))
        self.assertEqual((root.find("phylogeny").get("size"), root.find("phylogeny/outgroup").get("value"),
                          root.find("phylogeny/tree").get("value")), ("3", "outgroup", PROJECT_TREE))
        self.assertEqual([(level.get("crit"), level.get("value")) for level in root.findall("binning/bins/bin")],
                         [("0.999000", "2"), ("1.000000", "3")])

    def test_the_fit_is_written_where_ecosim_reads_it_at_the_replicates_length(self):
        # EcoSim reads a fit from <hillclimb><result> and stops without the <estimate> before it: a result
        # and the slope and intercept of two lines. On a tenth of the alignment each rate is ten times as
        # large; the number of ecotypes and the likelihood are no rates, and stay.
        root = ET.fromstring(replicate_project(PROJECT, 9103, FIT))
        self.assertEqual([child.tag for child in root][-3:], ["binning", "estimate", "hillclimb"])
        # The base's own estimate (npop 2) and hill climb are not left beside the fit's.
        self.assertEqual((len(root.findall("estimate/result")), len(root.findall("hillclimb/result"))), (1, 1))
        for where in ("hillclimb/result", "estimate/result"):
            with self.subTest(where):
                result = root.find(where)
                self.assertEqual(result.get("npop"), "3")
                self.assertAlmostEqual(float(result.get("omega")), 0.04)
                self.assertAlmostEqual(float(result.get("sigma")), 2.5)
        self.assertEqual(float(root.find("hillclimb/result").get("likelihood")), 0.015)
        for rate, slope in (("omega", -0.04), ("sigma", -2.5)):
            with self.subTest(line=rate):
                line = root.find(f"estimate/{rate}")
                self.assertAlmostEqual(float(line.get("slope")), slope)
                self.assertEqual(float(line.get("intercept")), 0.0)

    def test_the_fits_own_starting_estimate_goes_with_it_converted_to_the_replicates_length(self):
        # EcoSim saves the estimate again with the result, and the species' result is such a file: it must
        # hold the estimate EcoSim made, not the fit under the estimate's name. The estimate's two lines are
        # fitted to points at (1 - identity level) x length, so on a tenth of the alignment their slopes,
        # which are its two rates, are ten times as steep; their intercepts and its npop are as they were.
        fit = read_fit_text(PROJECT)
        self.assertEqual(fit["estimate"], ESTIMATE)
        self.assertEqual(estimate_in(replicate_project(PROJECT, 91030, fit)),
                         (2, 0.002, 0.1, (-0.002, 5.0), (-0.1, 6.7)))  # at the fit's own length: as EcoSim saved it
        npop, omega, sigma, omega_line, sigma_line = estimate_in(replicate_project(PROJECT, 9103, fit))
        self.assertEqual((npop, omega_line[1], sigma_line[1]), (2, 5.0, 6.7))
        for got, expected in ((omega, 0.02), (sigma, 1.0), (omega_line[0], -0.02), (sigma_line[0], -1.0)):
            self.assertAlmostEqual(got, expected)
        # The fit itself is converted as before, whatever estimate comes with it.
        result = ET.fromstring(replicate_project(PROJECT, 9103, fit)).find("hillclimb/result")
        self.assertEqual(result.get("npop"), "3")
        self.assertAlmostEqual(float(result.get("omega")), 0.04)
        self.assertAlmostEqual(float(result.get("sigma")), 2.5)

    def test_an_estimate_handed_on_twice_is_the_one_it_started_as(self):
        fit = read_fit_text(PROJECT)
        back = read_fit_text(replicate_project(PROJECT, 91030, read_fit_text(replicate_project(PROJECT, 9103, fit))))
        self.assertEqual((back["estimate"]["npop"], back["estimate"]["omega_line"][1]), (2, 5.0))
        for name in ("omega", "sigma"):
            self.assertAlmostEqual(back["estimate"][name], ESTIMATE[name])
            self.assertAlmostEqual(back["estimate"][f"{name}_line"][0], ESTIMATE[f"{name}_line"][0])

    def test_a_fit_whose_estimate_cannot_be_read_stands_in_for_it(self):
        # EcoSim loads no fit without an estimate before it. Where the fit's file had none that can be handed
        # on (EcoSim found no estimate and wrote NaN, or the section is not there), the fit takes its place;
        # the demarcation does not use it.
        cases = {"no estimate was found": PROJECT.replace('slope="-0.1" intercept="6.7"', 'slope="NaN" intercept="NaN"'),
                 "a rate that is not a number": PROJECT.replace('npop="2" omega="0.002"', 'npop="1" omega="NaN"'),
                 "a line without its intercept": PROJECT.replace(' intercept="5.0"', ""),
                 "no section": re.sub(r"  <estimate>.*?</estimate>\n", "", PROJECT, flags=re.S),
                 "a fit made up without one": None}
        for case, text in cases.items():
            with self.subTest(case):
                fit = FIT if text is None else read_fit_text(text)
                self.assertEqual(the_fit(fit), FIT)
                self.assertIsNone(fit.get("estimate"))
                npop, omega, sigma, omega_line, sigma_line = estimate_in(replicate_project(PROJECT, 9103, fit))
                self.assertEqual((npop, omega_line[1], sigma_line[1]), (3, 0.0, 0.0))
                for got, expected in ((omega, 0.04), (sigma, 2.5), (omega_line[0], -0.04), (sigma_line[0], -2.5)):
                    self.assertAlmostEqual(got, expected)

    def test_a_fit_read_from_a_replicate_is_the_fit_at_that_replicates_length(self):
        # So it can be handed on from there: taken back to the length it was fitted at, the rates are the fit's.
        at_a_tenth = read_fit_text(replicate_project(PROJECT, 9103, FIT))
        self.assertEqual((at_a_tenth["npop"], at_a_tenth["likelihood"], at_a_tenth["criterion"], at_a_tenth["length"]),
                         (3, 0.015, 1, 9103))
        self.assertAlmostEqual(at_a_tenth["omega"], 0.04)
        back = read_fit_text(replicate_project(PROJECT, 91030, at_a_tenth))
        self.assertAlmostEqual(back["omega"], FIT["omega"])
        self.assertAlmostEqual(back["sigma"], FIT["sigma"])
        self.assertEqual({name: back[name] for name in ("npop", "likelihood", "criterion", "length")},
                         {name: FIT[name] for name in ("npop", "likelihood", "criterion", "length")})

    def test_without_a_fit_nothing_of_an_earlier_fit_or_its_ecotypes_is_left(self):
        text = replicate_project(PROJECT, 910)
        for left in ("estimate", "hillclimb", "CI>", "demarcation", "ecotype", "npop", "likelihood"):
            self.assertNotIn(left, text)
        self.assertIsNone(read_fit_text(text))
        # A project that holds no fit stays as it is, at the new length.
        again = replicate_project(text, 77)
        self.assertEqual((sections(again), project_length(again)), (["criterion", "phylogeny", "binning"], 77))
        self.assertEqual(again.replace('length="77"', 'length="910"'), text)

    def test_small_rates_are_written_the_way_ecosim_reads_them(self):
        # EcoSim's number parser (Java's) takes 3.5E-6. Of Python's own 3.5e-06 it reads the 3.5 and stops,
        # and of 1e+16 the 1: a fit on a long alignment, whose rates are that small, would be another fit.
        fit = dict(FIT, omega=3.5e-06, sigma=7.25e-05, likelihood=2e-05)
        text = replicate_project(PROJECT, 91030, fit)
        result = ET.fromstring(text).find("hillclimb/result")
        self.assertEqual((result.get("omega"), result.get("sigma"), result.get("likelihood")),
                         ("3.5E-6", "7.25E-5", "2E-5"))
        estimate = ET.fromstring(text).find("estimate")
        self.assertEqual((estimate.find("result").get("omega"), estimate.find("omega").get("slope"),
                          estimate.find("sigma").get("slope")), ("3.5E-6", "-3.5E-6", "-7.25E-5"))
        self.assertEqual(the_fit(read_fit_text(text)), fit)  # the same numbers, read here
        large = ET.fromstring(replicate_project(PROJECT, 1, dict(FIT, sigma=2.5e15))).find("hillclimb/result")
        self.assertEqual(large.get("sigma"), "2.27575E20")  # and no "+" before an exponent, which stops it too
        self.assertNotRegex(replicate_project(PROJECT, 7, fit), r"\d[eE]\+|\de")

    def test_a_file_that_is_not_an_ecosim_project_is_refused(self):
        for case, text in {"no length": PROJECT.replace(' length="91030"', ""),
                           "no tolerance": PROJECT.replace('  <criterion value="1"/>\n', "")}.items():
            with self.subTest(case), self.assertRaises(ValueError):
                replicate_project(text, 10)
        with self.assertRaises(ValueError):
            project_length("<ecosim/>")

    def test_a_text_that_does_not_end_as_a_save_file_is_not_given_a_fit(self):
        # The fit is written before the end of the file; where there is none it would be left out without a
        # word, and the replicate be demarcated with no fit at all. (The length and the tolerance are there.)
        cut_off = PROJECT[:PROJECT.index("</ecosim>")]
        with self.assertRaisesRegex(ValueError, "save file"):
            replicate_project(cut_off, 10, FIT)

    def test_the_base_project_is_left_as_it_was(self):
        before = PROJECT
        replicate_project(PROJECT, 5, FIT)
        self.assertEqual(PROJECT, before)


def read_fit_text(text):
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "project.xml"
        path.write_text(text)
        return read_fit(path)


class ReadFitTest(unittest.TestCase):
    def test_reads_the_fit_with_the_tolerance_and_the_length_it_was_made_at(self):
        self.assertEqual(read_fit_text(PROJECT), {**FIT, "estimate": ESTIMATE})

    def test_a_file_without_a_whole_fit_gives_none(self):
        cases = {"no hill climb": replicate_project(PROJECT, 10),
                 "no likelihood": PROJECT.replace(' likelihood="0.015000"', ""),
                 "a value that is no number": PROJECT.replace('npop="3"', 'npop="many"'),
                 # EcoSim saves such a fit and cannot read it back.
                 "a rate that is not finite": PROJECT.replace('sigma="0.25" likelihood', 'sigma="Infinity" likelihood'),
                 "a likelihood that is not a number": PROJECT.replace('likelihood="0.015000"', 'likelihood="NaN"'),
                 "not xml": "<ecosim>"}
        for case, text in cases.items():
            with self.subTest(case):
                self.assertIsNone(read_fit_text(text))
        self.assertIsNone(read_fit("/no/such/file.xml"))

    def test_a_fit_whose_rates_or_likelihood_are_not_finite_gives_none(self):
        # As Java writes such numbers. EcoSim saves the fit, demarcates with it, and cannot read it back.
        self.assertEqual(the_fit(read_fit_text(fitted_as())), FIT)  # the stand-in itself is read as PROJECT is
        for name in ("omega", "sigma", "likelihood"):
            for value in ("NaN", "Infinity", "-Infinity"):
                with self.subTest(**{name: value}):
                    self.assertIsNone(read_fit_text(fitted_as(**{name: value})))

    def test_a_fit_that_lacks_one_of_its_values_gives_none(self):
        cases = {f"no {name}": fitted_as(**{name: None}) for name in ("npop", "omega", "sigma", "likelihood")}
        cases.update({"a hill climb without a result": PROJECT.replace(FITTED, ""),
                      "no tolerance": PROJECT.replace('  <criterion value="1"/>\n', ""),
                      "a tolerance without its value": PROJECT.replace('<criterion value="1"/>', "<criterion/>"),
                      "no phylogeny": re.sub(r"  <phylogeny.*?</phylogeny>\n", "", PROJECT, flags=re.S),
                      "no alignment length": PROJECT.replace(' length="91030"', "")})
        for case, text in cases.items():
            with self.subTest(case):
                self.assertNotEqual(text, PROJECT)
                self.assertEqual(ET.fromstring(text).tag, "ecosim")  # well-formed: one value is all it lacks
                self.assertIsNone(read_fit_text(text))


class CompleteTest(unittest.TestCase):
    """What EcoSim must have saved for a step to count as done."""

    def complete(self, text, mode):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "result.xml"
            path.write_text(text)
            return _complete(path, mode)

    def test_each_step_needs_what_it_is_run_for(self):
        binned = replicate_project(PROJECT, 10)
        fitted = replicate_project(PROJECT, 10, FIT)
        self.assertTrue(self.complete(binned, "prepare"))
        self.assertFalse(self.complete(binned.replace('      <bin crit="0.999000" value="2"/>\n', "")
                                       .replace('      <bin crit="1.000000" value="3"/>\n', ""), "prepare"))
        for mode in ("fit", "demarcation"):
            with self.subTest(mode):
                self.assertTrue(self.complete(PROJECT, mode))
                self.assertFalse(self.complete(binned, mode))  # no fit
                self.assertFalse(self.complete(fitted, mode))  # a fit and no ecotypes
        # An interval EcoSim cannot narrow is left out of its file, so the fit is all that is asked for.
        self.assertTrue(self.complete(fitted, "intervals"))
        self.assertFalse(self.complete(binned, "intervals"))

    def test_a_cut_off_file_or_another_kind_of_file_is_not_complete(self):
        for mode in ("prepare", "fit", "demarcation", "intervals"):
            with self.subTest(mode):
                self.assertFalse(self.complete(PROJECT[:300], mode))
                self.assertFalse(self.complete("<html/>", mode))
                self.assertFalse(self.complete(PROJECT.replace("<tree ", "<shrub "), mode))
        self.assertFalse(_complete("/no/such/file.xml", "fit"))

    def test_ecotypes_without_a_fit_are_the_result_of_no_step_but_the_first(self):
        # EcoSim saves a stage only if it ran: this is its file when the hill climb did not.
        no_fit = re.sub(r"  <hillclimb>.*?</hillclimb>\n", "", PROJECT, flags=re.S)
        self.assertEqual(sections(no_fit), [name for name in sections(PROJECT) if name != "hillclimb"])
        self.assertEqual(len(ET.fromstring(no_fit).findall("demarcation/ecotypes/ecotype")), 2)
        for mode in MODES:
            with self.subTest(mode):
                self.assertFalse(self.complete(no_fit, mode))
        self.assertTrue(self.complete(no_fit, "prepare"))  # which is run for the tree and its bins alone

    def test_a_demarcation_that_holds_no_ecotype_is_not_one(self):
        empty = re.sub(r'    <ecotypes size="2">.*?</ecotypes>\n', '    <ecotypes size="0">\n    </ecotypes>\n',
                       PROJECT, flags=re.S)
        root = ET.fromstring(empty)
        self.assertEqual((len(root.findall("demarcation/ecotypes")), len(root.findall(".//ecotype"))), (1, 0))
        for mode in ("fit", "demarcation"):
            with self.subTest(mode):
                self.assertFalse(self.complete(empty, mode))
        self.assertTrue(self.complete(empty, "intervals"))  # they are the fit's, and the fit is there

    def test_another_programs_file_is_not_complete_whatever_it_holds(self):
        other = PROJECT.replace("<ecosim ", "<project ").replace("</ecosim>", "</project>")
        self.assertEqual(sections(other), sections(PROJECT))
        for mode in ("prepare", *MODES):
            with self.subTest(mode):
                self.assertFalse(self.complete(other, mode))


class JarBesideItsHelpersTest(unittest.TestCase):
    """EcoSim takes the helper programs beside its jar before those of the folder it is started in."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name).resolve()
        # The repository's layout: the jar beside the Apple-silicon helpers, the others in folders of their own.
        (self.base / "tools" / "bin").mkdir(parents=True)
        (self.base / "tools" / "linux" / "bin").mkdir(parents=True)
        self.jar = self.base / "tools" / "ecosim.jar"
        self.jar.write_text("jar")
        self.scratch = self.base / "scratch"

    def test_the_jar_beside_the_helpers_that_are_wanted_is_used_as_it_is(self):
        self.assertEqual(jar_beside_the_right_helpers(self.jar, self.base / "tools", self.scratch), str(self.jar))
        self.assertFalse(self.scratch.exists())

    def test_a_jar_with_no_helpers_beside_it_is_used_as_it_is(self):
        # As in the Modal image: the jar alone in one folder, the helpers in another.
        alone = self.base / "repo" / "ecosim.jar"
        alone.parent.mkdir()
        alone.write_text("jar")
        self.assertEqual(jar_beside_the_right_helpers(alone, self.base / "tools" / "linux", self.scratch), str(alone))

    def test_a_jar_beside_other_helpers_is_run_from_a_copy_that_has_none_beside_it(self):
        used = Path(jar_beside_the_right_helpers(self.jar, self.base / "tools" / "linux", self.scratch))
        self.assertEqual(used, self.scratch / "ecosim.jar")
        self.assertEqual(used.read_text(), "jar")
        self.assertFalse((used.parent / "bin").exists())

    def test_the_copy_follows_a_jar_that_was_replaced(self):
        used = Path(jar_beside_the_right_helpers(self.jar, self.base / "tools" / "linux", self.scratch))
        self.jar.write_text("a newer jar")
        later = used.stat().st_mtime + 10
        os.utime(self.jar, (later, later))
        again = Path(jar_beside_the_right_helpers(self.jar, self.base / "tools" / "linux", self.scratch))
        self.assertEqual(again.read_text(), "a newer jar")

    def test_the_copy_is_this_jar_whatever_the_dates_of_the_two_files_say(self):
        # Another jar under the same name that is older than the copy: a build checked out again, or the
        # jar an earlier run was pointed to. The copy is the jar byte for byte, or it is made again.
        linux = self.base / "tools" / "linux"
        used = Path(jar_beside_the_right_helpers(self.jar, linux, self.scratch))
        self.jar.write_text("another build, of the same size as none")
        earlier = used.stat().st_mtime - 1000
        os.utime(self.jar, (earlier, earlier))
        self.assertEqual(Path(jar_beside_the_right_helpers(self.jar, linux, self.scratch)).read_text(),
                         "another build, of the same size as none")
        # Of the same length and with the same date: still told apart.
        self.jar.write_text("another build, of the same size as nonE")
        same = used.stat().st_mtime
        os.utime(self.jar, (same, same))
        os.utime(used, (same, same))
        self.assertEqual(Path(jar_beside_the_right_helpers(self.jar, linux, self.scratch)).read_text(),
                         "another build, of the same size as nonE")

    def test_a_copy_that_is_the_jar_is_not_made_again(self):
        linux = self.base / "tools" / "linux"
        used = Path(jar_beside_the_right_helpers(self.jar, linux, self.scratch))
        before = used.stat().st_ino
        with mock.patch("steps.run_ecosim.shutil.copy2", side_effect=AssertionError("copied again")):
            self.assertEqual(Path(jar_beside_the_right_helpers(self.jar, linux, self.scratch)), used)
        self.assertEqual(used.stat().st_ino, before)

    def test_a_helper_folder_that_does_not_exist_still_gets_the_copy(self):
        # EcoSim then says itself that its programs were not found, instead of running the wrong ones.
        used = jar_beside_the_right_helpers(self.jar, self.base / "nowhere", self.scratch)
        self.assertEqual(Path(used), self.scratch / "ecosim.jar")

    def test_the_batch_runner_starts_ecosim_from_such_a_copy_too(self):
        from steps import run_ecosim
        fastas = self.base / "fastas"
        fastas.mkdir()
        (fastas / "full_core_genome.fasta").write_text(">outgroup\nAC\n>a\nAC\n")
        tree = self.base / "rooted.nwk"
        tree.write_text("(outgroup:1,a:1);")
        started = []

        def java(cmd, **kwargs):
            started.append((cmd[cmd.index("-jar") + 1], kwargs.get("cwd")))
            return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")

        with mock.patch.object(run_ecosim.shutil, "which", return_value="/usr/bin/java"), \
                mock.patch.object(run_ecosim.subprocess, "run", side_effect=java), \
                contextlib.redirect_stdout(io.StringIO()):
            run_ecosim.run_ecosim_batch(fastas, full_tree_path=tree, output_dir=self.base / "out",
                                        ecosim_jar=str(self.jar), ecosim_dir=str(self.base / "tools" / "linux"))
        (jar, cwd), = started
        self.assertNotEqual(Path(jar), self.jar)
        self.assertEqual(Path(jar).name, "ecosim.jar")
        self.assertFalse((Path(jar).parent / "bin").exists())
        self.assertEqual(Path(cwd), self.base / "tools" / "linux")


class StepsProgramTest(unittest.TestCase):
    """EcoSimSteps with the java and javac calls replaced."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name).resolve()
        self.jar = self.base / "ecosim.jar"
        self.jar.write_text("jar")
        (self.base / "ecosim" / "bin").mkdir(parents=True)
        self.calls = []

    def steps(self, java=None, javac_ok=True, which=lambda name: f"/usr/bin/{name}", scratch=None,
              javac_says="EcoSimSteps.java:40: error: cannot find symbol", javac=None, jar=None, ecosim_dir=None):
        """An EcoSimSteps whose java calls go to java(cmd, **kwargs). The compiler leaves the program's class
        file and exits 0, or with javac_ok False exits 1 and says javac_says; javac(cmd, **kwargs), if given,
        stands in for the compiler instead. jar, ecosim_dir: other than setUp's jar and helper folder."""
        def run(cmd, **kwargs):
            self.calls.append((cmd, kwargs))
            if cmd[0] == "javac":
                if javac:
                    return javac(cmd, **kwargs)
                if javac_ok:
                    (Path(cmd[cmd.index("-d") + 1]) / "EcoSimSteps.class").write_text("class")
                return subprocess.CompletedProcess(cmd, 0 if javac_ok else 1, stdout="", stderr=javac_says)
            return java(cmd, **kwargs)

        patches = [mock.patch.object(ecosim_steps.shutil, "which", side_effect=which),
                   mock.patch.object(ecosim_steps.subprocess, "run", side_effect=run)]
        for patch in patches:
            patch.start()
            self.addCleanup(patch.stop)
        return EcoSimSteps(jar or self.jar, ecosim_dir or self.base / "ecosim", scratch or self.base / "scratch")

    def saves(self, text, stdout="", status=0):
        """A java call that writes text (None: nothing) to the output path, as EcoSimSteps.java is given it."""
        def java(cmd, **_):
            arguments = cmd[cmd.index("EcoSimSteps") + 1:]
            output = arguments[3] if arguments[0] == "prepare" else arguments[2]
            if text is not None:
                Path(output).write_text(text)
            return subprocess.CompletedProcess(cmd, status, stdout=stdout, stderr="")
        return java

    def test_it_compiles_its_program_against_the_jar_once(self):
        steps = self.steps()
        (compile_call, _), = self.calls
        self.assertEqual(compile_call[:3], ["javac", "-cp", str(self.jar)])
        self.assertEqual(Path(compile_call[-1]).name, "EcoSimSteps.java")
        self.assertTrue(Path(compile_call[-1]).exists())
        self.assertTrue((steps.classes / "EcoSimSteps.class").exists())
        # The compiler is asked to word its complaints in English, whatever the user's Java is set to: the
        # word "error:" in them is what tells a compiler that ran from one that did not.
        self.assertIn("-J-Duser.language=en", compile_call[3:-1])

    def test_without_java_or_its_compiler_it_says_what_is_missing(self):
        for missing, said in (("java", "Java not found"), ("javac", "needs a JDK")):
            with self.subTest(missing), self.assertRaises(EcoSimStepsError) as stopped:
                self.steps(which=lambda name, missing=missing: None if name == missing else f"/usr/bin/{name}")
            self.assertIn(said, str(stopped.exception))

    def test_a_jar_the_program_does_not_compile_against_is_named(self):
        with self.assertRaises(EcoSimStepsError) as stopped:
            self.steps(javac_ok=False)
        self.assertIn("does not compile against", str(stopped.exception))
        self.assertIn("cannot find symbol", str(stopped.exception))

    def test_a_compiler_that_does_not_run_is_not_laid_at_the_jars_door(self):
        # macOS has a /usr/bin/javac where no JDK is installed: it is found on PATH, and all it does is say this.
        stub = "The operation couldn't be completed. Unable to locate a Java Runtime that supports javac."
        with self.assertRaises(EcoSimStepsError) as stopped:
            self.steps(javac_ok=False, javac_says=stub)
        self.assertIn("did not run", str(stopped.exception))
        self.assertIn("JDK", str(stopped.exception))
        self.assertIn(stub, str(stopped.exception))
        self.assertNotIn("does not compile against", str(stopped.exception))

    def test_without_the_compiler_nothing_is_started_and_the_message_is_of_no_other_kind(self):
        with self.assertRaises(EcoSimStepsError) as stopped:
            self.steps(which=lambda name: None if name == "javac" else f"/usr/bin/{name}")
        said = str(stopped.exception)
        for part in ("javac", "was not found", "JDK"):
            self.assertIn(part, said)
        for of_another_kind in ("did not run", "does not compile against"):
            self.assertNotIn(of_another_kind, said)
        self.assertEqual(self.calls, [])  # neither a compiler nor EcoSim was started

    def test_a_compiler_that_exits_0_and_leaves_no_program_did_not_run(self):
        # It said nothing against the program and built none: the fault is the compiler's, not the jar's.
        def javac(cmd, **_):
            return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")

        with self.assertRaises(EcoSimStepsError) as stopped:
            self.steps(javac=javac)
        self.assertIn("did not run", str(stopped.exception))
        self.assertNotIn("does not compile against", str(stopped.exception))

    def test_what_the_compiler_holds_against_the_program_names_the_jar_and_is_passed_on(self):
        complaint = "EcoSimSteps.java:5: error: package ecosim does not exist"
        for stream in ("stderr", "stdout"):  # wherever the compiler writes it
            with self.subTest(stream):
                def javac(cmd, stream=stream, **_):
                    return subprocess.CompletedProcess(cmd, 1, **{"stdout": "", "stderr": "", stream: complaint})

                with self.assertRaises(EcoSimStepsError) as stopped:
                    self.steps(javac=javac)
                said = str(stopped.exception)
                self.assertIn(f"EcoSimSteps.java does not compile against {self.jar}", said)
                self.assertIn(complaint, said)
                # Not the advice for a missing compiler, which would send the reader after a JDK that is there.
                self.assertNotIn("JDK", said)

    def test_a_complaint_in_another_language_than_english_is_still_one_about_the_program(self):
        # javac words its complaints in the language its Java is set to. These are its own lines for a
        # package the jar does not hold, in Japanese and in German (JDK 21): the compiler ran, the JDK is
        # there, and it is the jar that the program does not compile against.
        complaints = {"Japanese": "EcoSimSteps.java:5: エラー: パッケージecosimは存在しません\nエラー1個",
                      "German": "EcoSimSteps.java:5: Fehler: Package ecosim ist nicht vorhanden\n1 Fehler"}
        for language, complaint in complaints.items():
            with self.subTest(language):
                with self.assertRaises(EcoSimStepsError) as stopped:
                    self.steps(javac_ok=False, javac_says=complaint)
                said = str(stopped.exception)
                self.assertIn(f"does not compile against {self.jar}", said)
                self.assertIn(complaint, said)
                self.assertNotIn("did not run", said)

    def test_a_jar_the_compiler_cannot_read_is_laid_at_the_jars_door(self):
        # javac's own line for a jar that is cut off or no jar at all. It names neither the program nor a
        # line of it: the word "error:" alone says that the compiler ran.
        complaint = f"error: error reading {self.jar}; zip END header not found"

        def javac(cmd, **_):
            return subprocess.CompletedProcess(cmd, 2, stdout="", stderr=complaint)

        with self.assertRaises(EcoSimStepsError) as stopped:
            self.steps(javac=javac)
        said = str(stopped.exception)
        self.assertIn(f"does not compile against {self.jar}", said)
        self.assertIn(complaint, said)
        self.assertNotIn("did not run", said)
        self.assertNotIn("JDK", said)

    def test_a_jar_beside_other_helpers_is_compiled_against_and_run_from_a_copy(self):
        # The repository's layout on Linux: the jar beside the Apple-silicon helpers of tools/bin, EcoSim
        # started in tools/linux. EcoSim takes the helpers beside its jar first, so its jar is one with none.
        tools = self.base / "tools"
        (tools / "bin").mkdir(parents=True)
        (tools / "linux" / "bin").mkdir(parents=True)
        jar = tools / "ecosim.jar"
        jar.write_text("the jar")
        steps = self.steps(self.saves(PROJECT), jar=jar, ecosim_dir=tools / "linux")
        copy = self.base / "scratch" / "jar" / "ecosim.jar"
        self.assertEqual((steps.jar, copy.read_text(), (copy.parent / "bin").exists()), (str(copy), "the jar", False))
        (compiled, _), = self.calls
        self.assertEqual(compiled[:3], ["javac", "-cp", str(copy)])
        self.assertTrue(steps.run("fit", self.base / "p.xml", self.base / "r.xml")[0])
        command, kwargs = self.calls[-1]
        self.assertEqual(command[command.index("-cp") + 1].split(os.pathsep)[0], str(copy))
        self.assertEqual(Path(kwargs["cwd"]), tools / "linux")

    def test_ecosim_is_started_in_its_folder_with_absolute_paths(self):
        # EcoSim looks for its helper programs in the folder it is started in, so a path relative to the
        # caller's folder would not be found from there.
        steps = self.steps(self.saves(replicate_project(PROJECT, 10)), scratch=os.path.relpath(self.base / "scratch"))
        self.addCleanup(os.chdir, os.getcwd())
        os.chdir(self.base)
        (self.base / "names.fasta").write_text(">outgroup\nA\n")
        (self.base / "tree.nwk").write_text("(outgroup:1,a:1);")
        ok, _ = steps.prepare("names.fasta", "tree.nwk", "base.xml", threads=3)
        self.assertTrue(ok)
        command, kwargs = self.calls[-1]
        self.assertEqual(Path(kwargs["cwd"]), self.base / "ecosim")
        classpath = command[command.index("-cp") + 1].split(os.pathsep)
        self.assertTrue(all(os.path.isabs(part) for part in classpath))
        self.assertEqual(command[command.index("EcoSimSteps") + 1:],
                         ["prepare", str(self.base / "names.fasta"), str(self.base / "tree.nwk"),
                          str(self.base / "base.xml"), "3"])

    def test_a_step_is_done_only_when_ecosim_saved_what_it_is_for(self):
        self.assertEqual(self.steps(self.saves(PROJECT)).run("fit", self.base / "p.xml", self.base / "r.xml")[0], True)
        self.assertTrue((self.base / "r.xml").exists())

    def test_a_step_that_saved_nothing_or_too_little_fails_and_leaves_no_file(self):
        cases = {"nothing saved": self.saves(None),
                 "no ecotypes": self.saves(replicate_project(PROJECT, 10, FIT)),
                 "exit status 1": self.saves(PROJECT, status=1)}
        for case, java in cases.items():
            with self.subTest(case):
                (self.base / "r.xml").write_text("from an earlier run")
                ok, _ = self.steps(java).run("fit", self.base / "p.xml", self.base / "r.xml")
                self.assertFalse(ok)
                self.assertFalse((self.base / "r.xml").exists())

    def test_a_complete_result_saved_after_a_helper_failed_is_a_failure(self):
        # Without its demarcation helper EcoSim saves every genome as its own ecotype and exits 0.
        for said in ("Program demarcation is not executable or was not found!", "Error reading the output file."):
            for mode in ("fit", "demarcation"):
                with self.subTest(said=said, mode=mode):
                    ok, log = self.steps(self.saves(PROJECT, stdout=said)).run(mode, self.base / "p.xml", self.base / "r.xml")
                    self.assertFalse(ok)
                    self.assertIn(said, log)
                    self.assertFalse((self.base / "r.xml").exists())

    def test_a_failed_interval_helper_costs_the_interval_and_not_the_result(self):
        without = PROJECT[:PROJECT.index("  <npopCI>")] + PROJECT[PROJECT.index("  <omegaCI>"):]
        java = self.saves(without, stdout="Running npop confidence interval...\nError reading the output file.\n")
        ok, _ = self.steps(java).run("intervals", self.base / "p.xml", self.base / "r.xml")
        self.assertTrue(ok)
        self.assertEqual(parse_ecosim_xml(self.base / "r.xml")["npop_ci"], (None, None))

    def test_a_run_that_does_not_end_is_a_failure(self):
        def java(cmd, **kwargs):
            raise subprocess.TimeoutExpired(cmd, kwargs["timeout"], output="so far")

        ok, log = self.steps(java).run("fit", self.base / "p.xml", self.base / "r.xml", timeout=5)
        self.assertFalse(ok)
        self.assertIn("no answer after 5 s", log)

    def test_a_program_that_exits_with_an_error_fails_the_step_and_its_log_says_why(self):
        # What EcoSimSteps.java prints when a step cannot be run, and what Java writes beside it.
        def java(cmd, **_):
            return subprocess.CompletedProcess(
                cmd, 1, stdout="EcoSimSteps failed: java.lang.IllegalStateException: there is no fit to work from\n",
                stderr='Exception in thread "Thread-0" java.lang.NullPointerException\n')

        steps = self.steps(java)
        for mode in MODES:
            with self.subTest(mode):
                (self.base / "r.xml").write_text("from an earlier run")
                ok, log = steps.run(mode, self.base / "p.xml", self.base / "r.xml")
                self.assertFalse(ok)
                self.assertIn("there is no fit to work from", log)
                self.assertIn("NullPointerException", log)  # what went to standard error is in the log too
                self.assertFalse((self.base / "r.xml").exists())  # the earlier result is not left in its place
        (self.base / "base.xml").write_text("from an earlier run")
        ok, log = steps.prepare(self.base / "names.fasta", self.base / "tree.nwk", self.base / "base.xml")
        self.assertEqual((ok, (self.base / "base.xml").exists()), (False, False))
        self.assertIn("EcoSimSteps failed", log)

    def test_a_result_saved_by_a_program_that_then_exits_with_an_error_is_not_kept(self):
        steps = self.steps(self.saves(PROJECT, status=1))
        for mode in MODES:
            with self.subTest(mode):
                ok, _ = steps.run(mode, self.base / "p.xml", self.base / "r.xml")
                self.assertFalse(ok)
                self.assertFalse((self.base / "r.xml").exists())
        self.assertFalse(steps.prepare(self.base / "names.fasta", self.base / "tree.nwk", self.base / "base.xml")[0])

    def test_a_run_past_its_time_fails_the_step_and_leaves_no_result(self):
        limits = []

        def java(cmd, **kwargs):
            limits.append(kwargs["timeout"])
            self.saves(PROJECT)(cmd)  # whatever it had saved by then
            raise subprocess.TimeoutExpired(cmd, kwargs["timeout"])

        steps = self.steps(java)
        for mode in MODES:
            with self.subTest(mode):
                ok, log = steps.run(mode, self.base / "p.xml", self.base / "r.xml", timeout=7)
                self.assertFalse(ok)
                self.assertIn("no answer after 7 s", log)
                self.assertFalse((self.base / "r.xml").exists())
        ok, log = steps.prepare(self.base / "names.fasta", self.base / "tree.nwk", self.base / "base.xml", timeout=3)
        self.assertFalse(ok)
        self.assertIn("no answer after 3 s", log)
        self.assertEqual(limits, [7, 7, 7, 3])  # the time a step is given is the time its program has

    def test_a_step_has_all_the_time_it_takes_unless_it_is_given_a_limit(self):
        # A replicate of a large species runs for a long time; none is stopped that was not given a limit.
        steps = self.steps(self.saves(PROJECT))
        steps.run("fit", self.base / "p.xml", self.base / "r.xml")
        steps.prepare(self.base / "names.fasta", self.base / "tree.nwk", self.base / "base.xml")
        self.assertEqual([kwargs["timeout"] for cmd, kwargs in self.calls if cmd[0] == "java"], [None, None])

    def test_the_log_of_a_run_past_its_time_is_what_ecosim_had_printed(self):
        # On a timeout Python hands back what it had captured as bytes, from a program it reads as text too
        # (subprocess.TimeoutExpired.output). The log is text all the same: EcoSim's lines, then the note.
        def java(cmd, **kwargs):
            raise subprocess.TimeoutExpired(cmd, kwargs["timeout"], output=b"Running hillclimbing...\nstill running\n")

        ok, log = self.steps(java).run("fit", self.base / "p.xml", self.base / "r.xml", timeout=5)
        self.assertFalse(ok)
        self.assertEqual(log.splitlines()[:2], ["Running hillclimbing...", "still running"])
        self.assertIn("no answer after 5 s", log.splitlines()[-1])

    def test_an_unknown_step_is_refused(self):
        with self.assertRaises(ValueError):
            self.steps().run("everything", self.base / "p.xml", self.base / "r.xml")


def real_compiler():
    """Why the real Java compiler cannot be run here, or None when it can."""
    if not (shutil.which("java") and shutil.which("javac")):
        return "java and javac are needed"
    try:
        if subprocess.run(["javac", "-version"], capture_output=True, timeout=60).returncode != 0:
            return "the javac on PATH has no JDK behind it"
    except (OSError, subprocess.TimeoutExpired):
        return "javac does not start"
    return None


@unittest.skipIf(real_compiler(), f"the real compiler is not run: {real_compiler()}")
class RealCompilerTest(unittest.TestCase):
    """The compile call against the real javac, which words its complaints in the language of the user's Java."""

    def test_a_jar_it_cannot_read_is_laid_at_the_jars_door_whatever_language_java_is_set_to(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp).resolve()
            (base / "ecosim" / "bin").mkdir(parents=True)
            jar = base / "ecosim.jar"
            jar.write_text("not a jar")
            for language, options in {"as it is": None, "Japanese": "-Duser.language=ja -Duser.country=JP",
                                      "German": "-Duser.language=de -Duser.country=DE"}.items():
                with self.subTest(language):
                    environment = {} if options is None else {"JAVA_TOOL_OPTIONS": options}
                    with mock.patch.dict(os.environ, environment), self.assertRaises(EcoSimStepsError) as stopped:
                        EcoSimSteps(jar, base / "ecosim", base / "scratch")
                    said = str(stopped.exception)
                    self.assertIn("does not compile against", said)
                    self.assertIn("error: error reading", said)  # in English, as the compiler was asked
                    self.assertNotIn("did not run", said)


def real_ecosim():
    """Why the real EcoSim cannot be run here, or None when it can."""
    if not (shutil.which("java") and shutil.which("javac")):
        return "java and javac are needed"
    if not (pipeline.ECOSIM_JAR and os.path.exists(pipeline.ECOSIM_JAR)):
        return "no ecosim.jar"
    helper = Path(pipeline.ECOSIM_DIR) / "bin" / "demarcation"
    if not os.access(helper, os.X_OK):
        return f"no helper programs in {helper.parent}"
    try:
        if subprocess.run([str(helper)], capture_output=True, timeout=20).returncode in (126, 127):
            return "the helper programs are not built for this machine"
    except (OSError, subprocess.TimeoutExpired):
        return "the helper programs do not start on this machine"
    return None


def coalescent_tree(genomes=40, seed=3, scale=0.02):
    """(newick, genome names) of a random rooted tree with an outgroup: lineages join in pairs, the more
    slowly the fewer are left, as in a real sample of one species. EcoSim cannot fit a tree of a few tight,
    even groups (its starting estimate comes out empty), and it fits one like this."""
    rng = random.Random(seed)
    names = [f"g{i:02d}" for i in range(genomes)]
    nodes, height = [(name, 0.0) for name in names], 0.0
    while len(nodes) > 1:
        k = len(nodes)
        height += rng.expovariate(k * (k - 1) / 2) * scale
        a, b = rng.sample(range(k), 2)
        (left, left_height), (right, right_height) = nodes[a], nodes[b]
        joined = f"({left}:{height - left_height:.6f},{right}:{height - right_height:.6f})"
        nodes = [node for i, node in enumerate(nodes) if i not in (a, b)] + [(joined, height)]
    return f"(outgroup:{height + 0.2:.6f},{nodes[0][0]}:0.2);\n", names


@unittest.skipIf(real_ecosim(), f"the real EcoSim is not run: {real_ecosim()}")
class RealEcoSimTest(unittest.TestCase):
    """The steps against the real jar and helper programs: the program compiles, and each step does its part."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.base = Path(cls.tmp.name)
        newick, names = coalescent_tree()
        (cls.base / "tree.nwk").write_text(newick)
        (cls.base / "names.fasta").write_text("".join(f">{name}\nA\n" for name in ["outgroup", *names]))
        cls.genomes = set(names)
        cls.steps = EcoSimSteps(pipeline.ECOSIM_JAR, pipeline.ECOSIM_DIR, cls.base / "program")
        cls.prepared, cls.prepare_log = cls.steps.prepare(cls.base / "names.fasta", cls.base / "tree.nwk",
                                                          cls.base / "base.xml")

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def members(self, path):
        return {name for ecotype in parse_ecosim_xml(path)["ecotypes"] for name in ecotype["members"]}

    def test_the_steps_run_one_after_another_on_one_tree(self):
        self.assertTrue(self.prepared, self.prepare_log)
        base = (self.base / "base.xml").read_text()
        self.assertEqual(project_length(base), 1)  # the one column of the names file, replaced per replicate
        self.assertEqual(ET.fromstring(base).find("phylogeny/outgroup").get("value"), "outgroup")

        project, fitted = self.base / "replicate.xml", self.base / "fitted.xml"
        project.write_text(replicate_project(base, 50000))
        ok, log = self.steps.run("fit", project, fitted)
        self.assertTrue(ok, log)
        self.assertEqual(project_length(fitted.read_text()), 50000)
        self.assertEqual(self.members(fitted), self.genomes)  # every genome in one ecotype, the outgroup in none
        self.assertNotIn("CI>", fitted.read_text())  # no confidence interval was computed
        fit = read_fit(fitted)
        self.assertIsNotNone(fit)

        again = self.base / "again.xml"
        project.write_text(replicate_project(base, 5000, fit))
        ok, log = self.steps.run("demarcation", project, again)
        self.assertTrue(ok, log)
        self.assertEqual(self.members(again), self.genomes)
        kept = read_fit(again)  # the fit it was given, at the new length: not fitted again
        self.assertEqual(kept["npop"], fit["npop"])
        self.assertAlmostEqual(kept["omega"], fit["omega"] * 10, delta=abs(fit["omega"]) * 1e-6)
        # The starting estimate that went with the fit is the one EcoSim makes itself at that length: here
        # it is what the fit step computes for a new replicate of 5,000 columns, before its hill climb.
        self.assertIsNotNone(fit["estimate"])
        own = self.base / "own.xml"
        project.write_text(replicate_project(base, 5000))
        ok, log = self.steps.run("fit", project, own)
        self.assertTrue(ok, log)
        made, handed = read_fit(own)["estimate"], kept["estimate"]
        self.assertEqual(handed["npop"], made["npop"])
        for name in ("omega", "sigma"):
            self.assertAlmostEqual(handed[name], made[name], delta=abs(made[name]) * 1e-9)
            for part in (0, 1):
                self.assertAlmostEqual(handed[f"{name}_line"][part], made[f"{name}_line"][part],
                                       delta=abs(made[f"{name}_line"][part]) * 1e-9)

        # Rates as small as a fit on a whole core genome has them reach EcoSim as they are.
        small = dict(fit, omega=3.5e-06, sigma=7.25e-05, length=5000)
        project.write_text(replicate_project(base, 5000, small))
        ok, log = self.steps.run("demarcation", project, again)
        self.assertTrue(ok, log)
        kept = read_fit(again)
        self.assertEqual((kept["omega"], kept["sigma"]), (3.5e-06, 7.25e-05))

        with_intervals = self.base / "with_intervals.xml"
        ok, log = self.steps.run("intervals", fitted, with_intervals)
        self.assertTrue(ok, log)
        before, after = parse_ecosim_xml(fitted), parse_ecosim_xml(with_intervals)
        self.assertEqual(after["ecotypes"], before["ecotypes"])  # the demarcation is carried over as it was
        self.assertEqual((after["npop"], after["omega"], after["sigma"]), (before["npop"], before["omega"], before["sigma"]))
        self.assertIn("CI>", with_intervals.read_text())


if __name__ == "__main__":
    unittest.main()
