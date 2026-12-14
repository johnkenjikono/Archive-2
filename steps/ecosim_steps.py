"""Run single steps of Ecotype Simulation: the fit, the demarcation, the confidence intervals.

EcoSim's command line runs the fit, three confidence intervals and the demarcation as one, every time. The
rarefaction (steps/rarefaction_counts.py) needs hundreds of demarcations and no interval, and then the
intervals of the one result it keeps. EcoSim's own classes can run each step by itself, so a small Java
program beside this file, EcoSimSteps.java, calls them; it is compiled against the jar when first needed.

    steps = EcoSimSteps(ecosim_jar, ecosim_dir, scratch_folder)
    steps.prepare(fasta, rooted_tree, "base.xml")                   # the tree as EcoSim holds it, and its bins
    steps.run("fit", "replicate.xml", "replicate_result.xml")       # fit and demarcation, no intervals
    steps.run("demarcation", "with_a_fit.xml", "again.xml")         # demarcation only
    steps.run("intervals", "chosen.xml", "chosen_with_intervals.xml")

A replicate's project is the prepared one with another alignment length (replicate_project): under one fixed
tree the length is all that a subset of genes changes for EcoSim, which reads its identity levels off the tree
and never the sequences. A project must be one EcoSim saved: reading a tree file, EcoSim makes the tree binary
and reroots it on the outgroup, and a project file is loaded as it stands.
"""
import math
import os
import re
import shutil
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path

try:
    from steps.run_ecosim import HELPER_FAILED, jar_beside_the_right_helpers
except ImportError:  # run as a script
    from run_ecosim import HELPER_FAILED, jar_beside_the_right_helpers

DRIVER = Path(__file__).with_name("EcoSimSteps.java")
MODES = ("fit", "demarcation", "intervals")
# What a project holds once each later stage has run, in EcoSim's order.
_RESULT_SECTIONS = ("estimate", "hillclimb", "npopCI", "omegaCI", "sigmaCI", "demarcation")
_PHYLOGENY = re.compile(r'(<phylogeny\b[^>]*\blength=")(\d+)(")')
_CRITERION = re.compile(r'(<criterion\b[^>]*\bvalue=")(\d+)(")')
# The tolerance EcoSim starts every fit at (1.5x); it loosens it by itself when the fit scores nothing.
START_CRITERION = 3


class EcoSimStepsError(RuntimeError):
    """A step could not be run at all (no Java compiler, the program beside this file does not build)."""


def project_length(project_text):
    """The alignment length a project states."""
    match = _PHYLOGENY.search(project_text)
    if not match:
        raise ValueError("the project file states no alignment length")
    return int(match.group(2))


def _number(value):
    """A float as EcoSim reads it back. Its parser (Java's NumberFormat) takes 3.5E-6; of Python's 3.5e-06 it
    reads the 3.5 and stops, and of 1e+16 the 1, without a word."""
    text = repr(float(value))
    if "e" in text:
        mantissa, exponent = text.split("e")
        text = f"{mantissa}E{int(exponent)}"
    return text


def replicate_project(base_text, length, fit=None):
    """A project for one rarefaction replicate: base_text's tree and bins, with this alignment length.

    Without fit, everything after the binning is left out and the tolerance is set back to EcoSim's starting
    one, so that the "fit" step fits the replicate as a new run would.
    With fit (a dict with npop, omega, sigma, likelihood, criterion and the length it was fitted at, as
    read_fit gives it), the project holds that fit for the "demarcation" step, with the two rates converted
    to the replicate's length: EcoSim counts time in substitutions over the whole sequence, so a rate fitted
    on an alignment c times longer is c times larger on this one. The tolerance is the fit's.

    EcoSim loads a fit only together with the starting estimate it came from, and saves that estimate again
    with the result. The estimate is the fit's own (fit["estimate"]), converted likewise: its two lines are
    fitted to points whose x is (1 - identity level) x length, so at another length their slopes, which are
    the estimate's two rates, change by the same factor and their intercepts and the estimate's npop stay.
    Where the fit's file held no estimate that can be read, the fit stands in for it; the demarcation does
    not use it."""
    text = base_text
    for section in _RESULT_SECTIONS:
        text = re.sub(rf"[ \t]*<{section}>.*?</{section}>\s*\n?", "", text, flags=re.S)
    text, swapped = _PHYLOGENY.subn(rf"\g<1>{int(length)}\g<3>", text)
    if swapped != 1:
        raise ValueError("the project file states no alignment length")
    criterion = START_CRITERION if fit is None else int(fit["criterion"])
    text, swapped = _CRITERION.subn(rf"\g<1>{criterion}\g<3>", text)
    if swapped != 1:
        raise ValueError("the project file states no tolerance (criterion)")
    if fit is not None:
        factor = fit["length"] / length
        npop, omega, sigma = int(fit["npop"]), float(fit["omega"]) * factor, float(fit["sigma"]) * factor
        estimate = fit.get("estimate") or {"npop": npop, "omega": fit["omega"], "sigma": fit["sigma"],
                                           "omega_line": (-float(fit["omega"]), 0.0),
                                           "sigma_line": (-float(fit["sigma"]), 0.0)}
        (omega_slope, omega_intercept), (sigma_slope, sigma_intercept) = estimate["omega_line"], estimate["sigma_line"]
        section = ("  <estimate>\n"
                   f'    <result npop="{int(estimate["npop"])}" omega="{_number(estimate["omega"] * factor)}" '
                   f'sigma="{_number(estimate["sigma"] * factor)}"/>\n'
                   f'    <omega slope="{_number(omega_slope * factor)}" intercept="{_number(omega_intercept)}"/>\n'
                   f'    <sigma slope="{_number(sigma_slope * factor)}" intercept="{_number(sigma_intercept)}"/>\n'
                   "  </estimate>\n"
                   "  <hillclimb>\n"
                   f'    <result npop="{npop}" omega="{_number(omega)}" sigma="{_number(sigma)}" '
                   f'likelihood="{_number(fit["likelihood"])}"/>\n'
                   "  </hillclimb>\n")
        if "</ecosim>" not in text:
            raise ValueError("the project file is not an EcoSim save file")
        text = text.replace("</ecosim>", section + "</ecosim>")
    return text


def _read_estimate(root):
    """The starting estimate an EcoSim result holds: npop, omega, sigma and its two lines as (slope,
    intercept). None without one, and for one that is not all finite numbers (EcoSim found no estimate)."""
    result, omega, sigma = (root.find(f"estimate/{name}") for name in ("result", "omega", "sigma"))
    if result is None or omega is None or sigma is None:
        return None
    try:
        estimate = {"npop": int(result.get("npop")), "omega": float(result.get("omega")),
                    "sigma": float(result.get("sigma")),
                    "omega_line": (float(omega.get("slope")), float(omega.get("intercept"))),
                    "sigma_line": (float(sigma.get("slope")), float(sigma.get("intercept")))}
    except (TypeError, ValueError):
        return None
    numbers = (estimate["omega"], estimate["sigma"], *estimate["omega_line"], *estimate["sigma_line"])
    return estimate if all(math.isfinite(number) for number in numbers) else None


def read_fit(xml_path):
    """The fit an EcoSim result holds, as replicate_project takes it: npop, omega, sigma, likelihood,
    criterion, the length it was fitted at, and the starting estimate it came from (estimate; None where the
    file holds none that can be read). None without a fit, and for one whose rates or likelihood are not
    finite numbers (EcoSim cannot be handed those)."""
    try:
        root = ET.parse(xml_path).getroot()
    except (OSError, ET.ParseError):
        return None
    result, criterion, phylogeny = root.find("hillclimb/result"), root.find("criterion"), root.find("phylogeny")
    if result is None or criterion is None or phylogeny is None:
        return None
    try:
        fit = {"npop": int(result.get("npop")), "omega": float(result.get("omega")),
               "sigma": float(result.get("sigma")), "likelihood": float(result.get("likelihood")),
               "criterion": int(criterion.get("value")), "length": int(phylogeny.get("length"))}
    except (TypeError, ValueError):
        return None
    if not all(math.isfinite(fit[name]) for name in ("omega", "sigma", "likelihood")):
        return None
    fit["estimate"] = _read_estimate(root)
    return fit


def _complete(xml_path, mode):
    """True if EcoSim saved what this step is run for."""
    try:
        root = ET.parse(xml_path).getroot()
    except (OSError, ET.ParseError):
        return False
    if root.tag != "ecosim" or root.find("phylogeny/tree") is None:
        return False
    if mode == "prepare":
        return root.find("binning/bins/bin") is not None
    if root.find("hillclimb/result") is None:
        return False
    if mode == "intervals":
        return True  # an interval EcoSim cannot narrow is left out of the file; that is its answer
    return root.find("demarcation/ecotypes/ecotype") is not None


class EcoSimSteps:
    """The compiled program and where to run it. scratch: a folder of this run's own for the class files."""

    def __init__(self, ecosim_jar, ecosim_dir, scratch):
        if not shutil.which("java"):
            raise EcoSimStepsError("Java not found. Install a JDK and make sure `java` is on PATH.")
        if not shutil.which("javac"):
            raise EcoSimStepsError(
                "The Java compiler (javac) was not found. The rarefaction compiles a small program against "
                "ecosim.jar and needs a JDK, not only a Java runtime; the ecotype environment's openjdk is one.")
        # Absolute, as every path handed to EcoSim is: it is started in ecosim_dir, not in this folder.
        self.scratch = Path(scratch).resolve()
        self.scratch.mkdir(parents=True, exist_ok=True)
        self.ecosim_dir = str(Path(ecosim_dir).expanduser().resolve())
        self.jar = jar_beside_the_right_helpers(ecosim_jar, self.ecosim_dir, self.scratch / "jar")
        self.classes = self.scratch / "classes"
        self.classes.mkdir(exist_ok=True)
        # javac is asked to word its complaints in English: "error:" is then in every one of them, whatever
        # language the user's Java is set to, and tells a compiler that ran from one that did not.
        built = subprocess.run(["javac", "-cp", self.jar, "-d", str(self.classes), "-J-Duser.language=en",
                                str(DRIVER)], capture_output=True, text=True)
        if built.returncode != 0 or not (self.classes / "EcoSimSteps.class").exists():
            said = (built.stderr or built.stdout).strip()
            if "error:" not in said and f"{DRIVER.name}:" not in said:
                # No complaint about the program or the jar: the compiler itself did not run. macOS has a
                # /usr/bin/javac that is found on PATH with no JDK behind it, and all it does is say that none
                # is installed. (The source file's name is a second sign: a compiler names it in every
                # complaint about the program, also one that words them in another language all the same.)
                raise EcoSimStepsError(
                    "The Java compiler (javac) did not run. The rarefaction compiles a small program against "
                    "ecosim.jar and needs a JDK, not only a Java runtime; the ecotype environment's openjdk is "
                    f"one.\n{said}")
            raise EcoSimStepsError(
                f"{DRIVER.name} does not compile against {ecosim_jar}: it calls EcoSim's own classes, and this "
                f"jar's are not the ones it was written for.\n{(built.stderr or built.stdout).strip()}")

    def _java(self, arguments, threads, timeout):
        command = ["java", "-Xmx2G", "-cp", f"{self.jar}{os.pathsep}{self.classes}", "EcoSimSteps",
                   *(str(a.resolve()) if isinstance(a, Path) else a for a in arguments), str(max(1, int(threads)))]
        try:
            done = subprocess.run(command, cwd=self.ecosim_dir, capture_output=True, text=True, timeout=timeout)
        except subprocess.TimeoutExpired as late:
            # What had been captured by then comes back as bytes, also from a program that is read as text.
            said = "".join(part.decode(errors="replace") if isinstance(part, bytes) else part or ""
                           for part in (late.stdout, late.stderr))
            return False, f"{said}\nEcoSimSteps: no answer after {timeout} s"
        return done.returncode == 0, (done.stdout or "") + (done.stderr or "")

    def prepare(self, fasta, tree, output, threads=1, timeout=None):
        """Have EcoSim read the alignment's length and outgroup and the rooted tree, and bin the tree. Returns
        (ok, EcoSim's log)."""
        output = Path(output)
        output.unlink(missing_ok=True)
        ok, log = self._java(["prepare", Path(fasta), Path(tree), output], threads, timeout)
        return ok and _complete(output, "prepare"), log

    def run(self, mode, project, output, threads=1, timeout=None):
        """Run one of MODES on a project file. Returns (ok, EcoSim's log); ok only when EcoSim saved a result
        that holds what the step is for and did not report a helper program that failed."""
        if mode not in MODES:
            raise ValueError(f"unknown step {mode!r}; choose from {', '.join(MODES)}")
        output = Path(output)
        output.unlink(missing_ok=True)
        ok, log = self._java([mode, Path(project), output], threads, timeout)
        ok = ok and _complete(output, mode)
        if mode != "intervals":
            # EcoSim goes on after a helper that did not start: without its demarcation helper it saves every
            # genome as its own ecotype, and the file does not say so. An interval helper that fails costs
            # only that interval, which is then missing from the file; the ecotypes are not its work.
            ok = ok and not any(line in log for line in HELPER_FAILED)
        if not ok:
            output.unlink(missing_ok=True)
        return ok, log
