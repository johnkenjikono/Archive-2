import os
import queue
import sys
import tempfile
import time
import unittest
from io import StringIO
from pathlib import Path
from unittest import mock

from ui import (
    DEFAULT_KEEP,
    PIPELINE_PY,
    REPO_ROOT,
    PipelineRunner,
    FormValues,
    build_command,
    build_fill_command,
    filled_csv_path,
    copy_local_fastas,
    default_alignment_path,
    failed_status,
    find_bakta_dbs,
    find_ecotype_summaries,
    find_interactive_trees,
    local_input_dir,
    resolve_workdir,
    results_dir,
    species_folder_name,
    validate_form,
    format_elapsed,
    is_progress_tick,
    progress_count,
    load_levels,
    load_settings,
    parse_number,
    progress_total,
    save_settings,
    line_kind,
    parse_step_label,
    step_from_line,
    step_label,
)


class AdvancedWindowTests(unittest.TestCase):
    """The Advanced settings window as the window itself builds it, never shown. It has a fixed size, so it
    must fit a laptop screen as it comes: no wider than 1,200 points (a 13-inch screen shows 1,280 across) and
    no taller than 790 (a screen 900 points high, less the menu bar, the window's title bar and a Dock)."""

    def built(self, then):
        """The window as ui.main() builds it, never shown; then(app) is called in place of its main loop."""
        try:
            import tkinter as tk
        except ImportError as missing:  # a Python without Tk, as on many servers
            self.skipTest(f"tkinter is not installed: {missing}")
        import ui

        try:
            tk.Tk().destroy()
        except tk.TclError as no_display:
            self.skipTest(f"no window can be made here: {no_display}")

        def quiet(self, *args, **kwargs):
            started(self, *args, **kwargs)
            self.withdraw()

        def run(self):
            try:
                then(self)
            finally:
                self.destroy()

        started = tk.Tk.__init__
        with mock.patch.object(tk.Tk, "__init__", quiet), mock.patch.object(tk.Tk, "mainloop", run), \
                mock.patch.object(ui, "save_settings"), mock.patch.object(ui, "load_settings", return_value={}):
            ui.main()
        return ui

    def test_the_bar_follows_the_rarefactions_count_of_replicates_done(self):
        seen = []

        def follow(app):
            for line in ("--- 8. Running EcoSim ---",
                         "700 EcoSim replicates on the full core-genome tree (each fitted anew and demarcated; "
                         "no confidence intervals), 4 at a time:",
                         "  35 of 700 replicates done", "  1 gene: 100 replicates, ecotypes 31 x60; mode 31",
                         "  70 of 700 replicates done"):
                app._track_progress(line)
                seen.append((app._step, app._done, app._total))
        self.built(follow)
        self.assertEqual(seen[2:], [(8, 35, 700), (8, 35, 700), (8, 70, 700)])

    def test_the_window_fits_a_laptop_screen(self):
        measured = {}

        def measure(self):
            self.update_idletasks()
            window = self.advanced_window
            boxes = {frame.cget("text"): [box.cget("text") for box in frame.winfo_children()
                                          if box.winfo_class() == "TCheckbutton"]
                     for frame in self.advanced_frame.winfo_children() if frame.winfo_class() == "TLabelframe"}
            measured.update(width=window.winfo_reqwidth(), height=window.winfo_reqheight(),
                            resizable=window.resizable(), boxes=boxes,
                            **{"all boxes": [box.cget("text") for frame in self.advanced_frame.winfo_children()
                                             for box in frame.winfo_children() if box.winfo_class() == "TCheckbutton"]})

        ui = self.built(measure)
        # The boxes say what the options do now: the species' demarcation comes from the whole core genome's
        # runs unless it is left out, and MED reads the sorted alignment, whatever step the run starts at.
        self.assertIn(ui.FULL_CORE_LABEL, measured["all boxes"])
        self.assertIn("species' demarcation", ui.FULL_CORE_LABEL)
        self.assertNotIn("needs step 4 in the run", ui.DELIMITATION["med"])
        # Every output, every other method and every extra analysis has its check box.
        self.assertEqual(len(measured["boxes"]["Outputs to keep"]), len(ui.KEEP_ITEMS))
        self.assertEqual(measured["boxes"]["Other delimitation methods"], list(ui.DELIMITATION.values()))
        self.assertEqual(len(measured["boxes"]["Extra analyses (after step 10)"]), 4)
        # The window cannot be made larger or smaller by hand.
        self.assertFalse(any(measured["resizable"]))
        self.assertLessEqual(measured["width"], 1200)
        self.assertLessEqual(measured["height"], 790)


class InteractiveTreeLookupTests(unittest.TestCase):
    def test_finds_trees_for_one_species_and_for_a_batch_folder(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            single = root / "ecosim_output_x" / "ecotype_plots" / "full_core_genome_results_interactive.html"
            nested = root / "Other_species" / "ecosim_output_x" / "ecotype_plots" / "sim_interactive.html"
            for path in (single, nested):
                path.parent.mkdir(parents=True)
                path.write_text("")
            (single.parent / "tree.png").write_text("")
            self.assertEqual(find_interactive_trees(root), [single, nested])

    def test_no_trees_gives_an_empty_list(self):
        with tempfile.TemporaryDirectory() as tmp:
            self.assertEqual(find_interactive_trees(Path(tmp)), [])


class StepStatusTests(unittest.TestCase):
    def test_step_from_pipeline_headers(self):
        self.assertEqual(step_from_line("--- Downloading genomes for Bacillus subtilis ---"), 1)
        self.assertEqual(step_from_line("Running Bakta on GCF_1.fna..."), 2)
        self.assertEqual(step_from_line("Running Panaroo on 12 files..."), 3)
        self.assertEqual(step_from_line("--- 4b. Collapsing clones (per-site divergence <= 1e-05) ---"), 4)
        self.assertEqual(step_from_line("--- 10. Plotting ecotypes (trees: yes, pie charts: yes) ---"), 10)
        self.assertIsNone(step_from_line("--- Skipping Step 5: Using existing unrooted tree ---"))
        self.assertIsNone(step_from_line("Removed: EcoSim XML files"))

    def test_line_kind(self):
        self.assertEqual(line_kind("--- 8. Running EcoSim ---"), "step")
        self.assertEqual(line_kind("Error: Could not download outgroup genome"), "error")
        self.assertEqual(line_kind("Warning: Bakta failed on 1/10 genome(s)."), "error")
        self.assertEqual(line_kind("Warning: could not remove x"), "warn")
        self.assertIsNone(line_kind("Saved ecotype_summary.csv"))

    def test_step_label_round_trip(self):
        self.assertEqual(parse_step_label(step_label(7)), 7)

    def test_format_elapsed(self):
        self.assertEqual(format_elapsed(3725.9), "1:02:05")

    def test_failed_status(self):
        self.assertEqual(failed_status(FormValues(mode="species", species="X"), "Step 2 of 10 · Annotate (Bakta)"),
                         "❌ Failed at Step 2 of 10 · Annotate (Bakta)")
        # A batch exits non-zero when any row failed, and the step on screen is only where the last row ended.
        status = failed_status(FormValues(mode="csv"), "Step 10 of 10 · Plot ecotypes")
        self.assertIn("Batch", status)
        self.assertNotIn("Step 10", status)


class ProgressTests(unittest.TestCase):
    def test_totals_from_bakta_and_ecosim(self):
        self.assertEqual(progress_total("Found 12 FASTA files to process (3 parallel Bakta job(s), 4 thread(s) each)."), 12)
        self.assertEqual(progress_total("📁 Found 101 FASTA file(s) in /x/rarefaction"), 101)
        self.assertIsNone(progress_total("Found 300 FASTA files; limiting to first 201 for Bakta processing."))

    def test_ticks(self):
        self.assertTrue(is_progress_tick("Successfully processed GCF_1.fna"))
        self.assertTrue(is_progress_tick("Skipping GCF_1.fna: Bakta output already exists at x"))
        self.assertTrue(is_progress_tick("✅ EcoSim output saved: x.xml"))
        self.assertTrue(is_progress_tick("❌ EcoSim error for a.fasta: boom"))
        self.assertFalse(is_progress_tick("Running Bakta on GCF_1.fna..."))

    def test_the_rarefaction_states_how_many_replicates_are_done(self):
        # As steps/rarefaction_counts.py prints it (PROGRESS), about twenty times in a step 8.
        from steps.rarefaction_counts import PROGRESS
        self.assertEqual(progress_count("  " + PROGRESS.format(done=35, total=700)), (35, 700))
        self.assertEqual(progress_count("  700 of 700 replicates done"), (700, 700))
        self.assertIsNone(progress_count("  1 gene: 100 replicates, ecotypes 31 x60, 35 x40; mode 31"))
        self.assertIsNone(progress_count("700 EcoSim replicates on the full core-genome tree"))


class LoadLevelsTests(unittest.TestCase):
    def test_scales_with_cores_and_never_zero(self):
        self.assertEqual(list(load_levels(12).values()), [3, 6, 10, 12])
        self.assertEqual(list(load_levels(1).values()), [1, 1, 1, 1])
        self.assertEqual(len(load_levels(1)), 4)  # labels stay unique even when counts tie


class ParseNumberTests(unittest.TestCase):
    def test_blank_uses_default(self):
        self.assertEqual(parse_number("  ", "Threads", "12"), 12)
        self.assertEqual(parse_number("", "Clone threshold", "1e-5", float), 1e-5)

    def test_error_names_field_and_value(self):
        with self.assertRaises(ValueError) as ctx:
            parse_number("1o", "Threads", "12")
        self.assertEqual(str(ctx.exception), 'Threads must be a whole number (got "1o").')
        with self.assertRaises(ValueError) as ctx:
            parse_number("abc", "Clone threshold", "1e-5", float)
        self.assertEqual(str(ctx.exception), 'Clone threshold must be a number (got "abc").')


class SettingsTests(unittest.TestCase):
    def test_round_trip_and_bad_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "s.json"
            self.assertEqual(load_settings(path), {})
            save_settings(path, {"workdir": "/w", "db": "/db"})
            self.assertEqual(load_settings(path), {"workdir": "/w", "db": "/db"})
            path.write_text("not json")
            self.assertEqual(load_settings(path), {})
            path.write_text('["a list"]')
            self.assertEqual(load_settings(path), {})
            save_settings(Path(tmp) / "missing" / "s.json", {"db": "x"})  # must not raise


class SpeciesFolderTests(unittest.TestCase):
    def test_spaces_become_underscores(self):
        self.assertEqual(species_folder_name("Bacillus subtilis"), "Bacillus_subtilis")


class ValidateFormTests(unittest.TestCase):
    def test_species_mode_requires_name(self):
        errors = validate_form(FormValues(mode="species", start_step=3, db=""))
        self.assertIn("Enter a species name.", errors)

    def test_csv_mode_requires_existing_file(self):
        errors = validate_form(FormValues(mode="csv", csv_path="/no/such.csv", start_step=3))
        self.assertIn("CSV file does not exist.", errors)

    def test_local_mode_rejects_step_one(self):
        with tempfile.TemporaryDirectory() as tmp:
            errors = validate_form(
                FormValues(
                    mode="local",
                    species="Bacillus subtilis",
                    local_folder=tmp,
                    start_step=1,
                    db=tmp,
                )
            )
        self.assertIn(
            "Local genome folder runs start at step 2 (Bakta). Choose 2 or later.",
            errors,
        )

    def test_stop_step_not_before_start_step(self):
        errors = validate_form(FormValues(mode="species", species="X", start_step=8, stop_step=6))
        self.assertIn("The stop step must not come before the start step.", errors)
        self.assertEqual(validate_form(FormValues(mode="species", species="X", start_step=8, stop_step=8)), [])

    def test_workdir_with_a_space_is_refused_when_panaroo_will_run(self):
        # Panaroo (step 3) fails under a path with a space, hours into the run; pipeline.py refuses it as well.
        with tempfile.TemporaryDirectory() as tmp:
            spaced = FormValues(mode="species", species="X", workdir="/data/my runs", db=tmp)
            self.assertTrue(any("space" in error for error in validate_form(spaced)))
            unspaced = FormValues(mode="species", species="X", workdir="/data/my_runs", db=tmp)
            self.assertEqual(validate_form(unspaced), [])
        later_steps = FormValues(mode="species", species="X", workdir="/data/my runs", start_step=8)
        self.assertEqual(validate_form(later_steps), [])

    def test_ani_needs_step_2_or_an_existing_table(self):
        with tempfile.TemporaryDirectory() as tmp:
            values = FormValues(mode="species", species="X", start_step=8, workdir=tmp, ani=True)
            self.assertTrue(any("ANI needs FastANI" in e for e in validate_form(values)))
            (Path(tmp) / "X").mkdir()
            (Path(tmp) / "X" / "fastani.tsv").write_text("")
            self.assertEqual(validate_form(values), [])

    def test_extra_analyses_need_the_full_run(self):
        errors = validate_form(FormValues(mode="species", species="X", start_step=8, stop_step=9, papers=True))
        self.assertTrue(any("set the stop step to 10" in e for e in errors))
        for name in ("adaptml", "gene_content"):
            errors = validate_form(FormValues(mode="species", species="X", start_step=8, stop_step=9, **{name: True}))
            self.assertTrue(any("set the stop step to 10" in e for e in errors), name)

    def test_db_required_when_start_step_at_most_2(self):
        errors = validate_form(
            FormValues(mode="species", species="Bacillus subtilis", start_step=2, db="")
        )
        self.assertIn("Choose a Bakta database folder (required for steps 1–2).", errors)

    def test_db_must_exist_when_required(self):
        errors = validate_form(
            FormValues(
                mode="species",
                species="Bacillus subtilis",
                start_step=1,
                db="/no/such/db",
            )
        )
        self.assertIn("Bakta database folder does not exist.", errors)

    def test_alignment_required_for_step_4_without_default_file(self):
        errors = validate_form(
            FormValues(
                mode="species",
                species="Bacillus subtilis",
                start_step=4,
                workdir=".",
                input_fasta="",
            )
        )
        self.assertIn(
            "Choose a core-alignment FASTA, or lower the start step.",
            errors,
        )

    def test_alignment_ok_when_default_path_exists(self):
        with tempfile.TemporaryDirectory() as tmp:
            aln = (
                Path(tmp)
                / "Bacillus_subtilis"
                / "output_roary"
                / "results"
                / "core_gene_alignment.aln"
            )
            aln.parent.mkdir(parents=True)
            aln.write_text(">a\nACGT\n")
            values = FormValues(
                mode="species",
                species="Bacillus subtilis",
                start_step=4,
                workdir=tmp,
                input_fasta="",
            )
            self.assertEqual(default_alignment_path(values), aln)
            self.assertEqual(validate_form(values), [])

    def test_alignment_ok_when_saved_copy_exists(self):
        with tempfile.TemporaryDirectory() as tmp:
            aln = Path(tmp) / "Bacillus_subtilis" / "pangenome" / "core_gene_alignment.aln"
            aln.parent.mkdir(parents=True)
            aln.write_text(">a\nACGT\n")
            values = FormValues(mode="species", species="Bacillus subtilis", start_step=4, workdir=tmp)
            self.assertEqual(validate_form(values), [])

    def test_step_8_needs_no_alignment(self):
        values = FormValues(mode="species", species="Bacillus subtilis", start_step=8, workdir="/no/such")
        self.assertEqual(validate_form(values), [])

    def test_filled_alignment_must_exist(self):
        errors = validate_form(
            FormValues(
                mode="species",
                species="Bacillus subtilis",
                start_step=4,
                input_fasta="/no/such.aln",
            )
        )
        self.assertIn("Core-alignment FASTA does not exist.", errors)

    def test_csv_step_4_without_alignment_is_allowed(self):
        with tempfile.NamedTemporaryFile(suffix=".csv", delete=False) as handle:
            csv_path = handle.name
        try:
            errors = validate_form(
                FormValues(mode="csv", csv_path=csv_path, start_step=4, input_fasta="")
            )
        finally:
            Path(csv_path).unlink()
        self.assertEqual(errors, [])


class BuildCommandTests(unittest.TestCase):
    def test_species_command_includes_species_and_outgroup(self):
        argv = build_command(
            FormValues(
                mode="species",
                species="Bacillus subtilis",
                outgroup="Bacillus licheniformis",
                sample_size=200,
                seed=42,
                workdir="/tmp/work",
                db="/tmp/db",
                threads=8,
                start_step=1,
            ),
            python_exe="/usr/bin/python",
            pipeline_py=Path("/repo/pipeline.py"),
        )
        self.assertEqual(argv[0], "/usr/bin/python")
        self.assertEqual(argv[1], "/repo/pipeline.py")
        self.assertIn("--species", argv)
        self.assertEqual(argv[argv.index("--species") + 1], "Bacillus subtilis")
        self.assertIn("--outgroup", argv)
        self.assertNotIn("--csv-file", argv)
        self.assertIn("--sample-size", argv)
        self.assertIn("--seed", argv)
        self.assertIn("--workdir", argv)
        self.assertEqual(argv[argv.index("--workdir") + 1], "/tmp/work")
        self.assertIn("--threads", argv)
        self.assertEqual(argv[argv.index("--threads") + 1], "8")
        self.assertIn("--start-step", argv)
        self.assertEqual(argv[argv.index("--start-step") + 1], "1")

    def test_csv_command_omits_species(self):
        argv = build_command(
            FormValues(
                mode="csv",
                csv_path="/data/batch.csv",
                sample_size=50,
                seed=7,
                workdir=".",
                threads=12,
                start_step=1,
            ),
            python_exe="python",
            pipeline_py=Path("pipeline.py"),
        )
        self.assertIn("--csv-file", argv)
        self.assertEqual(argv[argv.index("--csv-file") + 1], "/data/batch.csv")
        self.assertNotIn("--species", argv)
        self.assertNotIn("--outgroup", argv)

    def test_local_command_skips_sample_flags(self):
        argv = build_command(
            FormValues(
                mode="local",
                species="Treponema paraluiscuniculi",
                local_folder="/genomes",
                start_step=2,
                workdir=".",
                threads=12,
            ),
            python_exe="python",
            pipeline_py=Path("pipeline.py"),
        )
        self.assertIn("--species", argv)
        self.assertGreaterEqual(int(argv[argv.index("--start-step") + 1]), 2)
        self.assertNotIn("--sample-size", argv)
        self.assertNotIn("--seed", argv)
        self.assertNotIn("--csv-file", argv)

    def test_setup_only_flag(self):
        argv = build_command(
            FormValues(mode="species", species="X", start_step=3, setup_only=True),
            python_exe="python",
            pipeline_py=Path("pipeline.py"),
        )
        self.assertIn("--setup-only", argv)

    def test_empty_optional_flags_omitted(self):
        argv = build_command(
            FormValues(
                mode="species",
                species="X",
                start_step=3,
                bakta_jobs=None,
                input_fasta="",
                outgroup_id="",
                db="",
            ),
            python_exe="python",
            pipeline_py=Path("pipeline.py"),
        )
        self.assertNotIn("--bakta-jobs", argv)
        self.assertNotIn("--input-fasta", argv)
        self.assertNotIn("--outgroup-id", argv)
        self.assertNotIn("--db", argv)
        self.assertNotIn("--keep", argv)
        self.assertNotIn("--discard", argv)
        self.assertNotIn("--no-full-core", argv)
        self.assertNotIn("--each-gene", argv)
        self.assertNotIn("--no-double-precision", argv)
        self.assertNotIn("--replicates", argv)

    def test_keep_and_discard_are_differences_from_defaults(self):
        keep = (DEFAULT_KEEP - {"pie_charts", "tree_plots"}) | {"core_alignment"}
        argv = build_command(
            FormValues(mode="species", species="X", start_step=3, keep=frozenset(keep)),
            python_exe="python",
            pipeline_py=Path("pipeline.py"),
        )
        self.assertEqual(argv[argv.index("--discard") + 1], "pie_charts,tree_plots")
        self.assertEqual(argv[argv.index("--keep") + 1], "core_alignment")

    def test_rarefaction_options(self):
        argv = build_command(
            FormValues(mode="species", species="X", start_step=3,
                       full_core=False, each_gene=True, replicates=500),
            python_exe="python",
            pipeline_py=Path("pipeline.py"),
        )
        self.assertIn("--no-full-core", argv)
        self.assertIn("--each-gene", argv)
        self.assertEqual(argv[argv.index("--replicates") + 1], "500")

    def test_the_windows_default_replicates_are_the_pipelines(self):
        # The window passes --replicates only when its number differs from its own default, so a default
        # of its own would show one number and run another.
        from steps.rarefaction import DEFAULT_REPLICATES
        self.assertEqual(FormValues(mode="species").replicates, DEFAULT_REPLICATES)

    def test_single_precision_trees_only_when_the_box_is_unchecked(self):
        argv = build_command(FormValues(mode="species", species="X", double_precision=False),
                             python_exe="python", pipeline_py=Path("pipeline.py"))
        self.assertIn("--no-double-precision", argv)
        self.assertNotIn("--double-precision", argv)  # the default needs no option

    def test_clone_threshold_only_when_changed(self):
        default = build_command(FormValues(mode="species", species="X"), "python", Path("pipeline.py"))
        self.assertNotIn("--clone-threshold", default)
        argv = build_command(FormValues(mode="species", species="X", clone_threshold=0.0), "python", Path("pipeline.py"))
        self.assertEqual(argv[argv.index("--clone-threshold") + 1], "0")


    def test_stop_step_only_when_before_last(self):
        default = build_command(FormValues(mode="species", species="X"), "python", Path("pipeline.py"))
        self.assertNotIn("--stop-step", default)
        argv = build_command(FormValues(mode="species", species="X", stop_step=6), "python", Path("pipeline.py"))
        self.assertEqual(argv[argv.index("--stop-step") + 1], "6")

    def test_extra_analysis_flags(self):
        default = build_command(FormValues(mode="species", species="X"), "python", Path("pipeline.py"))
        for flag in ("--ani", "--papers", "--niche"):
            self.assertNotIn(flag, default)
        argv = build_command(FormValues(mode="species", species="X", ani=True, papers=True, niche=True),
                             "python", Path("pipeline.py"))
        for flag in ("--ani", "--papers", "--niche"):
            self.assertIn(flag, argv)

    def test_pr11_analysis_flags(self):
        flags = ("--gmyc", "--med", "--adaptml", "--gene-content")
        default = build_command(FormValues(mode="species", species="X"), "python", Path("pipeline.py"))
        argv = build_command(FormValues(mode="species", species="X", gmyc=True, med=True, adaptml=True,
                                        gene_content=True), "python", Path("pipeline.py"))
        for flag in flags:
            self.assertNotIn(flag, default)
            self.assertIn(flag, argv)

    def test_split_by_gene_content_box(self):
        default = build_command(FormValues(mode="species", species="X"), "python", Path("pipeline.py"))
        argv = build_command(FormValues(mode="species", species="X", split_gene_content=True), "python",
                             Path("pipeline.py"))
        self.assertNotIn("--split-gene-content", default)
        self.assertIn("--split-gene-content", argv)


class FillOutgroupsCommandTests(unittest.TestCase):
    def test_fill_command(self):
        self.assertEqual(build_fill_command("s.csv", "python", Path("fill_outgroups.py")),
                         ["python", "fill_outgroups.py", "s.csv"])

    def test_filled_csv_path_matches_script_default(self):
        self.assertEqual(filled_csv_path("/data/species.csv"), Path("/data/species_outgroups.csv"))


class LocalCopyTests(unittest.TestCase):
    def test_copies_fasta_extensions_non_recursive(self):
        with tempfile.TemporaryDirectory() as tmp:
            src = Path(tmp) / "src"
            nested = src / "nested"
            dest = Path(tmp) / "dest"
            src.mkdir()
            nested.mkdir()
            (src / "a.fna").write_text(">a\nA\n")
            (src / "b.fasta").write_text(">b\nA\n")
            (src / "c.fa").write_text(">c\nA\n")
            (src / "skip.txt").write_text("nope")
            (nested / "hidden.fna").write_text(">h\nA\n")
            copied = copy_local_fastas(src, dest)
            names = sorted(path.name for path in copied)
            self.assertEqual(names, ["a.fna", "b.fasta", "c.fa"])
            self.assertTrue((src / "a.fna").exists())
            self.assertFalse((dest / "hidden.fna").exists())

    def test_overwrite_same_name(self):
        with tempfile.TemporaryDirectory() as tmp:
            src = Path(tmp) / "src"
            dest = Path(tmp) / "dest"
            src.mkdir()
            dest.mkdir()
            (src / "a.fna").write_text("new")
            (dest / "a.fna").write_text("old")
            copy_local_fastas(src, dest)
            self.assertEqual((dest / "a.fna").read_text(), "new")

    def test_missing_source_raises(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(FileNotFoundError):
                copy_local_fastas(Path(tmp) / "missing", Path(tmp) / "dest")


class ResultPathTests(unittest.TestCase):
    def test_local_input_dir_uses_species_folder(self):
        values = FormValues(
            mode="local",
            species="Bacillus subtilis",
            workdir="/work",
        )
        self.assertEqual(
            local_input_dir(values),
            Path("/work/Bacillus_subtilis/input"),
        )

    def test_results_dir_csv_is_workdir(self):
        self.assertEqual(
            results_dir(FormValues(mode="csv", workdir="/out")),
            Path("/out"),
        )

    def test_results_dir_species_uses_folder_name(self):
        self.assertEqual(
            results_dir(FormValues(mode="species", species="Bacillus subtilis", workdir="/out")),
            Path("/out/Bacillus_subtilis"),
        )

    def test_find_ecotype_summaries_in_species_and_batch_layouts(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            one = root / "ecosim_output_x" / "ecotype_summary.csv"
            two = root / "Bacillus_subtilis" / "ecosim_output_y" / "ecotype_summary.csv"
            one.parent.mkdir(parents=True)
            two.parent.mkdir(parents=True)
            one.write_text("file,ecotype_count\n")
            two.write_text("file,ecotype_count\n")
            found = {path.resolve() for path in find_ecotype_summaries(root)}
            self.assertEqual(found, {one.resolve(), two.resolve()})


class ResolveWorkdirTests(unittest.TestCase):
    def test_relative_path_resolves_against_cwd(self):
        resolved = resolve_workdir(".")
        self.assertTrue(Path(resolved).is_absolute())
        self.assertEqual(Path(resolved), Path(".").expanduser().resolve())

    def test_expands_user_home(self):
        resolved = resolve_workdir("~")
        self.assertEqual(Path(resolved), Path.home().resolve())


class PipelineRunnerTests(unittest.TestCase):
    def test_start_sets_python_unbuffered_env(self):
        proc = mock.MagicMock()
        proc.poll.return_value = None
        proc.stdout = StringIO("")
        proc.wait.return_value = 0
        events: queue.Queue = queue.Queue()
        with mock.patch("ui.subprocess.Popen", return_value=proc) as popen:
            runner = PipelineRunner()
            runner.start([sys.executable, "-c", "pass"], Path("."), events)
            env = popen.call_args.kwargs["env"]
        self.assertEqual(env["PYTHONUNBUFFERED"], "1")
        self.assertIn("PATH", env)
        deadline = time.time() + 2
        while time.time() < deadline:
            try:
                kind, _payload = events.get(timeout=0.1)
            except queue.Empty:
                continue
            if kind == "done":
                break

    def test_streams_output_and_exit_code(self):
        events: queue.Queue = queue.Queue()
        runner = PipelineRunner()
        runner.start(
            [sys.executable, "-c", "print('hello-ui'); raise SystemExit(0)"],
            cwd=Path("."),
            events=events,
        )
        lines = []
        code = None
        deadline = time.time() + 10
        while time.time() < deadline:
            try:
                kind, payload = events.get(timeout=0.2)
            except queue.Empty:
                continue
            if kind == "line":
                lines.append(payload)
            elif kind == "done":
                code = payload
                break
        self.assertFalse(runner.running)
        self.assertEqual(code, 0)
        self.assertTrue(any("hello-ui" in line for line in lines))
        self.assertTrue(runner._proc.stdout.closed)

    def test_batch_with_a_failed_row_does_not_report_success(self):
        # The window shows "Finished" for exit code 0, so the real pipeline.py must not give 0 here.
        # Step 3 in an empty species folder stops at "No GFF3 files" without NCBI or Bakta. Step 3 only:
        # a run through step 8 is refused before any row where EcoSim's helpers are not built.
        events: queue.Queue = queue.Queue()
        runner = PipelineRunner()
        with tempfile.TemporaryDirectory() as tmp:
            csv_path = Path(tmp) / "species.csv"
            csv_path.write_text("Species Name,Genomes,Notes,Outgroup\nFake alpha,,,\n")
            values = FormValues(mode="csv", csv_path=str(csv_path), workdir=tmp, threads=1, start_step=3,
                                stop_step=3)
            # An empty PATH folder: the run's tool-version probes find nothing to start.
            with mock.patch.dict(os.environ, {"PATH": tmp}):
                runner.start(build_command(values, sys.executable, PIPELINE_PY), REPO_ROOT, events)
            lines = []
            code = None
            deadline = time.time() + 120
            while time.time() < deadline:
                try:
                    kind, payload = events.get(timeout=0.2)
                except queue.Empty:
                    continue
                if kind == "line":
                    lines.append(payload)
                elif kind == "done":
                    code = payload
                    break
        self.assertTrue(any("Succeeded: 0, Failed: 1" in line for line in lines), lines[-5:])
        self.assertEqual(code, 1)

    def test_stop_kills_long_process(self):
        events: queue.Queue = queue.Queue()
        runner = PipelineRunner()
        runner.start(
            [sys.executable, "-c", "import time; time.sleep(30)"],
            cwd=Path("."),
            events=events,
        )
        time.sleep(0.3)
        self.assertTrue(runner.running)
        runner.stop()
        deadline = time.time() + 10
        code = None
        while time.time() < deadline:
            try:
                kind, payload = events.get(timeout=0.2)
            except queue.Empty:
                continue
            if kind == "done":
                code = payload
                break
        self.assertFalse(runner.running)
        self.assertTrue(runner.was_stopped)
        self.assertIsNotNone(code)
        self.assertNotEqual(code, 0)

    def test_second_start_ignored_while_running(self):
        events: queue.Queue = queue.Queue()
        runner = PipelineRunner()
        runner.start(
            [sys.executable, "-c", "import time; time.sleep(5)"],
            cwd=Path("."),
            events=events,
        )
        time.sleep(0.2)
        first_proc = runner._proc
        runner.start(
            [sys.executable, "-c", "print('should-not-run')"],
            cwd=Path("."),
            events=events,
        )
        self.assertIs(runner._proc, first_proc)
        runner.stop()
        deadline = time.time() + 10
        while time.time() < deadline:
            try:
                kind, _payload = events.get(timeout=0.2)
            except queue.Empty:
                continue
            if kind == "done":
                break


class FindBaktaDbsTests(unittest.TestCase):
    def test_finds_db_and_db_light_only_with_version_json(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "bakta_db"
            for name in ("db", "db-light", "empty"):
                (root / name).mkdir(parents=True)
            (root / "db" / "version.json").write_text("{}")
            (root / "db-light" / "version.json").write_text("{}")
            found = find_bakta_dbs([root, root])
            self.assertEqual(found, [str((root / "db").resolve()), str((root / "db-light").resolve())])

    def test_missing_root_finds_nothing(self):
        self.assertEqual(find_bakta_dbs([Path("/no/such/bakta_db")]), [])


class StepTimingTests(unittest.TestCase):
    """The window reads each step's time from the lines pipeline.py prints (steps/timing.py)."""

    def test_parse_duration(self):
        from ui import parse_duration
        for text, seconds in (("3.2s", 3.2), ("0.0s", 0.0), ("42s", 42), ("12m 04s", 724), ("1h 02m 03s", 3723),
                              ("25h 00m 00s", 90000)):
            self.assertEqual(parse_duration(text), seconds, text)
        for text in ("", "soon", "12m", "1:02:03"):
            self.assertIsNone(parse_duration(text), text)

    def test_durations_round_trip_with_the_pipeline_s_own_format(self):
        from steps.timing import format_duration as pipeline_format
        from ui import format_duration, parse_duration
        for seconds in (0.4, 9.9, 10, 59, 60, 724, 3599, 3600, 3723, 90061):
            self.assertAlmostEqual(parse_duration(pipeline_format(seconds)), seconds, places=1)
        for seconds in (12, 724, 3723):  # the running step is shown in the same form
            self.assertEqual(format_duration(seconds), pipeline_format(seconds))
        self.assertEqual(format_duration(4.9), "4s")

    def test_a_finished_step(self):
        from ui import StepTiming, parse_timing_line
        self.assertEqual(parse_timing_line("⏱  Step 5 (Build full core tree) took 12m 04s"),
                         StepTiming("5", "Build full core tree", 724.0))
        self.assertEqual(parse_timing_line("⏱  Step 4b (Collapse clones) took 3.2s\n"),
                         StepTiming("4b", "Collapse clones", 3.2))
        self.assertEqual(parse_timing_line("⏱  Step niche (Niche association) took 42s").step, "niche")

    def test_a_label_with_brackets_of_its_own(self):
        from ui import parse_timing_line
        timing = parse_timing_line("⏱  Step 2 (Annotate genomes (Bakta)) took 1h 02m 03s")
        self.assertEqual((timing.label, timing.seconds), ("Annotate genomes (Bakta)", 3723.0))

    def test_a_failed_step(self):
        from ui import parse_timing_line
        timing = parse_timing_line("⏱  Step 8 (EcoSim) failed after 1h 02m 03s")
        self.assertEqual((timing.step, timing.seconds, timing.failed), ("8", 3723.0, True))

    def test_a_gene_count_within_a_step(self):
        from ui import parse_timing_line
        timing = parse_timing_line("⏱  Step 8/g20 (EcoSim, 20 genes) took 10m 00s [20 runs, mean 30s]")
        self.assertEqual((timing.step, timing.label, timing.seconds, timing.runs, timing.mean_seconds),
                         ("8/g20", "EcoSim, 20 genes", 600.0, 20, 30.0))
        self.assertTrue(timing.is_detail)
        one = parse_timing_line("⏱  Step 8/full_core (EcoSim, full core) took 10m 00s [1 run, mean 10m 00s]")
        self.assertEqual((one.runs, one.mean_seconds), (1, 600.0))
        self.assertFalse(parse_timing_line("⏱  Step 8 (EcoSim) took 2s").is_detail)

    def test_the_lines_the_pipeline_prints_are_the_lines_the_window_reads(self):
        from steps.timing import COMPLETED, FAILED, timing_line
        from ui import parse_timing_line
        row = {"step": "7b", "label": "Per-draw trees", "seconds": "724.2", "status": COMPLETED}
        self.assertEqual(parse_timing_line(timing_line(row)).seconds, 724.0)
        self.assertTrue(parse_timing_line(timing_line({**row, "status": FAILED})).failed)
        detail = {**row, "step": "7b/g3", "label": "per-draw trees, 3 genes", "runs": "20", "mean_seconds": "36.21"}
        self.assertEqual(parse_timing_line(timing_line(detail)).runs, 20)

    def test_other_lines_are_not_timings(self):
        from ui import parse_timing_line
        for line in ("", "--- 5. Building unrooted tree using FastTree ---", "⏱  Step timings for Test species",
                     "  5                 Build full core tree          12m 04s   40.0%  completed",
                     "  total (timed steps)      1h 00m 00s  100.0%", "Step 5 (tree) took 12m 04s",
                     "⏱  Step 5 (tree) took a while"):
            self.assertIsNone(parse_timing_line(line), line)

    def test_what_a_line_adds_to_the_list_of_step_times(self):
        from ui import timing_entry
        self.assertEqual(timing_entry("⏱  Step 5 (Build full core tree) took 12m 04s"),
                         "5 · Build full core tree: 12m 04s")
        self.assertEqual(timing_entry("⏱  Step 8 (EcoSim) failed after 1h 02m 03s"), "8 · EcoSim: 1h 02m 03s  (failed)")
        self.assertEqual(timing_entry("⏱  Step 8/g20 (EcoSim, 20 genes) took 10m 00s [20 runs, mean 30s]"),
                         "      EcoSim, 20 genes: 10m 00s (20 runs, mean 30s)")
        self.assertEqual(timing_entry("⏱  Step 8/full_core (EcoSim, full core) took 9m 00s [1 run, mean 9m 00s]"),
                         "      EcoSim, full core: 9m 00s (1 run, mean 9m 00s)")
        self.assertEqual(timing_entry("Row 3: Vibrio vulnificus"), "— Vibrio vulnificus —")  # a CSV batch's next species
        for line in ("Row 3 failed with exit code 1; continuing to next row.", "--- 8. Running EcoSim ---",
                     "⏱  Step timings for Vibrio vulnificus", ""):
            self.assertIsNone(timing_entry(line), line)

    def test_the_status_line_shows_the_running_step_s_time_beside_the_run_s(self):
        from ui import progress_status
        self.assertEqual(progress_status("Step 8 of 10 · EcoSim", 37, 101, 724, 3725),
                         "Step 8 of 10 · EcoSim · 37/101  ·  step 12m 04s  ·  1:02:05 elapsed")
        self.assertEqual(progress_status("Step 5 of 10 · Build tree", 0, 0, 59.7, 61),
                         "Step 5 of 10 · Build tree  ·  step 59s  ·  0:01:01 elapsed")

    def test_timing_lines_do_not_change_the_step_the_window_shows(self):
        self.assertIsNone(step_from_line("⏱  Step 5 (Build full core tree) took 12m 04s"))
        self.assertIsNone(line_kind("⏱  Step 5 (Build full core tree) took 12m 04s"))
        self.assertEqual(line_kind("⏱  Step 8 (EcoSim) failed after 1h 02m 03s"), "error")


if __name__ == "__main__":
    unittest.main()
