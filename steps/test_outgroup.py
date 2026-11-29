"""Run from the repo root: python -m unittest steps.test_outgroup"""
import os
import random
import stat
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from Bio import Phylo

from steps import download_outgroup
from steps.download_outgroup import select_outgroup
from steps.move_largest_numeric import move_largest_numeric_to_top
from steps.reroot_tree import _resolve_outgroup_name

INGROUP = [Path(f"/x/g{i}.fna") for i in (1, 2, 3)]
WITHIN = {("g1", "g2"): 99.5, ("g1", "g3"): 99.0, ("g2", "g3"): 99.2}  # ingroup minimum 99.0
CANDIDATES = {"GCF_A": "Genus closest", "GCF_B": "Genus farther"}


def run(ani, sample_size=20):
    """select_outgroup with NCBI and fastANI faked; ani maps (candidate, genome) to ANI, absent = unreported."""
    table = {frozenset(k): v for k, v in {**WITHIN, **ani}.items()}

    def fake_fastani(queries, out_tsv, threads=8, refs=None):
        with open(out_tsv, "w") as f:
            for q in queries:
                for r in refs or queries:
                    if (v := table.get(frozenset((Path(q).stem, Path(r).stem)))) is not None:
                        f.write(f"{q}\t{r}\t{v}\t10\t10\n")
        return out_tsv

    with tempfile.TemporaryDirectory() as d, \
            mock.patch.object(download_outgroup, "outgroup_candidates", return_value=CANDIDATES), \
            mock.patch.object(download_outgroup, "download_genomes",
                              side_effect=lambda accs, out: {a: Path(out) / f"{a}.fna" for a in accs}), \
            mock.patch.object(download_outgroup, "run_fastani", side_effect=fake_fastani), \
            mock.patch.object(download_outgroup, "ANI_SAMPLE", sample_size):
        return select_outgroup("Genus species", INGROUP, d)


def both(a, b):
    """ANI of candidates A and B to every ingroup genome."""
    return {**{("GCF_A", f"g{i}"): a for i in (1, 2, 3)}, **{("GCF_B", f"g{i}"): b for i in (1, 2, 3)}}


class OutgroupLeafTest(unittest.TestCase):
    def test_type_strain_gcf_id_resolves_to_sampled_gca_leaf(self):
        from pipeline import _outgroup_leaf
        with tempfile.TemporaryDirectory() as d:
            tree = Path(d) / "t.nwk"
            tree.write_text("((GCA_000001.1:1,GCA_000002.1:1):1,GCA_000003.2:1);")
            self.assertEqual(_outgroup_leaf(tree, "GCF_000003.2"), "GCA_000003.2")
            self.assertEqual(_outgroup_leaf(tree, "GCA_000001.1.fna"), "GCA_000001.1")
            self.assertIsNone(_outgroup_leaf(tree, None))


# Sampled genomes are GenBank (GCA_) assemblies; GCA_900009.1 has the largest accession number.
SAMPLED = ["GCA_000001.1", "GCA_900009.1", "GCA_000003.2", "GCA_000004.1"]
UNROOTED = "((GCA_000001.1:0.1,GCA_900009.1:0.1):0.1,GCA_000003.2:0.1,GCA_000004.1:0.1);\n"


def write_alignment(folder):
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "core_gene_alignment.aln").write_text("".join(f">{n}\n{base * 8}\n" for n, base in zip(SAMPLED, "ACGT")))
    (folder / "core_alignment_header.embl").write_text("")
    return folder / "core_gene_alignment.aln"


def first_id(fasta):
    return Path(fasta).read_text().split()[0][1:]


def root_leaves(tree):
    """The leaves hanging directly off the root: after step 6, the genome the tree is rooted on."""
    return [c.name for c in Phylo.read(tree, "newick").root.clades if c.is_terminal()]


class Step4RootTest(unittest.TestCase):
    """EcoSim takes the first FASTA record as its outgroup, so step 4 has to put first the genome
    that steps 4b-6 resolve the root id to."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        self.alignment = write_alignment(self.base)
        self.sorted = self.base / "sorted.fasta"

    def test_root_id_is_matched_the_way_step_6_matches_it(self):
        for target in ("GCF_000003.2", "GCA_000003.2.fna", "GCA_000003.2.fasta", "GCA_000003.2"):
            with self.subTest(target=target):
                self.assertTrue(move_largest_numeric_to_top(str(self.alignment), str(self.sorted), target_id=target))
                self.assertEqual(first_id(self.sorted), _resolve_outgroup_name(target, SAMPLED))
                self.assertEqual(first_id(self.sorted), "GCA_000003.2")

    def test_unmatched_root_id_does_not_fall_back_to_another_genome(self):
        self.assertFalse(move_largest_numeric_to_top(str(self.alignment), str(self.sorted), target_id="GCF_000777.1"))
        self.assertFalse(self.sorted.exists())

    def test_first_record_is_the_leaf_the_tree_is_rooted_on(self):
        from pipeline import run_tree_pipeline
        temp = self.base / "pipeline_temp_core_gene_alignment"
        (temp / "trees_final").mkdir(parents=True)
        (temp / "trees_final" / "core_gene_alignment_sorted_tree.nwk").write_text(UNROOTED)  # as step 5 leaves it
        run_tree_pipeline(str(self.alignment), 4, "GCF_000003.2", str(self.base), threads=1, stop_step=6)
        self.assertEqual(root_leaves(self.base / "rerooted_trees" / "core_gene_alignment.nwk"),
                         [first_id(temp / "tree_rdy_fastas" / "core_gene_alignment_sorted.fasta")])


class TypeStrainRootTest(unittest.TestCase):
    """pipeline.py without an outgroup, against a fake `datasets` CLI that names the reference genome."""

    def run_steps_4_to_6(self, reference):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        work = Path(tmp.name)
        folder = work / "Test_species"
        write_alignment(folder / "output_roary" / "results")
        temp = folder / "pipeline_temp_core_gene_alignment"
        (temp / "trees_final").mkdir(parents=True)
        (temp / "trees_final" / "core_gene_alignment_sorted_tree.nwk").write_text(UNROOTED)  # as step 5 leaves it
        fake = work / "bin" / "datasets"
        fake.parent.mkdir()
        fake.write_text(f"""#!/bin/sh
echo '{{"accession":"{reference}","organism":{{"organism_name":"Test species"}},"assembly_info":{{"refseq_category":"reference genome"}}}}'
""")
        fake.chmod(fake.stat().st_mode | stat.S_IEXEC)
        env = {**os.environ, "PATH": f"{fake.parent}{os.pathsep}{os.environ['PATH']}"}
        repo = Path(__file__).resolve().parent.parent
        done = subprocess.run([sys.executable, str(repo / "pipeline.py"), "--species", "Test species", "--workdir", str(work),
                               "--start-step", "4", "--stop-step", "6", "--no-auto-outgroup", "--threads", "1"],
                              capture_output=True, text=True, env=env)
        self.assertEqual(done.returncode, 0, done.stdout[-2000:] + done.stderr[-2000:])
        return (first_id(temp / "tree_rdy_fastas" / "core_gene_alignment_sorted.fasta"),
                root_leaves(folder / "rerooted_trees" / "Test species.nwk"))

    def test_sampled_reference_genome_is_the_root(self):
        self.assertEqual(self.run_steps_4_to_6("GCF_000003.2"), ("GCA_000003.2", ["GCA_000003.2"]))

    def test_unsampled_reference_genome_falls_back_to_the_largest_accession(self):
        self.assertEqual(self.run_steps_4_to_6("GCF_000777.1"), ("GCA_900009.1", ["GCA_900009.1"]))


class Step6RootTest(unittest.TestCase):
    """Step 6 in a species folder that still holds an earlier run's rooted tree (it is kept by default)."""

    def test_failed_rooting_stops_the_run_despite_an_earlier_rooted_tree(self):
        from pipeline import run_tree_pipeline
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        base = Path(tmp.name)
        alignment = write_alignment(base)
        temp = base / "pipeline_temp_core_gene_alignment"  # as steps 4 and 5 leave it
        (temp / "tree_rdy_fastas").mkdir(parents=True)
        (temp / "tree_rdy_fastas" / "core_gene_alignment_sorted.fasta").write_text(alignment.read_text())
        (temp / "trees_final").mkdir()
        (temp / "trees_final" / "core_gene_alignment_sorted_tree.nwk").write_text(UNROOTED)
        earlier = base / "rerooted_trees" / "core_gene_alignment.nwk"
        earlier.parent.mkdir()
        earlier.write_text("(outgroup:1,(old1:0.1,old2:0.1):0.1);\n")
        with self.assertRaises(SystemExit) as stopped:
            # No leaf has this id, so the new tree cannot be rooted.
            run_tree_pipeline(str(alignment), 6, "GCF_000777.1", str(base), threads=1, stop_step=6)
        self.assertEqual(stopped.exception.code, 1)


class AnnotatedOutgroupTest(unittest.TestCase):
    """Folders from before outgroup.json: is the 'outgroup' genome already in the run's data?"""
    def check(self, files, input_fasta=None):
        from pipeline import _annotated_outgroup
        with tempfile.TemporaryDirectory() as d:
            for rel, text in files.items():
                (Path(d) / rel).parent.mkdir(parents=True, exist_ok=True)
                (Path(d) / rel).write_text(text)
            return _annotated_outgroup(d, input_fasta and Path(d) / input_fasta)

    def test_bakta_folder(self):
        self.assertTrue(self.check({"intermediate_bakta/outgroup/outgroup.gff3": ""}))

    def test_gene_table_header(self):
        self.assertTrue(self.check({"pangenome/gene_presence_absence.csv": "Gene,Non-unique Gene name,Annotation,g1,outgroup\n"}))
        self.assertFalse(self.check({"pangenome/gene_presence_absence.csv": "Gene,Non-unique Gene name,Annotation,g1,g2\n"}))

    def test_alignment_record(self):
        self.assertTrue(self.check({"my.aln": ">g1\nAC\n>outgroup\nAC\n"}, "my.aln"))
        self.assertFalse(self.check({"output_roary/results/core_gene_alignment.aln": ">g1\nAC\n>outgroup_x\nAC\n"}))

    def test_nothing_on_disk(self):
        self.assertFalse(self.check({}))


class SelectOutgroupTest(unittest.TestCase):
    def test_closest_passing_wins(self):
        acc, org, sel = run(both(98.5, 90.0))
        self.assertEqual((acc, org), ("GCF_A", "Genus closest"))
        self.assertEqual((sel["ingroup_min_ani"], sel["chosen_max_ani"]), (99.0, 98.5))
        self.assertEqual(sel["candidate_mean_ani"]["GCF_B"]["mean_ani_to_sample"], 90.0)

    def test_closest_failing_is_skipped(self):
        ani = both(98.5, 90.0)
        ani[("GCF_A", "g1")] = 99.1  # closer to g1 than g1 and g3 are to each other
        self.assertEqual(run(ani)[0], "GCF_B")

    def test_unreported_ani_is_not_assumed_distant(self):
        ani = both(98.5, 90.0)
        del ani[("GCF_A", "g2")]  # fastANI silent: below ~80%, i.e. not measured
        self.assertEqual(run(ani)[0], "GCF_B")

    def test_none_passing_raises(self):
        with self.assertRaisesRegex(RuntimeError, "minimum pairwise ANI"):
            run(both(99.3, 99.6))
        with self.assertRaisesRegex(RuntimeError, "none within fastANI range"):
            run({})  # every candidate too divergent to measure

    def test_sample_pass_is_verified_against_every_ingroup_genome(self):
        left_out = (set(INGROUP) - set(random.Random(42).sample(sorted(INGROUP), 2))).pop().stem
        ani = both(98.5, 90.0)
        ani[("GCF_A", left_out)] = 99.9  # only the full check sees this
        self.assertEqual(run(ani, sample_size=2)[0], "GCF_B")


if __name__ == "__main__":
    unittest.main()
