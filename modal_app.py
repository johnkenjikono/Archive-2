"""Run the ecotype pipeline on Modal.

One-time:  modal run modal_app.py::download_bakta_db            (add --light for the small db)
One run:   modal run --detach modal_app.py --species "Treponema pallidum" --outgroup "Treponema paraluiscuniculi" --extra "--sample-size 10"
           (--detach is required: the command returns at once and the run continues on Modal)
Batch:     modal run --detach modal_app.py --csv-file species.csv --extra "--niche --papers --keep annotations,core_alignment"
           (one container per species, in parallel; returns at once, follow the runs on the Modal dashboard)
All tools: add to --extra: --ani --gene-content --gmyc --med --adaptml --treecluster --mptp
           --fastbaps --poppunk   (all are in the image; a run that starts after step 2 or 6 cannot take them all)
Results:   modal volume get ecotype-results-v2 Treponema_pallidum/ecosim_output_core_gene_alignment .
Timings:   modal volume get ecotype-results-v2 Treponema_pallidum/step_timings.csv .
           (how long each step took, one file per species; pipeline.py writes it into the species folder)
Keys:      ANTHROPIC_API_KEY (--niche, --adaptml, --papers) and optionally NCBI_API_KEY are sent from the repo's .env.
Not here:  --popcogent. PopCOGenT needs a 2017 conda env, Mugsy and Infomap 0.18 built by hand, and aligns every
           pair of genomes, which at 200 genomes does not fit in a container's 24 hours.
"""
import os
import shlex
import subprocess
import sys
from pathlib import Path

import modal

HERE = Path(__file__).parent
CPUS = 16
MEMORY_MB = 64 * 1024  # each parallel Bakta job loads its own db indexes
TIMEOUT = 24 * 60 * 60  # Modal's maximum
# <Species_name>.ok or .failed per species, holding pipeline.py's exit code; no file: still running, or the
# container timed out or was lost. `modal volume ls ecotype-results-v2 run_status` shows a batch at a glance.
STATUS_DIR = Path("/results/run_status")

image = (
    # Same environment.yml as a local install; run_species and the db download use it via `conda run`.
    modal.Image.from_registry("condaforge/miniforge3:26.7.2-0")
    .apt_install("git", "make", "gcc", "g++", "gfortran")  # g++: pandas 2.2.3 builds from source on Python 3.14
    .add_local_file(HERE / "environment.yml", "/opt/environment.yml", copy=True)
    .run_commands("conda env create -y -f /opt/environment.yml", "conda clean -afy")
    .pip_install("modal==1.5.5")  # the container runtime itself; pipeline deps live in the ecotype env
    # tools/bin is macOS arm64; build the Linux helpers ecosim.jar calls (it looks in <cwd>/bin).
    .add_local_file(HERE / "tools" / "build_ecosim_linux.sh", "/opt/build_ecosim_linux.sh", copy=True)
    .run_commands("bash /opt/build_ecosim_linux.sh /opt/ecosim")
    .env({"ECOSIM_DIR": "/opt/ecosim"})
    # Gubbins (--mask-recombination) pins Python 3.10, so it gets its own env; added last so the
    # layers above stay cached.
    .add_local_file(HERE / "environment-gubbins.yml", "/opt/environment-gubbins.yml", copy=True)
    .run_commands("conda env create -y -f /opt/environment-gubbins.yml", "conda clean -afy")
    # The other delimitation tools, in their own envs as in the README (their pins do not solve with the
    # ecotype env): --poppunk and --treecluster, then --mptp, then R for --fastbaps and --gmyc (ape, splits).
    .run_commands(
        # graph-tool<3: PopPUNK 2.7 fails on graph-tool 4. poppunk>=2.7: or the solver answers with PopPUNK 2.3.
        # CONDA_OVERRIDE_ARCHSPEC: conda picks graph-tool's build for the CPU of the machine building the image;
        # its AVX-512 build then dies (SIGILL, no message) on the Modal machines without AVX-512.
        'CONDA_OVERRIDE_ARCHSPEC=x86_64_v3 conda create -y -n delimitation -c conda-forge -c bioconda "poppunk>=2.7" "graph-tool<3" treecluster '
        '"setuptools<81"',
        # mPTP is not on conda: built from its v0.2.5 source into /usr/local/bin.
        "apt-get update && apt-get install -y autoconf automake libtool libgsl-dev flex bison"
        " && git clone -q --depth 1 -b v0.2.5 https://github.com/Pas-Kapli/mptp.git /tmp/mptp && cd /tmp/mptp"
        " && ./autogen.sh && ./configure && make && make install && rm -rf /tmp/mptp",
        "conda create -y -n fastbaps -c conda-forge -c bioconda r-fastbaps r-ape",
        "/opt/conda/envs/fastbaps/bin/Rscript -e 'install.packages(c(\"paran\", \"splits\"), "
        "repos=c(\"http://R-Forge.R-project.org\", \"https://cloud.r-project.org\"))' "
        "-e 'library(splits); library(fastbaps)'",  # the second -e fails the build if either is missing
        "conda clean -afy",
    )
    # After the ecotype env's own bin, which `conda run -n ecotype` puts first.
    .env({"PATH": "/opt/conda/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin"
                  ":/opt/conda/envs/delimitation/bin:/opt/conda/envs/fastbaps/bin"})
    # Only the code: local species result folders stay off the image.
    .add_local_file(HERE / "pipeline.py", "/repo/pipeline.py")
    .add_local_dir(HERE / "steps", "/repo/steps", ignore=["__pycache__"])
    .add_local_file(HERE / "tools" / "ecosim.jar", "/repo/tools/ecosim.jar")
)

def _api_keys():
    """The API keys from the repo's .env, and nothing else in it. {} in the container, which has no .env."""
    if not (HERE / ".env").is_file():
        return {}
    from steps.dotenv import dotenv_values

    values = dotenv_values(HERE / ".env")
    return {k: values[k] for k in ("ANTHROPIC_API_KEY", "NCBI_API_KEY") if k in values}


app = modal.App("ecotype-pipeline", image=image)
bakta_db = modal.Volume.from_name("bakta-db", create_if_missing=True)
# v2: a v1 Volume is only recommended for 5 concurrent writers and caps at 500,000 files; a batch has far more of both.
results = modal.Volume.from_name("ecotype-results-v2", create_if_missing=True, version=2)


@app.function(volumes={"/bakta": bakta_db}, timeout=TIMEOUT)
def download_bakta_db(light: bool = False):
    """Download the Bakta database into the bakta-db volume (/bakta/db or /bakta/db-light)."""
    subprocess.run(
        ["conda", "run", "--no-capture-output", "-n", "ecotype", "bakta_db", "download",
         "--output", "/bakta", "--type", "light" if light else "full"],
        check=True,
    )
    bakta_db.commit()


@app.function(
    volumes={"/bakta": bakta_db, "/results": results},
    cpu=CPUS, memory=MEMORY_MB, timeout=TIMEOUT,
    # Only these two keys from the repo's .env: the rest (ECOSIM_DIR, ECOSIM_JAR) are local paths that
    # would replace the image's /opt/ecosim.
    secrets=[modal.Secret.from_dict(_api_keys())],
    # One more attempt after a timeout or a lost container; a pipeline that exits non-zero is not retried
    # (see run_species). Bakta skips genomes it already annotated, but only while intermediate_bakta/ is
    # still there: pass --keep annotations so a late retry stays cheap.
    retries=1,
    # Preemption restarts a run from Panaroo. ECOTYPE_NONPREEMPTIBLE=1 at launch avoids that at 3x the price.
    nonpreemptible=os.environ.get("ECOTYPE_NONPREEMPTIBLE") == "1",
)
def run_species(species: str, outgroup: str = "", db: str = "db", extra: str = ""):
    """Run pipeline.py for one species; results land in the ecotype-results volume."""
    cmd = ["conda", "run", "--no-capture-output", "-n", "ecotype", "python", "/repo/pipeline.py", "--species", species,
           "--db", f"/bakta/{db}", "--threads", str(CPUS), "--workdir", "/results",
           *shlex.split(extra)]
    if outgroup:
        cmd += ["--outgroup", outgroup]
    name = species.replace(" ", "_")  # as pipeline.py names the species folder
    STATUS_DIR.mkdir(parents=True, exist_ok=True)
    for old in ("ok", "failed"):  # an earlier run's outcome must not stand for this one
        (STATUS_DIR / f"{name}.{old}").unlink(missing_ok=True)
    results.commit()
    code = 0
    try:
        subprocess.run(cmd, check=True)
    except subprocess.CalledProcessError as e:
        # The pipeline's own failure (a bad flag, no genomes, a step error) would fail again: record it and
        # return, so Modal's retry is left for timeouts and lost containers.
        code = e.returncode
        print(f"pipeline.py failed for {species} (exit {code}); not retried.", file=sys.stderr)
    finally:
        results.commit()  # keep partial output on failure so --start-step can resume
    (STATUS_DIR / f"{name}.{'failed' if code else 'ok'}").write_text(f"exit {code}\n")
    results.commit()


@app.local_entrypoint()
def main(species: str = "", csv_file: str = "", outgroup: str = "", db: str = "db", extra: str = ""):
    """--db is db or db-light; --extra is passed to pipeline.py, e.g. "--sample-size 5 --start-step 4"."""
    if csv_file:
        from pipeline import load_species_outgroups_from_csv

        rows = load_species_outgroups_from_csv(csv_file)
        # spawn, not starmap: every row is handed to Modal before this returns (see the single-species note).
        for row, sp, og in rows:
            print(f"Row {row} {sp}: started as {run_species.spawn(sp, og, db, extra).object_id}")
        print(f"Started {len(rows)} run(s). With --detach they keep running after this exits.")
    elif species:
        # spawn, not remote: hand the run to Modal and return, so it can't be cancelled by this terminal
        # disconnecting (e.g. a laptop sleeping). Needs `modal run --detach`, or the app stops on return.
        call = run_species.spawn(species, outgroup, db, extra)
        print(f"Started {species} as {call.object_id}. With --detach it keeps running after this exits; "
              "without it, the run stops now. Follow it with `modal app logs <app id>`.")
    else:
        sys.exit("Pass --species or --csv-file")
