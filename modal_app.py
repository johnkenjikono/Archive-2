"""Run the ecotype pipeline on Modal.

One-time:  modal run modal_app.py::download_bakta_db            (add --light for the small db)
One run:   modal run --detach modal_app.py --species "Treponema pallidum" --outgroup "Treponema paraluiscuniculi" --extra "--sample-size 10"
           (--detach is required: the command returns at once and the run continues on Modal)
Batch:     modal run modal_app.py --csv-file species.csv         (one container per species, in parallel)
           (stays attached and prints each row's outcome at the end: if this terminal disconnects, Modal stops
           every container, and --detach is not known to prevent that for a batch. See "On Modal" in the README)
Results:   modal volume get ecotype-results Treponema_pallidum/ecosim_output_core_gene_alignment .
Not here:  --niche and --adaptml (no Anthropic key reaches the container, so the run stops when it starts), the
           --papers summaries, and --gmyc, --fastbaps, --treecluster, --mptp, --poppunk, --popcogent (R and those
           tools are not in the image, so such a run stops when it starts too). See "On Modal" in the README.
"""
import shlex
import subprocess
import sys
from pathlib import Path

import modal

HERE = Path(__file__).parent
CPUS = 16
MEMORY_MB = 64 * 1024  # each parallel Bakta job loads its own db indexes
TIMEOUT = 24 * 60 * 60  # Modal's maximum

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
    # Only the code: local species result folders stay off the image.
    .add_local_file(HERE / "pipeline.py", "/repo/pipeline.py")
    .add_local_dir(HERE / "steps", "/repo/steps", ignore=["__pycache__"])
    .add_local_file(HERE / "tools" / "ecosim.jar", "/repo/tools/ecosim.jar")
)

app = modal.App("ecotype-pipeline", image=image)
bakta_db = modal.Volume.from_name("bakta-db", create_if_missing=True)
results = modal.Volume.from_name("ecotype-results", create_if_missing=True)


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
)
def run_species(species: str, outgroup: str = "", db: str = "db", extra: str = ""):
    """Run pipeline.py for one species; results land in the ecotype-results volume."""
    cmd = ["conda", "run", "--no-capture-output", "-n", "ecotype", "python", "/repo/pipeline.py", "--species", species,
           "--db", f"/bakta/{db}", "--threads", str(CPUS), "--workdir", "/results",
           *shlex.split(extra)]
    if outgroup:
        cmd += ["--outgroup", outgroup]
    try:
        subprocess.run(cmd, check=True)
    finally:
        results.commit()  # keep partial output on failure so --start-step can resume


@app.local_entrypoint()
def main(species: str = "", csv_file: str = "", outgroup: str = "", db: str = "db", extra: str = ""):
    """--db is db or db-light; --extra is passed to pipeline.py, e.g. "--sample-size 5 --start-step 4"."""
    if csv_file:
        from pipeline import load_species_outgroups_from_csv

        rows = load_species_outgroups_from_csv(csv_file)
        outcomes = run_species.starmap(
            [(sp, og, db, extra) for _, sp, og in rows], return_exceptions=True
        )
        failed = 0
        for (row, sp, _), outcome in zip(rows, outcomes):
            failed += isinstance(outcome, Exception)
            print(f"Row {row} {sp}: {'failed: ' + str(outcome) if isinstance(outcome, Exception) else 'ok'}")
        if failed:
            sys.exit(1)  # as pipeline.py --csv-file does: a failed row must show in the exit status
    elif species:
        # spawn, not remote: hand the run to Modal and return, so it can't be cancelled by this terminal
        # disconnecting (e.g. a laptop sleeping). Needs `modal run --detach`, or the app stops on return.
        call = run_species.spawn(species, outgroup, db, extra)
        print(f"Started {species} as {call.object_id}. With --detach it keeps running after this exits; "
              "without it, the run stops now. Follow it with `modal app logs <app id>`.")
    else:
        sys.exit("Pass --species or --csv-file")
