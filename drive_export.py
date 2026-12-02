"""Copy the pipeline results from the ecotype-results-v2 Modal volume to Google Drive (cloud to cloud).

    modal run --detach drive_export.py        # copy to gdrive:ecotype-results

The copy needs a Modal secret named rclone-conf holding RCLONE_CONF, the text of an rclone.conf
with a Google Drive remote called "gdrive":
    rclone config                             # once, locally: new remote "gdrive", type drive
    modal secret create rclone-conf RCLONE_CONF="$(cat ~/.config/rclone/rclone.conf)"
"""
import os
import subprocess

import modal

app = modal.App("ecotype-drive-export")
image = modal.Image.debian_slim().apt_install("rclone")
results = modal.Volume.from_name("ecotype-results-v2", version=2)

# Per species: EcoSim output (incl. the interactive tree HTML), pangenome, rerooted trees, run info,
# and the other tools' results (TreeCluster, mPTP, fastbaps, PopPUNK in delimitation/; MED in med_output_*/).
# Annotations and leftover work folders are not matched, nor is smoke/ (one level deeper).
FILTERS = [f"--include=/*/{p}" for p in (
    "ecosim_output_core_gene_alignment/**", "pangenome/**", "rerooted_trees/**", "delimitation/**", "med_output_*/**",
    "outgroup.json", "run_parameters.json")]


@app.function(image=image, volumes={"/results": results}, timeout=24 * 3600,
              secrets=[modal.Secret.from_name("rclone-conf")])
def export(dest: str):
    conf = "/tmp/rclone.conf"  # writable, so rclone can refresh the Drive token
    with open(conf, "w") as f:
        f.write(os.environ["RCLONE_CONF"])
    subprocess.run(["rclone", "--config", conf, "copy", "/results", dest, *FILTERS,
                    "--transfers", "8", "--stats", "60s", "--stats-one-line", "-v"], check=True)
    # Compares sizes of every file on both sides; a non-zero exit means the copy is incomplete.
    subprocess.run(["rclone", "--config", conf, "check", "/results", dest, *FILTERS, "--size-only",
                    "--one-way"], check=True)


@app.local_entrypoint()
def main(dest: str = "gdrive:ecotype-results"):
    print("Started", export.spawn(dest).object_id)
