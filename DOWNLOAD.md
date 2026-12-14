# Download

Pick the one file for your machine from the [latest release](https://github.com/johnkenjikono/Archive-2/releases/latest). Each is the whole pipeline plus the EcoSim helper programs built for that platform, already in the folder the pipeline looks in.

| Your machine | File to download | Install (in a terminal) |
|---|---|---|
| Mac with Apple Silicon (M1 or later) | `ecotype-pipeline-<version>-macos-arm64.tar.gz` | `tar -xzf ecotype-pipeline-*-macos-arm64.tar.gz && cd ecotype-pipeline-*-macos-arm64 && bash install.sh` |
| Mac with an Intel processor | `ecotype-pipeline-<version>-macos-x86_64.tar.gz` | `tar -xzf ecotype-pipeline-*-macos-x86_64.tar.gz && cd ecotype-pipeline-*-macos-x86_64 && bash install.sh` |
| Linux (x86_64) | `ecotype-pipeline-<version>-linux-x86_64.tar.gz` | `tar -xzf ecotype-pipeline-*-linux-x86_64.tar.gz && cd ecotype-pipeline-*-linux-x86_64 && bash install.sh` |
| Windows 11 (x86 PC) | The **Linux** file, used inside WSL | In PowerShell as Administrator: `wsl --install`, reboot, open **Ubuntu**. Then, in Ubuntu, the Linux command above |

Not sure which Mac you have? Apple menu > About This Mac: "Chip: Apple M..." is Apple Silicon, "Processor: Intel..." is Intel.

The install commands expect to be run in the folder that holds the downloaded file, with one version of it there. A browser saves it in Downloads, so on a Mac or Linux first run `cd ~/Downloads`. If the browser or a double-click has already unpacked it (Safari may leave a `.tar` file or a folder), skip the `tar` part: `cd` into the unpacked `ecotype-pipeline-...` folder and run `bash install.sh`.

There is no download for Linux on ARM (aarch64), which includes WSL on an ARM Windows PC: some of the tools the pipeline needs are not available for it, and `install.sh` stops there with a message saying so.

## Before you run `install.sh`

| Platform | Install first |
|---|---|
| All | [Miniforge](https://github.com/conda-forge/miniforge) (conda), then open a new terminal |
| Mac, Apple Silicon | Apple's Command Line Tools (`xcode-select --install`; Homebrew's installer also offers them), [Homebrew](https://brew.sh), then `brew install gcc libomp` (libraries the EcoSim helpers use) |
| Mac, Intel | Apple's Command Line Tools as above, [Homebrew](https://brew.sh), then `brew install gcc` |
| Linux and WSL | `sudo apt install -y libgfortran5 libgomp1` (if `install.sh` says it has to build the helpers: `sudo apt install -y build-essential gfortran git`) |

On Windows, unpack and install inside your Linux home (`~`), not under `/mnt/c`. A file downloaded with a Windows browser is in the Windows Downloads folder, so in Ubuntu first copy it over: `cp /mnt/c/Users/<your Windows user name>/Downloads/ecotype-pipeline-*-linux-x86_64.tar.gz ~ && cd ~`, then run the Linux command. See "On Windows (WSL)" in [README.md](README.md) for memory settings and other pitfalls.

## What `install.sh` does

1. Detects the platform (Apple Silicon, Intel Mac, or Linux/WSL).
2. Checks that EcoSim's six helpers for this platform are present and that their libraries are installed. On Linux it builds them with `tools/build_ecosim_linux.sh` if the bundle came without them. On a Mac it clears the "downloaded from the internet" mark from the bundled helpers so macOS will run them.
3. Creates the `ecotype` conda environment from `environment.yml` (with `CONDA_SUBDIR=osx-64` on a Mac). This takes 5 to 15 minutes; an existing `ecotype` environment is kept as it is, never replaced.
4. Confirms that `pipeline.py` starts and finds the NCBI tool, Bakta, Java, MAFFT, Panaroo, EcoSim and a tree builder.

It is safe to run again. If it stops, the last line says what to install or do.

Then continue with step 3 (the Bakta database) of "Getting started, step by step" in [README.md](README.md).

## From a git clone instead

`git clone https://github.com/johnkenjikono/Archive-2.git && cd Archive-2 && bash install.sh` works too. A clone carries only the Apple Silicon helpers: on Linux `install.sh` builds them, and on an Intel Mac it prints the one build command.

## For maintainers: making the bundles

`bash tools/make_bundles.sh` writes the three archives to `dist/` from the git-tracked files. Pushing a tag (`git tag v1.2.0 && git push origin v1.2.0`) runs `.github/workflows/release-bundles.yml`, which builds the Linux and Intel helpers, makes the bundles and attaches them to a release.
