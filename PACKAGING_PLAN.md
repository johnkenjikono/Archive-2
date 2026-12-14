# Download package plan: Linux, Mac (Apple Silicon), Mac (Intel)

Goal: someone with no conda, git or compiler downloads one file for their computer, runs one
command, and gets a working window (`ui/ui.py`) and `pipeline.py`. Today that takes a git clone,
a Miniforge install, a `conda env create`, and on Linux and Intel Macs a compiler to build
EcoSim's helpers.

## Decisions needed first

1. **Small installer or self-contained installer?** Recommended: small (option A).
   - **A. Small download, installs from the internet.** A ~3 MB archive per platform with the
     code, EcoSim helpers already built for that platform, and an `install.sh` that fetches
     micromamba and creates the environment from a pinned lock file. Needs internet at install
     time (the Bakta database needs it anyway). Least to build and maintain.
   - **B. Self-contained installer.** `constructor` builds a `.sh` (Linux) or `.pkg` (Mac) with
     every conda package inside, roughly 1–2 GB each. Works offline, but three large uploads per
     release and a second tool to learn. Only worth it if users install on machines without
     internet.
2. **Sign and notarize the Mac packages?** Unsigned files downloaded in a browser are blocked by
   Gatekeeper. Signing needs an Apple Developer ID (99 USD a year). Recommended: no; ship a
   `.tar.gz` and have `install.sh` clear the quarantine flag on its own folder. Revisit if users
   get stuck.
3. **Which optional tools are in the package?** Recommended: the `ecotype` environment only.
   Gubbins (`--mask-recombination`, about 450 MB) and the delimitation tools (PopPUNK,
   TreeCluster, fastbaps, about 2.6 GB) stay opt-in: `install.sh --with-gubbins`,
   `--with-delimitation`.
4. **Windows** is out of scope here; WSL users take the Linux package.

The rest of this plan assumes A, unsigned, `ecotype` only.

## What is platform-specific today

| Piece | Linux x86_64 | Mac Apple Silicon | Mac Intel |
|---|---|---|---|
| Conda environment | `linux-64` | `osx-64` under Rosetta (`CONDA_SUBDIR=osx-64`) | `osx-64` |
| EcoSim helpers (`fasttree`, `hillclimb`, `npopCI`, `omegaCI`, `sigmaCI`, `demarcation`) | built by `tools/build_ecosim_linux.sh` into `tools/linux/bin` | shipped in `tools/bin` (arm64) | built with Homebrew GCC into `tools/intel/bin` |
| `ecosim.jar`, Python code | same everywhere | same | same |
| Bakta database | downloaded by the user (4 GB light, 70 GB full) | same | same |

Two problems found while checking, both of which the package must fix:

- **The bundled Apple Silicon helpers do not run on a clean Mac.** They load
  `libgfortran`, `libgomp`, `libquadmath` and `libomp` from `/opt/homebrew/...`, so they only
  work where Homebrew GCC and libomp are installed. An Intel build made the documented way has
  the same dependency.
- **`pipeline.py` picks `tools/intel` on any Mac where that folder exists**, so each package must
  contain exactly one set of helpers, in the folder that platform's code path looks in.

## The package

One archive per platform, attached to a GitHub Release:

```
ecotype-<version>-linux-x86_64.tar.gz
ecotype-<version>-macos-arm64.tar.gz
ecotype-<version>-macos-x86_64.tar.gz
```

Contents:

```
ecotype/
  pipeline.py  fill_outgroups.py  run_from_link.py  steps/  ui/
  tools/ecosim.jar
  tools/bin | tools/linux/bin | tools/intel/bin     # this platform's helpers only
  conda-lock.txt                                    # explicit lock file for this platform
  install.sh                                        # one-time setup
  ecotype-ui  ecotype                               # launchers: window, command line
  README.md  QUICKSTART.md  VERSION
```

`install.sh` does, in order:

1. Checks the platform matches the archive; on Apple Silicon, checks Rosetta is installed and
   prints `softwareupdate --install-rosetta` if not.
2. On a Mac, removes the quarantine flag from its own folder (`xattr -dr com.apple.quarantine`).
3. Downloads micromamba into `ecotype/.micromamba/` (no system-wide install, nothing added to
   the shell profile).
4. Creates the environment in `ecotype/env/` from `conda-lock.txt`, then pip-installs the three
   pinned pip packages.
5. Runs the pipeline's existing preflight (`pipeline.py` already checks the EcoSim helpers and
   tools) and prints the Bakta database command as the next step.

The launchers replace `run_ui.sh`'s `conda run -n ecotype` with the packaged environment's
Python, so nothing depends on the user's own conda.

## Work, in order

1. **Make the EcoSim helpers self-contained.** → verify: `otool -L` (Mac) / `ldd` (Linux) on each
   built helper lists only system libraries.
   - Build with static `libgfortran`, `libquadmath` and `libgomp` (`-static-libgfortran
     -static-libgcc`, static OpenMP), or copy the dylibs beside the binaries and rewrite the
     paths with `install_name_tool`. Static is simpler if the EcoSim Makefile accepts the flags.
   - Extend `tools/build_ecosim_linux.sh` rather than adding a second script; it already takes an
     output folder and a compiler.
2. **Pin the environment per platform.** → verify: creating the env from the lock file on a clean
   machine gives the same package list twice.
   - Generate explicit lock files for `linux-64` and `osx-64` from `environment.yml`
     (`conda-lock` or `micromamba env export --explicit`). Two lock files cover three packages.
   - Check whether every package now has an `osx-arm64` build. If so the Apple Silicon package
     can drop Rosetta; if not, keep `osx-64`. Not checked yet.
3. **Write `install.sh` and the two launchers.** → verify: on a machine with no conda,
   `./install.sh && ./ecotype --help` works.
4. **Build in GitHub Actions**, one job per platform, triggered by a version tag. → verify: three
   archives appear on a draft release.
   - Each job: build the helpers (step 1), assemble the folder, run the smoke test (step 5),
     upload the archive.
   - Runners: `ubuntu-latest`, an Apple Silicon macOS runner, an Intel macOS runner. Confirm
     which Intel macOS runner label GitHub still offers before relying on it; if none, the Intel
     helpers can be cross-compiled on Apple Silicon with `arch -x86_64` and Rosetta.
   - Build Linux helpers on the oldest supported Ubuntu image (or in a `manylinux` container) so
     they run on older glibc.
5. **Smoke test in CI on each platform.** → verify: the job fails if any of these fail.
   - `install.sh` on the fresh runner.
   - The existing unit tests with the packaged Python.
   - Each helper starts (`hillclimb` etc. run and exit) and `java -jar tools/ecosim.jar` loads.
   - `import tkinter` works (the window itself cannot be opened on a headless runner).
   - Not in CI: a real pipeline run, which needs the Bakta database. Do one 10-genome
     *Treponema pallidum* run by hand per platform before each release.
6. **Docs.** → verify: `steps/test_readme.py` passes.
   - README and QUICKSTART get a "Download" section ahead of the conda instructions, which stay
     as the developer path.
   - Remove the "Apple Silicon only" EcoSim troubleshooting row once Intel is packaged.

## Risks

- **Bioconda solves drift.** The lock files fix this for a release, but each new release needs
  them regenerated and retested; Bakta's database version must match the Bakta version pinned.
- **Intel Mac support is ageing.** Bioconda and GitHub runners both still carry `osx-64`, but
  that will end. The Apple Silicon package using `osx-64` under Rosetta has the same exposure,
  which is the reason to check native `osx-arm64` builds in step 2.
- **Unsigned Mac binaries.** Clearing quarantine in `install.sh` works when the user runs the
  script from Terminal; double-clicking in Finder will still be blocked.
- **`pandas` built from source.** `modal_app.py` notes that the pinned pandas compiles from
  source on the newest Python, which needs a C++ compiler. The lock file must pin a Python
  version that has a pandas wheel, or the package would need a compiler after all.
- **Install size.** The `ecotype` environment is several GB on disk after install; say so on the
  download page, with the Bakta database size.

## Not in this plan

- A double-clickable Mac `.app` or `.dmg`, a Linux `.deb`/AppImage, or a Homebrew formula.
- Bundling the Bakta database.
- Auto-update.
- A Docker image (Modal already covers the container case).
