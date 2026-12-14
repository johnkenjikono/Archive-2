#!/usr/bin/env bash
# One-command installer: bash install.sh
# Detects the platform, creates the "ecotype" conda environment, makes sure EcoSim's native helpers for this
# machine are in place, and checks that everything runs. Safe to run again: finished steps are skipped.
# On Windows, run it inside WSL (Ubuntu); it then follows the Linux path.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT"
HELPERS="demarcation fasttree hillclimb npopCI omegaCI sigmaCI"
say()  { printf '\n==> %s\n' "$*"; }
fail() { printf '\nERROR: %s\n' "$*" >&2; exit 1; }

# 1. Which platform is this, and where does the pipeline look for EcoSim's helpers on it?
case "$(uname -s)" in
    Darwin)
        # Not `uname -m`: a terminal running under Rosetta reports x86_64 on Apple Silicon too.
        if [ "$(/usr/sbin/sysctl -n hw.optional.arm64 2>/dev/null || true)" = "1" ]; then
            platform=macos-arm64;  bin=tools/bin
        else
            platform=macos-x86_64; bin=tools/intel/bin
        fi ;;
    Linux)
        [ "$(uname -m)" = "x86_64" ] || fail "Linux on $(uname -m) is not supported (bioconda lacks some tools). Use an x86_64 machine."
        platform=linux-x86_64; bin=tools/linux/bin ;;
    *)  fail "Unsupported system: $(uname -s). On Windows, run this inside WSL (see DOWNLOAD.md)." ;;
esac
say "Platform: $platform"

# 2. conda is needed further down. The quick checks (3 and 4) come before the long step (5), so that a
#    download for the wrong platform or a missing library is reported at once, not after 15 minutes.
command -v conda >/dev/null || fail "conda not found. Install Miniforge first (https://github.com/conda-forge/miniforge), open a new terminal and run this again."

# 3. EcoSim's native helpers for this platform.
missing=""
for helper in $HELPERS; do [ -x "$bin/$helper" ] || missing="$missing $helper"; done
if [ -n "$missing" ] && [ "$platform" = "linux-x86_64" ]; then
    say "Building EcoSim's Linux helpers into $bin (needs git, make, gcc and gfortran)"
    for tool in git make gcc gfortran; do
        command -v "$tool" >/dev/null || fail "$tool not found. On Ubuntu/WSL: sudo apt install -y build-essential gfortran git   then run this again."
    done
    bash tools/build_ecosim_linux.sh
elif [ -n "$missing" ] && [ "$platform" = "macos-x86_64" ] && [ -x tools/bin/hillclimb ]; then
    fail "This copy holds the Apple Silicon helpers, and this is an Intel Mac. Download the macos-x86_64 bundle (see DOWNLOAD.md), or build them: brew install gcc && ECOSIM_CC=gcc-15 bash tools/build_ecosim_linux.sh tools/intel"
elif [ -n "$missing" ] && [ "$platform" = "macos-x86_64" ]; then
    fail "EcoSim's Intel helpers are not in $bin. Build them once: brew install gcc && ECOSIM_CC=gcc-15 bash tools/build_ecosim_linux.sh tools/intel   (gcc-15: the gcc-NN that Homebrew installed), then run this again."
elif [ -n "$missing" ]; then
    fail "EcoSim's Apple Silicon helpers are not in $bin. This looks like the bundle for another platform: download the macos-arm64 one (see DOWNLOAD.md)."
fi
if [ "$(uname -s)" = "Darwin" ]; then
    # A bundle unpacked by double-clicking carries the "downloaded from the internet" mark, and macOS refuses
    # to run unsigned programs that have it. This clears it for the bundled helpers only.
    xattr -dr com.apple.quarantine tools 2>/dev/null || true
fi

# 4. The shared libraries the helpers were linked against (they are not inside the bundle).
say "Checking EcoSim's helpers in $bin"
if [ "$(uname -s)" = "Darwin" ]; then
    # otool comes with Apple's Command Line Tools; without them it only offers to install them.
    otool -L "$bin/fasttree" >/dev/null 2>&1 || fail "Apple's Command Line Tools are needed. Run:  xcode-select --install   then run this again."
    libs=$(for helper in $HELPERS; do otool -L "$bin/$helper" | awk 'NR>1 && $1 !~ /^\/(usr\/lib|System)\// {print $1}'; done | sort -u)
    absent=""
    for lib in $libs; do [ -e "$lib" ] || absent="$absent $lib"; done
    brew_hint="brew install gcc"; [ "$platform" = "macos-arm64" ] && brew_hint="brew install gcc libomp"
    [ -z "$absent" ] || fail "The helpers need these libraries, which are missing:$absent
Install them with Homebrew (https://brew.sh):  $brew_hint   then run this again."
else
    absent=$(for helper in $HELPERS; do ldd "$bin/$helper"; done | awk '/not found/ {print $1}' | sort -u | tr '\n' ' ')
    [ -z "$absent" ] || fail "The helpers need these libraries, which are missing: $absent
On Ubuntu/WSL: sudo apt install -y libgfortran5 libgomp1   then run this again."
fi
"$bin/fasttree" -help >/dev/null 2>&1 || fail "$bin/fasttree does not run on this machine (the helpers may have been built for a newer system). On Linux: delete tools/linux/bin and run this again, which builds them here. On a Mac: see the build command in tools/build_ecosim_linux.sh."
echo "ok: all six helpers are present and their libraries are installed"

# 5. The conda environment (5 to 15 minutes the first time). An existing one is kept as it is.
#    grep without -q: -q stops reading early, which `pipefail` could report as a failure of the pipeline.
if conda env list | awk '{print $1}' | grep -x ecotype >/dev/null; then
    say "Conda environment 'ecotype' already exists: keeping it"
elif [ "$platform" = "linux-x86_64" ]; then
    say "Creating the conda environment 'ecotype'"
    conda env create -f environment.yml
else
    # osx-64 on Apple Silicon as well: Panaroo has no native arm64 build, so the environment runs through Rosetta.
    say "Creating the conda environment 'ecotype' (CONDA_SUBDIR=osx-64)"
    if [ "$platform" = "macos-arm64" ] && ! /usr/bin/pgrep -q oahd; then
        echo "Rosetta does not seem to be installed. If the next step fails, run:"
        echo "    softwareupdate --install-rosetta --agree-to-license"
    fi
    CONDA_SUBDIR=osx-64 conda env create -f environment.yml
fi

# 6. Does the pipeline itself start, and does it find its tools?
say "Checking the pipeline"
run() { conda run -n ecotype "$@"; }
run python pipeline.py --help >/dev/null || fail "python pipeline.py --help failed in the ecotype environment."
echo "ok: pipeline.py starts"
for check in "datasets --version" "bakta --version" "java -version" "mafft --version" "panaroo --version"; do
    run $check >/dev/null 2>&1 && echo "ok: $check" || fail "'$check' failed in the ecotype environment."
done
run python -c '
import os, sys
sys.path.insert(0, "steps")
import pipeline, run_trees
helpers = os.path.join(pipeline.ECOSIM_DIR, "bin")
assert os.path.isfile(pipeline.ECOSIM_JAR), "ecosim.jar not found"
assert os.path.isdir(helpers), "no EcoSim helpers in " + helpers
print("ok: EcoSim jar      ", pipeline.ECOSIM_JAR)
print("ok: EcoSim helpers  ", helpers)
print("ok: tree builder    ", run_trees.find_fasttree_executable())
' || fail "the pipeline could not find EcoSim or a tree builder."

say "Installed. Next:"
cat <<'EOF'
    conda activate ecotype
    bakta_db download --output ~/bakta_db --type light    # one time; the full database: leave out --type light
    python ui/ui.py                                        # the desktop window
    # or: python pipeline.py --help
See README.md ("Getting started, step by step") for a first test run.
EOF
