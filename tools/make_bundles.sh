#!/usr/bin/env bash
# Build one ready-to-run download per platform into dist/:
#     ecotype-pipeline-<version>-macos-arm64.tar.gz     code + tools/bin        (Apple Silicon helpers)
#     ecotype-pipeline-<version>-macos-x86_64.tar.gz    code + tools/intel/bin  (Intel Mac helpers)
#     ecotype-pipeline-<version>-linux-x86_64.tar.gz    code + tools/linux/bin  (Linux helpers; also for WSL)
# Each holds the git-tracked files (so run folders and other untracked data stay out), only that platform's
# EcoSim helpers, in the folder pipeline.py looks in on that platform, and an INSTALL.txt.
#
#     bash tools/make_bundles.sh                 # version = `git describe` (a tag, or the commit)
#     VERSION=v1.2.0 bash tools/make_bundles.sh
#
# Helpers come from: tools/bin (tracked), tools/intel/bin and tools/linux/bin (built by
# tools/build_ecosim_linux.sh, not tracked). When tools/linux/bin is absent and Docker is running, the Linux
# helpers are built in a container. A bundle whose helpers are not available is still made: its INSTALL.txt
# then says so, and install.sh builds them on the user's machine. REQUIRE_HELPERS=1 makes that an error
# instead (the release workflow sets it).
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
HELPERS="demarcation fasttree hillclimb npopCI omegaCI sigmaCI"
VERSION="${VERSION:-$(git describe --tags --always --dirty)}"
DIST="$ROOT/dist"
WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
mkdir -p "$DIST"

# The tracked files as they are in the working tree, plus the installer files while they are still untracked.
# Left out: .fast/ and .github/ (development only).
git ls-files -z | while IFS= read -r -d '' path; do
    case "$path" in .fast/*|.github/*) continue ;; esac
    [ -f "$path" ] || continue
    mkdir -p "$WORK/base/$(dirname "$path")"
    cp -p "$path" "$WORK/base/$path"
done
for extra in install.sh DOWNLOAD.md tools/make_bundles.sh; do
    [ -f "$extra" ] && cp -p "$extra" "$WORK/base/$extra"
done
chmod +x "$WORK/base/install.sh"

# Untracked Python files are NOT in the bundles (untracked folders hold run data, so nothing untracked is taken
# on trust). When a tracked file imports one of them, the bundle cannot start: commit (or `git add`) them first.
untracked="$(git ls-files --others --exclude-standard -- '*.py')"
if [ -n "$untracked" ]; then
    {
        echo "WARNING: these untracked Python files are left out of the bundles. If the pipeline imports any of"
        echo "them, the bundles will not run (install.sh's last check then fails). Run 'git add' on them and rebuild:"
        echo "$untracked" | sed 's/^/    /'
    } >&2
    [ "${REQUIRE_HELPERS:-0}" = 1 ] && { echo "ERROR: untracked Python files and REQUIRE_HELPERS=1" >&2; exit 1; }
fi

# has_helpers <dir> <pattern>: all six helpers are in <dir> and `file` describes each as <pattern>.
has_helpers() {
    for helper in $HELPERS; do
        [ -f "$1/$helper" ] && file "$1/$helper" | grep -Eq "$2" || return 1
    done
}

# install_txt <platform> <prebuilt: yes|no>
install_txt() {
    echo "Ecotype Discovery Pipeline $VERSION for $1"
    echo
    case "$1" in
    macos-arm64) cat <<'EOF'
For Macs with Apple Silicon (M1 or later). EcoSim's helpers for this platform are included (tools/bin).

Before you start, install:
  - Miniforge (conda):  https://github.com/conda-forge/miniforge
  - Homebrew (https://brew.sh), then the libraries the helpers use:   brew install gcc libomp

Then, in Terminal, from inside this folder:

    bash install.sh
EOF
    ;;
    macos-x86_64)
        echo "For Macs with an Intel processor."
        if [ "$2" = yes ]; then
            echo "EcoSim's helpers for this platform are included (tools/intel/bin)."
            build=""
        else
            echo "EcoSim's Intel helpers are NOT included in this build: the commands below build them (about a minute)."
            build=$'\n    ECOSIM_CC=gcc-15 bash tools/build_ecosim_linux.sh tools/intel   # gcc-15: the gcc-NN Homebrew installed'
        fi
        cat <<EOF

Before you start, install:
  - Miniforge (conda):  https://github.com/conda-forge/miniforge
  - Homebrew (https://brew.sh), then the libraries the helpers use:   brew install gcc

Then, in Terminal, from inside this folder:
$build
    bash install.sh
EOF
    ;;
    linux-x86_64)
        echo "For Linux on x86_64, and for Windows through WSL 2 (Ubuntu)."
        if [ "$2" = yes ]; then
            echo "EcoSim's helpers for this platform are included (tools/linux/bin)."
            apt="sudo apt install -y libgfortran5 libgomp1"
        else
            echo "EcoSim's Linux helpers are NOT included in this build: install.sh builds them into tools/linux/bin"
            echo "with tools/build_ecosim_linux.sh (about a minute; it needs git, make, gcc and gfortran)."
            apt="sudo apt install -y build-essential gfortran git"
        fi
        cat <<EOF

Before you start, install:
  - Miniforge (conda):  https://github.com/conda-forge/miniforge
  - system packages (Ubuntu/Debian):   $apt

Then, from inside this folder:

    bash install.sh

On Windows: first install WSL (PowerShell as Administrator: wsl --install), open Ubuntu, and unpack and run
everything inside your Linux home (~), not under /mnt/c. See "On Windows (WSL)" in README.md.
EOF
    ;;
    esac
    cat <<'EOF'

install.sh creates the "ecotype" conda environment (5 to 15 minutes), checks EcoSim's helpers and confirms the
pipeline starts. It is safe to run again. Afterwards:

    conda activate ecotype
    bakta_db download --output ~/bakta_db --type light    # one time
    python ui/ui.py                                        # or: python pipeline.py --help

Full instructions: README.md, "Getting started, step by step".
EOF
}

# bundle <platform> <helpers source dir, or ""> <helpers dir inside the bundle>
bundle() {
    name="ecotype-pipeline-$VERSION-$1"
    stage="$WORK/$name"
    cp -Rp "$WORK/base" "$stage"
    rm -rf "$stage/tools/bin"
    if [ -n "$2" ]; then
        mkdir -p "$stage/$3"
        for helper in $HELPERS; do cp -p "$2/$helper" "$stage/$3/$helper"; done
        chmod +x "$stage/$3"/*
        install_txt "$1" yes > "$stage/INSTALL.txt"
        note="helpers included in $3"
    elif [ "${REQUIRE_HELPERS:-0}" = 1 ]; then
        echo "ERROR: no helpers for $1 and REQUIRE_HELPERS=1" >&2; exit 1
    else
        install_txt "$1" no > "$stage/INSTALL.txt"
        note="NO prebuilt helpers: INSTALL.txt has the build step"
    fi
    # --no-xattrs / COPYFILE_DISABLE: keep macOS metadata out, so GNU tar on Linux unpacks without warnings.
    COPYFILE_DISABLE=1 tar --no-xattrs -czf "$DIST/$name.tar.gz" -C "$WORK" "$name"
    rm -rf "$stage"
    echo "dist/$name.tar.gz  ($note)"
}

arm=""; intel=""; linux=""
has_helpers tools/bin "Mach-O.*arm64" && arm=tools/bin
has_helpers tools/intel/bin "Mach-O.*x86_64" && intel=tools/intel/bin
if has_helpers tools/linux/bin "ELF.*x86-64"; then
    linux=tools/linux/bin
elif command -v docker >/dev/null && docker info >/dev/null 2>&1; then
    echo "Building the Linux helpers in Docker (ubuntu:22.04, linux/amd64)..."
    mkdir -p "$WORK/linux"
    if docker run --rm --platform linux/amd64 -v "$ROOT/tools:/src:ro" -v "$WORK/linux:/out" ubuntu:22.04 bash -c \
        "apt-get update -qq && apt-get install -y -qq git make gcc gfortran ca-certificates >/dev/null && bash /src/build_ecosim_linux.sh /out" \
        && has_helpers "$WORK/linux/bin" "ELF.*x86-64"; then
        linux="$WORK/linux/bin"
    else
        echo "Docker build failed: the Linux bundle will build its helpers at install time." >&2
    fi
fi

bundle macos-arm64  "$arm"   tools/bin
bundle macos-x86_64 "$intel" tools/intel/bin
bundle linux-x86_64 "$linux" tools/linux/bin
