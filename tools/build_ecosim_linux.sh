#!/bin/bash
# Build EcoSim's native helpers for Linux into <outdir>/bin (default: tools/linux).
# Source: EcoSim 2.2.0 (https://github.com/sandain/ecosim, tag v.2.2.0, commit be99d02) with the lab's patch
# tools/ecosim_lab.patch applied, the same source tools/ecosim.jar and the macOS helpers in tools/bin are built
# from (`ant` builds the jar). Needs git, make, gcc, gfortran. Used by the Modal image (modal_app.py).
# Intel Mac: Apple clang lacks OpenMP, so use Homebrew GCC: ECOSIM_CC=gcc-15 bash tools/build_ecosim_linux.sh tools/intel
set -e
here=$(cd "$(dirname "$0")" && pwd)
out="${1:-$here/linux}/bin"
src=$(mktemp -d)
git clone -q https://github.com/sandain/ecosim.git "$src"
git -C "$src" checkout -q be99d02cb85cb0d988411f8250c5719f539443a3
git -C "$src" apply "$here/ecosim_lab.patch"
# On a Mac the linker needs the SDK's path to find the system libraries.
if [ "$(uname -s)" = Darwin ] && [ -z "$SDKROOT" ]; then export SDKROOT=$(xcrun --show-sdk-path); fi
# FC must be explicit: make's built-in FC=f77 overrides the Makefile's "FC ?= gfortran".
make -C "$src" FC=gfortran CC="${ECOSIM_CC:-gcc}" build/c/fasttree \
    build/fortran/hillclimb build/fortran/npopCI build/fortran/omegaCI \
    build/fortran/sigmaCI build/fortran/demarcation
mkdir -p "$out"
cp "$src"/build/c/fasttree "$src"/build/fortran/{hillclimb,npopCI,omegaCI,sigmaCI,demarcation} "$out"/
rm -rf "$src"
echo "✓ Built EcoSim helpers into $out"
