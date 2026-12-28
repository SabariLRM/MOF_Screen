#!/bin/sh
# The PyPI wheel of PySCF 2.15.0 leaves out SMD's cavity-dispersion term. These are its three
# source files from the v2.15.0 tag, built with the flags of their CMakeLists.txt.
set -e
cd "$(dirname "$0")"; dest=../../.venv/lib/python3.12/site-packages/pyscf/lib
gfortran -O2 -std=legacy -fPIC -shared mnsol_mem.F mnsol.F mnsol_interface.f90 -o "$dest/libsolvent.dylib"
