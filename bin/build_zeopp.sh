#!/bin/sh
# Builds the optimised Zeo++ that `bin/run.py screen` uses. The Makefile of the release compiles without optimisation, which makes
# it 7 to 9 times slower; the source is not changed, and the output of both builds was compared character by character.
#   bin/build_zeopp.sh /path/to/zeo++-0.3.tar.gz        the archive comes from http://www.zeoplusplus.org/
set -e
want=a3db73ad8a1a9ded6899d86fce5297b7c62e4ed88c8fa6a3e887b71daba9faac
[ "$(shasum -a 256 "$1" | cut -d' ' -f1)" = $want ] || { echo "not the archive this was tested with"; exit 1; }
here=$(cd "$(dirname "$0")/.." && pwd); d=$(mktemp -d); tar xzf "$1" -C "$d"; cd "$d/zeo++-0.3"
(cd voro++/src && make -j4 CXX=g++ CFLAGS="-std=c++11 -O3" libvoro++.a)
make -j4 CC=g++ CFLAGS="-O2 -w -Werror=return-type" network
cp network "$here/opt/zeo++-0.3/network-O2"; echo "built $here/opt/zeo++-0.3/network-O2"
