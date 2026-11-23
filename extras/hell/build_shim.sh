#!/usr/bin/env bash
#######################################################################
# build_shim.sh -- build libhellx_shim.so against an external HELLx.
#
# Usage:  HELLX_DIR=/path/to/HELLx bash build_shim.sh
#
# HELLX_DIR must contain the HELLx source tree (include/hell-x.hh and
# src/*.cc), which is compiled here with -fPIC.  The data tables are
# expected in $HELLX_DIR/data (pass that path to yadism.hell.configure
# at runtime).
#######################################################################
set -eu
HELLX_DIR="${HELLX_DIR:?set HELLX_DIR to the HELLx installation}"
HERE="$(cd "$(dirname "$0")" && pwd)"
CXX="${CXX:-g++}"
$CXX -O2 -fPIC -shared -std=c++11 -w \
  "$HERE/hellx_shim.cc" \
  "$HELLX_DIR/src/hell-x.cc" \
  "$HELLX_DIR/src/expansionSFs.cc" \
  "$HELLX_DIR/src/math/special_functions.cc" \
  -I"$HELLX_DIR/include" \
  -o "$HERE/libhellx_shim.so"
echo "built $HERE/libhellx_shim.so"
