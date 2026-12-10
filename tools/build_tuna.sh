#!/usr/bin/env bash
# Build Tuna (Levallois, Patro, Peterlongo and Pibiri, bioRxiv 2026; https://github.com/vicLeva/tuna, GPL-3.0) with
# every k of the kplexity ladder compiled in, for `kplex run --tool tuna`.
#
# Tuna fixes k at compile time: the stock build (and the Bioconda package tuna-kmer) counts only odd k from 11 to 63
# and k = 127. This script adds one dispatch entry per k from KMIN to KMAX (default 5 to 151), each with Tuna's own
# default minimizer length auto_m(k), behind a compile flag (TUNA_KPLEX_LADDER); nothing else in Tuna changes. The k
# values of the stock build keep their own entries, so the binary also counts them exactly as stock Tuna does.
#
# Usage: bash tools/build_tuna.sh [DEST] [KMIN] [KMAX]     (DEST default ./tuna-kplex; binary DEST/tuna)
# then:  export TUNA_BIN=DEST/tuna   or put DEST on PATH;   kplex run genome.fa --tool tuna
# Needs git, CMake >= 3.17 and a C++20 compiler (GCC >= 9.1 or Clang >= 9). One translation unit carries all 147
# instantiations: allow ~15 min and a few GB of compiler memory.
set -euo pipefail
DEST=$(mkdir -p "${1:-tuna-kplex}" && cd "${1:-tuna-kplex}" && pwd)
KMIN=${2:-5}; KMAX=${3:-151}
TUNA_REPO=https://github.com/vicLeva/tuna.git
TUNA_COMMIT=${TUNA_COMMIT:-a85432e}          # tuna 1.5.2, the version tested with kplexity
SRC=$DEST/src
[ -d "$SRC/.git" ] || git clone -q "$TUNA_REPO" "$SRC"
git -C "$SRC" checkout -q "$TUNA_COMMIT"
git -C "$SRC" checkout -q -- src/pipeline.hpp            # start from the original file on a rebuild
P=$SRC/src/pipeline.hpp
grep -q '^#define TDG(K, L)' "$P" || { echo "build_tuna.sh: dispatch macro not found in $P (Tuna changed?)" >&2; exit 1; }
{
  echo '#if defined(TUNA_KPLEX_LADDER)   // added by kplexity tools/build_tuna.sh: every k of the ladder, m = auto_m(k)'
  for k in $(seq "$KMIN" "$KMAX"); do echo "    TDG($k, auto_m($k));"; done
  echo '#endif'
} > "$DEST/ladder.inc"
awk -v inc="$DEST/ladder.inc" '{print} /^#define TDG\(K, L\)/ {while ((getline l < inc) > 0) print l}' "$P" > "$P.new"
mv "$P.new" "$P"
mkdir -p "$SRC/build"
cmake -S "$SRC" -B "$SRC/build" -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS="-DTUNA_KPLEX_LADDER" > "$DEST/cmake.log"
cmake --build "$SRC/build" -j "${JOBS:-4}" > "$DEST/build.log" 2>&1 || { tail -20 "$DEST/build.log" >&2; exit 1; }
cp "$SRC/build/tuna" "$DEST/tuna"
echo "built $DEST/tuna (k = $KMIN-$KMAX); export TUNA_BIN=$DEST/tuna"
