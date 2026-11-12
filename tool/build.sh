#!/bin/sh
# Compile the gene caller into this directory (run once by the benchmark).
set -e
DIR="$(cd "$(dirname "$0")" && pwd)"
g++ -O2 -std=c++17 -static -o "$DIR/gfind" "$DIR/src/gfind.cpp"
