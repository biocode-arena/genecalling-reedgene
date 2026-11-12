#!/bin/sh
# Usage: run.sh <genome.fna> <out.gff3> <threads>
set -e
DIR="$(cd "$(dirname "$0")" && pwd)"
if [ ! -x "$DIR/gfind" ]; then
  sh "$DIR/build.sh"
fi
exec "$DIR/gfind" "$1" "$2" "${3:-1}"
