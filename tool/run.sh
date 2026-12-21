#!/bin/sh
set -e
# Resolve input/output to absolute paths before changing directory.
case "$1" in /*) MANIFEST="$1" ;; *) MANIFEST="$(pwd)/$1" ;; esac
case "$2" in /*) OUT="$2" ;; *) OUT="$(pwd)/$2" ;; esac
THREADS="${3:-1}"
cd "$(dirname "$0")"
if [ ! -x ./assembler ] || [ src/main.cpp -nt ./assembler ]; then
  ./build.sh
fi
exec ./assembler "$MANIFEST" "$OUT" "$THREADS"
