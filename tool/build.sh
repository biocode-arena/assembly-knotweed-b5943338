#!/bin/sh
set -e
cd "$(dirname "$0")"
CXX="${CXX:-g++}"
if ! command -v "$CXX" >/dev/null 2>&1; then
  CXX=/opt/nbb-agent-env/bin/g++
fi
"$CXX" -O3 -std=c++17 -pthread -o assembler src/main.cpp
