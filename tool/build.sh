#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=./siltweaver.build.$$
trap 'rm -f "$tmp"' 0
g++ -std=c++17 -O3 -march=native -fopenmp -pthread -DNDEBUG search.cpp -o "$tmp"
mv -f "$tmp" siltweaver
