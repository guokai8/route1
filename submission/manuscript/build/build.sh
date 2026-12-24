#!/bin/sh
# Rebuild submission/manuscript/build/manuscript.pdf from ../manuscript.md
set -e
cd "$(dirname "$0")"
awk '/^## Abstract/{f=1} f' ../manuscript.md | pandoc -f markdown -t latex \
  --template=tpl_final.tex --shift-heading-level-by=-1 -o manuscript.tex
tectonic manuscript.tex
