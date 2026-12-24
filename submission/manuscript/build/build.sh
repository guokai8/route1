#!/bin/sh
# Rebuild Nature Methods review PDF (with embedded vector Figures 1-5 & ED Figs 1-5) and DOCX
set -e
cd "$(dirname "$0")"
../../../.venv/bin/python -I -B build_nm.py
