#!/usr/bin/env bash
# Build paper/main.pdf: numbers and tables from results/, then pdflatex + bibtex.
set -euo pipefail
cd "$(dirname "$0")"
python3 -I ../scripts/71_paper_numbers.py ..
pdflatex -interaction=nonstopmode -halt-on-error main.tex >/dev/null
bibtex main >/dev/null
pdflatex -interaction=nonstopmode -halt-on-error main.tex >/dev/null
pdflatex -interaction=nonstopmode -halt-on-error main.tex >/dev/null
grep -E "undefined|Overfull" main.log || true
