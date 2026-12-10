#!/usr/bin/env bash
# Build paper/main.pdf: numbers and tables from results/, word count, then pdflatex + bibtex (apacite).
set -euo pipefail
cd "$(dirname "$0")"
python3 -I ../scripts/71_paper_numbers.py ..
pdflatex -interaction=nonstopmode -halt-on-error main.tex >/dev/null
bibtex main >/dev/null
# word count after bibtex: it reads the printed citations from main.bbl
python3 -I ../scripts/73_wordcount.py .. > wordcount.txt
pdflatex -interaction=nonstopmode -halt-on-error main.tex >/dev/null
pdflatex -interaction=nonstopmode -halt-on-error main.tex >/dev/null
grep -E "undefined|Overfull" main.log || true
