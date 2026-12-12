#!/usr/bin/env python3
"""Count the words of the main text and of the Summary from the LaTeX source.

Usage: python3 -I scripts/73_wordcount.py [REPO_ROOT]

Main text = prose of Introduction, Materials and methods, Results and Discussion
(paper/sections/introduction.tex, methods.tex, results.tex, discussion.tex).
Excluded: floats (table, figure), display equations, comments, the title page,
the Summary, declarations, references and the supplement.

Rules:
  - each number macro of paper/numbers.tex counts as one word;
  - inline math ($...$) counts as one word;
  - \\ref and \\eqref count as one word ("Table 1" is two words);
  - citations count as printed in author-date form, from the labels in
    paper/main.bbl and the et-al. keys in paper/shortcites.tex:
    "(Wang et al., 2017)" = 4 words, "(Davison & Hinkley, 1988)" = 4 words
    ("&" counts as a word), "Wang et al. (2017)" = 4 words, and a group
    "(A, 1999; B, 2006)" = 4 words; an optional prefix or suffix ("e.g.,")
    counts as printed;
  - text arguments of formatting and heading commands are kept (headings count);
  - all other commands are removed;
  - a word is a whitespace-separated token with at least one letter or digit.
Also writes paper/wordcount.tex with \\wcMain and \\wcSummary for the title page.
"""
import os
import re
import sys

ROOT = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), ".."))
PAPER = os.path.join(ROOT, "paper")
SECTIONS = [("Introduction", "introduction.tex"), ("Materials and methods", "methods.tex"),
            ("Results", "results.tex"), ("Discussion", "discussion.tex")]

with open(os.path.join(PAPER, "numbers.tex")) as fh:
    NUM_MACROS = set(re.findall(r"\\newcommand\{\\([A-Za-z]+)\}", fh.read()))

def _cite_words():
    """Printed words of the author-date label of each cite key."""
    words = {}
    try:
        with open(os.path.join(PAPER, "main.bbl")) as fh:
            bbl = fh.read()
        with open(os.path.join(PAPER, "shortcites.tex")) as fh:
            short = set(re.findall(r"[A-Za-z0-9_:-]+", re.sub(r"%.*", "", fh.read()).split("shortcites", 1)[1]))
    except (OSError, IndexError):
        return words
    for m in re.finditer(r"\\bibitem \[\\protect \\citeauthoryear \{(.*?)\}\{(.*?)\}\{%\s*\{\\protect \\APACyear \{([^}]*)\}\}%\s*\}\]\{%\s*([^}]+)\}", bbl, re.S):
        full, abbr, _year, key = m.group(1), m.group(2), m.group(3), m.group(4).strip()
        label = abbr if key in short else full
        label = re.sub(r"\\BBA\s*\{\}", " & ", label)
        label = re.sub(r"\\BOthers\s*\{\.\}", " et al.", label)
        label = re.sub(r"\\[\"'`^~=.]\s*\{?([A-Za-z])\}?", r"\1", label)   # accents
        label = re.sub(r"\\[A-Za-z]+\s*(\{\})?|\\.|[%{}]", " ", label)
        words[key] = len(label.split()) + 1                      # plus the year
    return words


CITE_WORDS = _cite_words()


def cite_repl(m):
    opts = re.findall(r"\[([^\]]*)\]", m.group(2) or "")
    keys = [k.strip() for k in m.group(3).split(",") if k.strip()]
    n = sum(CITE_WORDS.get(k, 3) for k in keys)
    n += sum(len(o.replace("~", " ").split()) for o in opts)
    return " " + " ".join(["CITE"] * n) + " "


KEEP_ARG = r"textit|textbf|emph|texttt|textrm|textsc|mathrm|section\*?|subsection\*?|subsubsection\*?|paragraph\*?|url|mbox|textsuperscript|textsubscript"


def strip(tex):
    tex = re.sub(r"(?<!\\)%.*", "", tex)                                   # comments
    for env in ("table", "table\\*", "figure", "figure\\*", "equation", "equation\\*", "align", "align\\*", "longtable"):
        tex = re.sub(r"\\begin\{%s\}.*?\\end\{%s\}" % (env, env), " ", tex, flags=re.S)
    tex = re.sub(r"\\\[.*?\\\]", " ", tex, flags=re.S)                     # display math
    tex = re.sub(r"\$[^$]+\$", " MATH ", tex)                              # inline math = one word
    tex = re.sub(r"\\(cite[a-z]*)\*?((?:\[[^\]]*\])*)\{([^}]*)\}", cite_repl, tex)
    tex = re.sub(r"\\(eq)?ref\{[^}]*\}", " 1 ", tex)
    tex = re.sub(r"\\label\{[^}]*\}", " ", tex)

    def macro(m):
        return " NUM " if m.group(1) in NUM_MACROS else " \\%s " % m.group(1)
    tex = re.sub(r"\\([A-Za-z]+)\{\}", macro, tex)                         # \nFoo{}
    tex = re.sub(r"\\([A-Za-z]+)(?![A-Za-z{])", macro, tex)                 # \nFoo
    for _ in range(3):
        tex = re.sub(r"\\(?:%s)\{([^{}]*)\}" % KEEP_ARG, r" \1 ", tex)
    tex = re.sub(r"\\begin\{[^}]*\}|\\end\{[^}]*\}", " ", tex)
    tex = re.sub(r"\\[A-Za-z]+\*?", " ", tex)                               # other commands
    tex = re.sub(r"\\.", " ", tex)                                          # \, \% etc.
    tex = tex.replace("~", " ").replace("{", " ").replace("}", " ")
    return tex


def count(tex):
    return sum(1 for t in strip(tex).split() if re.search(r"[A-Za-z0-9]", t))


def main():
    rows = []
    for name, fn in SECTIONS:
        with open(os.path.join(PAPER, "sections", fn)) as fh:
            rows.append((name, count(fh.read())))
    total = sum(n for _, n in rows)
    with open(os.path.join(PAPER, "sections", "abstract.tex")) as fh:
        summ = fh.read()
    summ = re.sub(r"\\section\*?\{[^}]*\}", " ", summ)
    summ = re.sub(r"\\noindent\s*\\textbf\{Keywords?[^}]*\}.*", " ", summ, flags=re.S)
    nsum = count(summ)
    print("Word count of the main text (prose with headings and in-text citations as printed; without floats, equations, Summary, declarations, reference list and supplement)")
    for name, n in rows:
        print(f"{name}\t{n}")
    print(f"Main text total\t{total}")
    print(f"Summary\t{nsum}")
    with open(os.path.join(PAPER, "wordcount.tex"), "w") as fh:
        fh.write("%% Written by scripts/73_wordcount.py\n")
        fh.write("\\newcommand{\\wcMain}{%s}\n\\newcommand{\\wcSummary}{%d}\n" % (f"{total:,}".replace(",", "{,}"), nsum))


if __name__ == "__main__":
    main()
