Figures for paper 3 are built by `make_figures.py` in this directory (matplotlib, run with
`../../.venv/bin/python`) and committed as `*.pdf`; `main.tex` sets `\graphicspath{{figures/}}`
and `make_arxiv.sh` copies `figures/*.pdf` into the arXiv bundle. The directory is currently
empty: no figure is required by the skeleton. If Phase 2 adds one, register its label in
`../NOTATION.md` (`fig:` registry) before using it.
