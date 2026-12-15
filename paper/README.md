# Paper 1: A Lambert-$W$ deformation of the hyperoperation ladder: characterization by degeneracy preservation and strips from rank $0$ to pentation

## Building (TeXworks)

Open `main.tex` in TeXworks, choose the **pdfLaTeX+MakeIndex+BibTeX** typesetting command
(or run `pdflatex`, `bibtex`, `pdflatex`, `pdflatex` by hand). The first line of `main.tex`
(`% !TEX program = pdflatex`) selects the engine automatically.

Requirements: a standard TeX Live / MiKTeX with `amsart`, `amsmath`, `amssymb`, `amsthm`,
`mathtools`, `graphicx`, `booktabs`, `enumitem`, `xcolor`, `hyperref`, `url`, `microtype`,
`caption`, `float`, and the `cm-super` fonts (needed by `microtype` with T1 encoding; if your
distribution lacks them, comment out `\usepackage{microtype}` in `main.tex`).

Command line (from this directory):

```bash
pdflatex main && bibtex main && pdflatex main && pdflatex main
```

## Layout

| Path | Content |
|---|---|
| `main.tex` | preamble, macros, theorem environments, section inputs |
| `sections/*.tex` | one file per section (abstract, intro, prelim, characterization, strip01, strip34, strip45, comparison, formal, open, appendix-readingc) |
| `refs.bib` | bibliography (keys fixed in `NOTATION.md`) |
| `figures/make_figures.py` | regenerates `figures/*.pdf` (`../.venv/bin/python figures/make_figures.py`) |
| `NOTATION.md` | style guide, macro list, label registry, citation keys — the contract every section follows |
| `build/` | scratch output of local test builds (git-ignore) |

## Provenance

Every theorem in the paper is either certified in `../lean/` (see `lean/STATUS.md`) or proved
in `../theorems/*.md` after independent adversarial referee rounds. The paper contains no
mathematics that is not in those files.
