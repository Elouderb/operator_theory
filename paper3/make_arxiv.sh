#!/usr/bin/env bash
# Build an arXiv-ready source bundle for the paper.
#
# arXiv runs pdflatex but NOT bibtex, so the bundle must contain the pre-built
# main.bbl. This script: (1) does a full local build to produce main.bbl,
# (2) copies exactly the files arXiv needs into arxiv/, (3) test-compiles the
# bundle in isolation (no bibtex), (4) tars it.
#
# Usage: ./make_arxiv.sh          (from the paper3/ directory)
set -euo pipefail
cd "$(dirname "$0")"

TL="${TL:-$(ls -d "$HOME"/.TinyTeX/bin/*/ 2>/dev/null | head -1)}"
PDFLATEX="${PDFLATEX:-${TL}pdflatex}"
BIBTEX="${BIBTEX:-${TL}bibtex}"

echo "== full local build (to produce main.bbl)"
rm -rf build && mkdir -p build
"$PDFLATEX" -interaction=nonstopmode -output-directory=build main.tex >/dev/null
( cd build && BIBINPUTS=.. "$BIBTEX" main >/dev/null )
"$PDFLATEX" -interaction=nonstopmode -output-directory=build main.tex >/dev/null
"$PDFLATEX" -interaction=nonstopmode -output-directory=build main.tex >/dev/null

echo "== assembling arxiv/"
rm -rf arxiv && mkdir -p arxiv/sections arxiv/figures
cp main.tex arxiv/
cp sections/*.tex arxiv/sections/
# paper 3 ships exactly one figure, figures/locus.pdf (see NOTATION.md); fail loudly if it
# is missing, since \includegraphics would then error inside the isolated test compile.
cp figures/locus.pdf arxiv/figures/
cp build/main.bbl arxiv/
# arXiv ignores refs.bib but including it is harmless and helps readers.
cp refs.bib arxiv/
# Tell arXiv's AutoTeX which engine to use.
printf '%s\n' 'pdflatex' > arxiv/00README.txt.engine 2>/dev/null || true
cat > arxiv/00README.txt <<'EOF'
Compile with pdflatex (main.tex). main.bbl is included; bibtex is not required.
EOF

echo "== test-compiling the bundle in isolation (no bibtex)"
tmp="$(mktemp -d)"
cp -r arxiv/. "$tmp"/
( cd "$tmp" && "$PDFLATEX" -interaction=nonstopmode main.tex >/dev/null && "$PDFLATEX" -interaction=nonstopmode main.tex > main.log2 2>&1 )
errs=$(grep -c '^!' "$tmp/main.log2" || true)
undef=$(grep -c 'undefined' "$tmp/main.log2" || true)
pages=$(grep -o 'Output written on main.pdf ([0-9]* pages' "$tmp/main.log2" | grep -o '[0-9]* pages' || echo '? pages')
rm -rf "$tmp"
echo "   errors=$errs undefined=$undef $pages"
if [ "$errs" != "0" ] || [ "$undef" != "0" ]; then
  echo "!! bundle does not build cleanly; fix before uploading" >&2
  exit 1
fi

echo "== copying the built PDF to main.pdf"
cp build/main.pdf main.pdf

echo "== creating arxiv-bundle.tar.gz"
tar -czf arxiv-bundle.tar.gz -C arxiv .
ls -la arxiv-bundle.tar.gz
echo "Done. Upload arxiv-bundle.tar.gz to arXiv (submission type: article, engine: pdflatex)."
