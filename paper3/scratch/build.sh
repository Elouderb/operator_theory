#!/bin/bash
TL=$(ls -d ~/.TinyTeX/bin/*/); export PATH="$TL:$PATH"
cd /home/ethos/Math/operator_theory/paper3
D=${1:-build}
mkdir -p "$D"
pdflatex -interaction=nonstopmode -halt-on-error -output-directory="$D" main.tex >/dev/null 2>&1
pdflatex -interaction=nonstopmode -halt-on-error -output-directory="$D" main.tex >/dev/null 2>&1
(cd "$D" && BIBINPUTS=..: bibtex main >/dev/null 2>&1)
pdflatex -interaction=nonstopmode -halt-on-error -output-directory="$D" main.tex >/dev/null 2>&1
pdflatex -interaction=nonstopmode -halt-on-error -output-directory="$D" main.tex > /dev/null 2>&1
echo "pages:     $(grep -o '([0-9]* pages' "$D/main.log" | tail -1 | tr -dc 0-9)"
echo "errors:    $(grep -c '^!' "$D/main.log")"
echo "undef:     $(grep -c 'undefined' "$D/main.log")"
echo "overfull:  $(grep -c 'Overfull' "$D/main.log")"
echo "underfull: $(grep -c 'Underfull' "$D/main.log")"
grep -n 'Overfull\|Underfull\|^!\|Warning' "$D/main.log" | grep -v 'Font Warning\|hyperref Warning\|Package microtype' | head -20
