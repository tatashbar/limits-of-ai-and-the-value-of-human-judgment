#!/usr/bin/env bash
# Draw Figures 2 to 5 (TikZ sources h_regions.tex, h_fee.tex, h_curves.tex, h_priors.tex) as cropped PDF files in a
# new folder. Usage: bash make_tikz_figures.sh [output folder]   (pdflatex with TikZ on the PATH, or set PDFLATEX)
set -euo pipefail
cd "$(dirname "$0")"
src=$(pwd)
if (( $# == 0 )); then out=$(mktemp -d); else mkdir -p -- "$1"; out=$(cd "$1" && pwd); fi
for pair in 2:regions 3:fee 4:curves 5:priors; do
  n=${pair%%:*}; name=${pair#*:}
  cp "$src/h_$name.tex" "$out/"
  printf '%s\n' '\documentclass{article}' '\usepackage{tikz}' '\pdfinfoomitdate=1 \pdftrailerid{} \pdfsuppressptexinfo=-1' \
    '\begin{document}' "\\setbox0\\hbox{\\input{h_$name.tex}}" '\pdfpagewidth=\dimexpr\wd0+4pt\relax' \
    '\pdfpageheight=\dimexpr\ht0+\dp0+4pt\relax' '\pdfhorigin=2pt \pdfvorigin=2pt' '\shipout\box0' '\end{document}' \
    > "$out/h_fig${n}_$name.tex"
  (cd "$out" && "${PDFLATEX:-pdflatex}" -no-shell-escape -halt-on-error -interaction=nonstopmode "h_fig${n}_$name.tex" > /dev/null)
done
printf 'Figures 2 to 5 drawn in %s\n' "$out"
