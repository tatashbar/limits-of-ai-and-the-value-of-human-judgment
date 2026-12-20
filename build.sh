#!/usr/bin/env bash
# Typeset the paper from its single source file in a new folder, without changing the distributed PDF.
# Usage: bash build.sh [output folder]   (pdflatex on the PATH, or set PDFLATEX)
set -euo pipefail
cd "$(dirname "$0")"
main=limits_of_ai_and_the_value_of_human_judgment
if (( $# == 0 )); then out=$(mktemp -d); else mkdir -p -- "$1"; out=$(cd "$1" && pwd); fi
cp "paper/$main.tex" paper/h_fig*.pdf "$out/"
cd "$out"
for pass in 1 2 3; do
    if ! "${PDFLATEX:-pdflatex}" -no-shell-escape -halt-on-error -interaction=nonstopmode "$main.tex" >"pass-$pass.log"; then
        tail -40 "pass-$pass.log"; exit 1
    fi
done
if grep -E 'undefined references|undefined citations|multiply defined|Overfull' "$main.log"; then
    printf 'Check the TeX log in %s\n' "$out" >&2; exit 1
fi
printf 'PDF built in %s/%s.pdf\n' "$out" "$main"
