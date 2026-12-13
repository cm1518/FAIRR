#!/usr/bin/env bash
# Optional refresh of the checked-in AEA-style bibliography from references.bib.
# Use an installed TeX Live style or pass a local path to econ-aea.bst.
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p cache/bib
style="${1:-}"
if [[ -z "$style" ]] && command -v kpsewhich >/dev/null; then
    style="$(kpsewhich econ-aea.bst || true)"
fi
if [[ ! -r "$style" ]]; then
    echo 'Please pass the local path to econ-aea.bst from the econ-bst package.' >&2
    exit 2
fi
# Tectonic 0.15 fails to assign the numeric field order.cited. Alphabetical
# references require no citation-order sorting. Leave the installed style intact.
sed '/^ITERATE {set.order.cited}/d' "$style" >cache/bib/alphabetical.bst
printf '%s\n' '\documentclass{article}\usepackage{natbib}\usepackage{hyperref}\begin{document}\nocite{*}\bibliographystyle{cache/bib/alphabetical}\bibliography{references}\end{document}' |
  tectonic --keep-logs --keep-intermediates --outdir cache/bib --reruns 2 -
if grep -Ei 'error message|warning--' cache/bib/texput.blg; then exit 1; fi
sed -e 's|http://dx.doi.org/|https://doi.org/|g' -e 's/[[:blank:]]*$//' \
    cache/bib/texput.bbl >tables/references.tex
