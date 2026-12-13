#!/usr/bin/env bash
# Embed the graphics device's base fonts so the paper travels with its typefaces.
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p cache/fonts
export XDG_CACHE_HOME="$PWD/cache/fonts"
for title in timing gaps branches episodes reliability simulation; do
    gs -q -dBATCH -dNOPAUSE -sDEVICE=pdfwrite -dCompatibilityLevel=1.5 \
       -dPDFSETTINGS=/prepress -dEmbedAllFonts=true -dSubsetFonts=true \
       -dAutoRotatePages=/None -dOmitInfoDate=true -dOmitID=true -dOmitXMP=true \
       -sOutputFile="cache/fonts/$title.pdf" -c '<</NeverEmbed []>> setdistillerparams' \
       -f "figures/$title.pdf"
    mv "cache/fonts/$title.pdf" "figures/$title.pdf"
done
