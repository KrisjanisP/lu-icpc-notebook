#!/bin/sh
set -eu
cd "$(dirname "$0")"

# Finish all three exports before replacing any existing print file.
build=$(mktemp -d ./.print-build.XXXXXX)
trap 'rm -rf "$build"' EXIT
trap 'exit 1' HUP INT TERM
typst compile notebook.typ "$build/notebook.pdf"
second=$(typst eval --in notebook.typ 'locate(<structures>).page()')
typst compile --input print-part=I --pages "1-$((second - 1))" notebook.typ "$build/notebook-part-1.pdf"
typst compile --input print-part=II --pages "$second-" notebook.typ "$build/notebook-part-2.pdf"
mv "$build"/*.pdf .
