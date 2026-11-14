#!/usr/bin/env bash
# Install lostruct from GitHub at a pinned commit into a private R library.
# Usage: structure_localpca_install.sh COMMIT LIBDIR MARKER
set -euo pipefail
commit="$1"; lib="$2"; marker="$3"
mkdir -p "$lib"
tmp="$(mktemp -d "${lib%/}.download.XXXXXX")"
trap 'rm -r "$tmp"' EXIT
curl -fsSL "https://codeload.github.com/petrelharp/local_pca/tar.gz/${commit}" -o "$tmp/src.tar.gz"
tar -xzf "$tmp/src.tar.gz" -C "$tmp" "local_pca-${commit}/lostruct"
R CMD INSTALL --no-build-vignettes -l "$lib" "$tmp/local_pca-${commit}/lostruct"
Rscript -e "library(lostruct, lib.loc='${lib}'); cat('lostruct', as.character(packageVersion('lostruct', lib.loc='${lib}')), '\n')"
printf 'lostruct\t%s\n' "$commit" > "$marker"
