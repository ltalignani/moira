#!/usr/bin/env bash
# Render Moira's metro map from its description, in light and dark, as SVG and PNG,
# and record the description's sha256 (tests/test_metro_map.py checks the renders
# are current). nf-metro from the environment in nf-metro.yaml, or NF_METRO.
#   conda env create -f docs/images/nf-metro.yaml && conda activate moira-nf-metro
#   docs/images/render_metro_map.sh
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
NF_METRO="${NF_METRO:-nf-metro}"
command -v "$NF_METRO" >/dev/null || { echo "ERROR: nf-metro not found (see nf-metro.yaml)" >&2; exit 1; }
for mode in light dark; do
    "$NF_METRO" render moira_metro_map.mmd --mode "$mode" \
        -o "moira_metro_map_${mode}.svg" -o "moira_metro_map_${mode}.png"
done
if command -v sha256sum >/dev/null; then sha256sum moira_metro_map.mmd > moira_metro_map.mmd.sha256
else shasum -a 256 moira_metro_map.mmd > moira_metro_map.mmd.sha256; fi
echo "Rendered: moira_metro_map_{light,dark}.{svg,png}"
