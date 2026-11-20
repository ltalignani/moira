"""The metro map's description (docs/images/moira_metro_map.mmd, nf-metro syntax)
kept in sync with the analysis registry, and its renders with the description.
Read as a file: nf-metro is not needed here."""
import hashlib
import re
from pathlib import Path

import pytest

from moira.analyses import ANALYSES, dashboard_section

IMAGES = Path(__file__).resolve().parent.parent / "docs" / "images"
MMD = IMAGES / "moira_metro_map.mmd"
CHECKSUM = IMAGES / "moira_metro_map.mmd.sha256"
RENDERS = [IMAGES / f"moira_metro_map_{mode}.{ext}" for mode in ("light", "dark") for ext in ("svg", "png")]

# stations that are not analyses: inputs, preparation steps, data stages, the terminus
NOT_ANALYSES = {"raw_vcf", "sample_metadata", "input_check", "callable_mask", "filtered_bcf", "zarr", "plink",
                "group_subsets", "phased_stage", "phased_vcf", "genetic_map", "annotation", "inversions",
                "dashboard"}
# analyses drawn nowhere: started on their own (MCP server), or a layer over the results (AI report)
NOT_DRAWN = {a for a, spec in ANALYSES.items() if spec.get("standalone")} | {"ai_report"}

NODE = re.compile(r'^\s*([A-Za-z_][A-Za-z0-9_]*)\["')
EDGE = re.compile(r"^\s*([A-Za-z_][A-Za-z0-9_]*)\s*-->\|([^|]+)\|\s*([A-Za-z_][A-Za-z0-9_]*)\s*$")


def parse(text: str) -> tuple[set[str], dict[str, set[str]]]:
    """The stations, and the lines touching each station. An edge this parser cannot
    read (no line label, a trailing ';', wrapped) fails rather than being skipped."""
    nodes, lines = set(), {}
    for row in text.splitlines():
        if m := NODE.match(row):
            nodes.add(m.group(1))
        elif m := EDGE.match(row):
            for station in (m.group(1), m.group(3)):
                lines.setdefault(station, set()).update(x.strip() for x in m.group(2).split(","))
        elif "-->" in row and not row.lstrip().startswith("%%"):
            raise AssertionError(f"edge not understood (write `a -->|line[,line]| b`): {row.strip()}")
    return nodes, lines


@pytest.fixture(scope="module")
def mmd():
    return parse(MMD.read_text())


def test_the_map_draws_exactly_the_registrys_analyses(mmd):
    nodes, _ = mmd
    assert nodes - NOT_ANALYSES == set(ANALYSES) - NOT_DRAWN


def test_every_station_is_an_analysis_or_a_known_non_analysis_station(mmd):
    nodes, lines = mmd
    assert nodes <= set(ANALYSES) | NOT_ANALYSES
    assert set(lines) <= nodes, "an edge names a station the map does not declare"
    assert NOT_ANALYSES <= nodes
    assert nodes <= set(lines), f"stations on no line: {sorted(nodes - set(lines))}"


def test_each_analysis_lies_on_its_categorys_line(mmd):
    nodes, lines = mmd
    for a in nodes - NOT_ANALYSES:
        cat = dashboard_section(a)
        assert lines.get(a), f"{a} is on no line"
        assert lines[a] <= {cat, f"{cat}_opt"}, f"{a} ({cat}) lies on {sorted(lines[a])}"


def test_the_renders_exist_and_were_made_from_the_current_description():
    for render in RENDERS:
        assert render.stat().st_size > 0, render
    recorded = (CHECKSUM.read_text().split() or [""])[0]
    assert recorded == hashlib.sha256(MMD.read_bytes()).hexdigest(), \
        "moira_metro_map.mmd changed since the renders: regenerate with docs/images/render_metro_map.sh"
