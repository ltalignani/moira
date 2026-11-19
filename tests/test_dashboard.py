"""The results dashboard observed through the workflow on the synthetic dataset:
one self-contained HTML page per dataset."""
import html
import re
from html.parser import HTMLParser
from pathlib import Path

import pytest
import yaml

from dashboard_support import notes, overview_value

ANALYSES = ["pca", "fst", "pi_theta_tajima"]
FIGDIRS = {"pca": "structure/pca/figures", "fst": "diversity/fst/figures",
           "pi_theta_tajima": "diversity/pi_theta_tajima/figures"}
TABLES = {"pca": ["structure/pca/pca_coords.tsv", "structure/pca/pca_variance.tsv",
                  "structure/pca/pca_loadings.tsv"],
          "fst": ["diversity/fst/fst.tsv"],
          "pi_theta_tajima": [f"diversity/pi_theta_tajima/{g}.windows.tsv" for g in ("popA", "popB", "popC")]}


def make_cfg(tmp_path, synthetic, **extra):
    cfg = yaml.safe_load(synthetic["config"].read_text())
    cfg["paths"] = {"results": str(tmp_path / "r"), "scratch": str(tmp_path / "s")}
    cfg["analyses"] = ANALYSES
    cfg["filters"] = {"pca": {"ld": None}}  # the synthetic genome is too small for LD pruning
    cfg["params"] = {"fst": {"block_variants": 50}}
    cfg["figures"] = {"dpi": 72, "formats": ["pdf"]}  # no png asked: the dashboard still needs it
    cfg.update(extra)
    tmp_path.mkdir(parents=True, exist_ok=True)
    p = tmp_path / "cfg.yaml"
    p.write_text(yaml.safe_dump(cfg))
    return cfg, p


def results(cfg) -> Path:
    return Path(cfg["paths"]["results"]) / cfg["dataset"]["name"]


class Sections(HTMLParser):
    """Per analysis section (data-analysis attribute): its images and links."""

    def __init__(self):
        super().__init__()
        self.current, self.depth = None, 0
        self.sections: dict[str, dict] = {}
        self.attrs_seen: list[tuple[str, str]] = []

    def handle_starttag(self, tag, attrs):
        a = dict(attrs)
        self.attrs_seen += [(k, v or "") for k, v in attrs]
        if tag == "section" and "data-analysis" in a:
            self.current, self.depth = a["data-analysis"], 0
            self.sections[self.current] = {"img": [], "href": [], "text": ""}
        elif tag == "section" and self.current:
            self.depth += 1
        if self.current and tag == "img":
            self.sections[self.current]["img"].append(a.get("src", ""))
        if self.current and tag == "a":
            self.sections[self.current]["href"].append(a.get("href", ""))

    def handle_endtag(self, tag):
        if tag == "section" and self.current:
            if self.depth == 0:
                self.current = None
            else:
                self.depth -= 1

    def handle_data(self, data):
        if self.current:
            self.sections[self.current]["text"] += data


@pytest.fixture(scope="module")
def dash(run_snakemake, synthetic, tmp_path_factory):
    cfg, p = make_cfg(tmp_path_factory.mktemp("dashboard"), synthetic)
    res = run_snakemake(p)
    assert res.returncode == 0, res.stdout + res.stderr
    page_html = (results(cfg) / "dashboard.html").read_text()
    parsed = Sections()
    parsed.feed(page_html)
    return cfg, p, page_html, parsed


def test_one_section_per_enabled_analysis(dash):
    _cfg, _p, _html, parsed = dash
    assert set(parsed.sections) == set(ANALYSES)


def test_every_figure_is_embedded(dash):
    cfg, _p, _html, parsed = dash
    for analysis, figdir in FIGDIRS.items():
        pngs = sorted((results(cfg) / figdir).glob("*.png"))
        assert pngs, analysis
        imgs = parsed.sections[analysis]["img"]
        assert len(imgs) == len(pngs), analysis
        assert all(src.startswith("data:image/png;base64,") for src in imgs)


def test_every_result_table_is_shown_or_linked(dash):
    cfg, _p, _html, parsed = dash
    for analysis, tables in TABLES.items():
        section = parsed.sections[analysis]
        for t in tables:
            assert (results(cfg) / t).exists(), t
            assert t in section["href"], (analysis, t)  # every table links to its file
    # a large table shows its first rows and its size, not all of it
    loadings = parsed.sections["pca"]["text"]
    assert re.search(r"pca_loadings\.tsv\s*\(\d+ rows", loadings)


def test_parameters_used_are_shown(dash):
    _cfg, _p, _html, parsed = dash
    assert "block_variants" in parsed.sections["fst"]["text"]


def test_the_page_makes_no_network_request(dash):
    _cfg, _p, page_html, parsed = dash
    for key, value in parsed.attrs_seen:
        if key in ("src", "href", "action", "srcset"):
            assert not re.match(r"\s*(https?:)?//", value), (key, value)
    assert "@import" not in page_html
    assert not re.search(r"url\(\s*['\"]?(https?:)?//", page_html)
    assert not re.search(r"<script[^>]+src=", page_html)
    assert not re.search(r"<link[^>]+href=", page_html)


def test_run_overview(dash):
    cfg, _p, page_html, _parsed = dash
    assert cfg["dataset"]["name"] in page_html
    assert str(cfg["seed"]) in page_html
    for g in ("popA", "popB", "popC"):
        assert g in page_html
    assert "Callable" in page_html


def test_an_absent_optional_source_is_left_out(dash):
    _cfg, _p, page_html, _parsed = dash
    assert 'id="validation"' not in page_html


def test_an_optional_source_that_appears_rebuilds_the_page(run_snakemake, synthetic, tmp_path):
    """Also: warnings emitted anywhere while the workflow is read reach the page
    (an enabled analysis without rules is warned about after every rule file)."""
    cfg, p = make_cfg(tmp_path, synthetic, analyses=["pca", "karyotyping"],
                      inversions=[{"name": "inv", "chrom": "chr1", "start": 1_000, "end": 5_000}])
    assert run_snakemake(p).returncode == 0
    page = results(cfg) / "dashboard.html"
    warnings = html.unescape(page.read_text().split('id="warnings"', 1)[1])
    assert "analysis 'karyotyping' is enabled but has no rule yet" in warnings
    assert "figures.formats has no png" in warnings
    report = results(cfg) / "validation" / "report.tsv"
    report.parent.mkdir(parents=True, exist_ok=True)
    report.write_text("analysis\tclass\tstatus\tmax_difference\tdetail\npca\tA\tpassed\t0.001\tok\n")
    res = run_snakemake(p)  # no forced rerun: the new input triggers it
    assert res.returncode == 0, res.stdout + res.stderr
    assert 'id="validation"' in page.read_text()


def test_dashboard_can_be_switched_off(run_snakemake, synthetic, tmp_path):
    _cfg, p = make_cfg(tmp_path, synthetic, dashboard=False)
    res = run_snakemake(p, "--dry-run")
    assert res.returncode == 0, res.stdout + res.stderr
    assert "structure_pca_run" in res.stdout
    assert not re.search(r"^\s*dashboard\b", res.stdout, re.MULTILINE)


@pytest.mark.parametrize(("declared_phased", "source"), [
    (True, "raw VCF (declared phased)"), (False, "none (haplotype-based analyses skipped)")])
def test_the_haplotype_source_is_named_in_the_overview_and_on_h12(run_snakemake, synthetic, tmp_path,
                                                                  declared_phased, source):
    cfg, p = make_cfg(tmp_path, synthetic, analyses=["h12"], params={"h12": {"window_snps": 50}})
    cfg["input"]["vcf"]["phased"] = declared_phased
    p.write_text(yaml.safe_dump(cfg))
    res = run_snakemake(p)
    assert res.returncode == 0, res.stdout + res.stderr
    page = (results(cfg) / "dashboard.html").read_text()
    assert overview_value(page, "Haplotype source") == source
    assert notes(page, "h12")[0] == f"Haplotypes from: {source}"
    assert "phasing" not in re.findall(r'data-analysis="([^"]+)"', page)  # no entry when phasing is off
