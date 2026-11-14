"""Figure foundations: colour mapping (observed through the workflow) and the
shared style/saving module (narrow tests on its public functions)."""
import csv
from pathlib import Path

import pytest
import yaml
from PIL import Image

from moira.config import ConfigError
from moira.figures import (OKABE_ITO, assign_colors, figure_name, new_figure,
                           save_figure, set_title)
from test_input_check import make_dataset


def colors_path(cfg):
    return Path(cfg["paths"]["results"]) / cfg["dataset"]["name"] / "figures" / "colors.tsv"


def run_colors(run_snakemake, tmp_path, cfg):
    p = tmp_path / "cfg.yaml"
    p.write_text(yaml.safe_dump(cfg, sort_keys=False))
    res = run_snakemake(p, "--forceall", str(colors_path(cfg)))
    return res, (list(csv.DictReader(open(colors_path(cfg)), delimiter="\t")) if colors_path(cfg).exists() else None)


def many_groups(tmp_path, n):
    samples = tuple(f"S{i}" for i in range(n))
    gts = " ".join("0|1" for _ in samples)
    cfg, _ = make_dataset(tmp_path, samples=samples, records=[("chr1", 20, "C", "T", gts)],
                          groups=tuple(f"g{i:02d}" for i in range(n)))
    return cfg


# ---- colour mapping through the workflow ----------------------------------------
def test_colour_file_written_once_in_alphabetical_group_order(run_snakemake, synthetic, tmp_path):
    cfg = yaml.safe_load(synthetic["config"].read_text())
    cfg["paths"] = {"results": str(tmp_path / "r"), "scratch": str(tmp_path / "s")}
    res, rows = run_colors(run_snakemake, tmp_path, cfg)
    assert res.returncode == 0, res.stdout + res.stderr
    assert [r["group"] for r in rows] == ["popA", "popB", "popC"]
    assert [r["color"] for r in rows] == [c for c in OKABE_ITO[:3]]
    assert all(r["label"] == r["group"] for r in rows)


def test_colours_and_labels_can_be_overridden_in_config(run_snakemake, synthetic, tmp_path):
    cfg = yaml.safe_load(synthetic["config"].read_text())
    cfg["paths"] = {"results": str(tmp_path / "r"), "scratch": str(tmp_path / "s")}
    cfg["figures"] = {"colors": {"popB": "#123456"}, "labels": {"popA": "Population A"}}
    res, rows = run_colors(run_snakemake, tmp_path, cfg)
    assert res.returncode == 0, res.stdout + res.stderr
    by = {r["group"]: r for r in rows}
    assert by["popB"]["color"] == "#123456" and by["popA"]["label"] == "Population A"
    assert by["popA"]["color"] == OKABE_ITO[0]


def test_override_naming_an_unknown_group_fails(run_snakemake, synthetic, tmp_path):
    cfg = yaml.safe_load(synthetic["config"].read_text())
    cfg["paths"] = {"results": str(tmp_path / "r"), "scratch": str(tmp_path / "s")}
    cfg["figures"] = {"colors": {"nope": "#123456"}}
    res, _ = run_colors(run_snakemake, tmp_path, cfg)
    assert res.returncode != 0 and "nope" in res.stdout + res.stderr


def test_unknown_color_by_column_fails(run_snakemake, synthetic, tmp_path):
    cfg = yaml.safe_load(synthetic["config"].read_text())
    cfg["paths"] = {"results": str(tmp_path / "r"), "scratch": str(tmp_path / "s")}
    cfg["figures"] = {"shape_by": "missing_column"}
    res, _ = run_colors(run_snakemake, tmp_path, cfg)
    assert res.returncode != 0 and "missing_column" in res.stdout + res.stderr


def test_more_than_eight_groups_get_distinct_markers(run_snakemake, tmp_path):
    cfg = many_groups(tmp_path, 10)
    res, rows = run_colors(run_snakemake, tmp_path, cfg)
    assert res.returncode == 0, res.stdout + res.stderr
    assert len({r["color"] for r in rows[:8]}) == 8
    assert len({(r["color"], r["marker"]) for r in rows}) == 10


# ---- narrow tests of the figure module -------------------------------------------
def test_palette_is_okabe_ito_and_markers_make_pairs_unique():
    groups = [f"g{i:02d}" for i in range(20)]
    m = assign_colors(groups, {})
    assert len({m[g]["color"] for g in groups[:8]}) == 8
    assert len({(m[g]["color"], m[g]["marker"]) for g in groups}) == 20
    assert all(m[g]["marker"] == "o" for g in groups[:8])


def test_color_mapping_is_alphabetical_not_input_order():
    assert assign_colors(["b", "a"], {})["a"]["color"] == OKABE_ITO[0]


def test_figure_name_convention():
    assert figure_name("pca", "pc1_pc2") == "pca_pc1_pc2"
    assert figure_name("fst", "manhattan", "popA_vs_popB") == "fst_manhattan_popA_vs_popB"
    with pytest.raises(ValueError):
        figure_name("bad name", "x")


@pytest.mark.parametrize("width,mm", [("single", 89), ("double", 183)])
def test_save_writes_png_and_pdf_at_900_dpi_with_data_table(tmp_path, width, mm):
    fig, ax = new_figure(width, height_mm=60)
    ax.plot([0, 1], [0, 1])
    paths = save_figure(fig, tmp_path, "pca_scree", {"pc": [1, 2], "var": [0.5, 0.2]}, {})
    assert {p.suffix for p in paths} == {".png", ".pdf", ".csv"}
    png = tmp_path / "pca_scree.png"
    img = Image.open(png)
    assert round(img.info["dpi"][0]) == 900
    assert abs(img.size[0] - mm / 25.4 * 900) <= 2
    assert (tmp_path / "pca_scree.pdf").read_bytes().startswith(b"%PDF")
    assert (tmp_path / "pca_scree.csv").read_text().splitlines()[0] == "pc,var"


def test_formats_and_dpi_are_configurable(tmp_path):
    fig, ax = new_figure("single", height_mm=40)
    paths = save_figure(fig, tmp_path, "x_y", {"a": [1]}, {"figures": {"formats": ["png"], "dpi": 300}})
    assert {p.suffix for p in paths} == {".png", ".csv"}
    assert round(Image.open(tmp_path / "x_y.png").info["dpi"][0]) == 300


def test_titles_are_off_by_default():
    fig, ax = new_figure("single", height_mm=40)
    set_title(ax, "Hello", {})
    assert ax.get_title() == ""
    set_title(ax, "Hello", {"figures": {"title": True}})
    assert ax.get_title() == "Hello"
