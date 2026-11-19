"""Results dashboard: one self-contained HTML page per dataset, viewable offline.

Figures are embedded as PNG (downscaled for the screen), style and the small
sorting/filtering script are inline, and nothing is fetched from the network.
The page gathers the run overview, the input check, the callable-mask summary,
one section per enabled analysis (as each analysis declared it: figures, result
tables, parameters used, divergences-register entries, notes), the optional
sources that exist, and the warnings of the run. It is a local file and may hold
sample identifiers.
"""
from __future__ import annotations

import argparse
import base64
import gzip
import html
import io
import json
import os
import re
from pathlib import Path

import yaml

from .analyses import ANALYSES, CATEGORIES, dashboard_section
from .figures import read_colors
from .inputcheck import read_fai
from .tables import read_tsv

AI_DRAFT = "ai_draft"  # kind of an optional source that is an AI draft (with its provenance file)

LARGE_ROWS = 200  # tables above this many rows are previewed and linked
PREVIEW_ROWS = 10
MAX_IMAGE_WIDTH = 1600  # px; figures are saved at print resolution

STYLE = """
:root { --fg: #1d1d1f; --muted: #5f6368; --line: #d9d9de; --bg: #ffffff; --panel: #f6f6f8; --accent: #0b5cad; }
@media (prefers-color-scheme: dark) {
  :root { --fg: #e8e8ea; --muted: #a0a0a8; --line: #3a3a40; --bg: #18181b; --panel: #222226; --accent: #7ab4f5; }
}
* { box-sizing: border-box; }
body { margin: 0; font: 14px/1.45 system-ui, -apple-system, "Segoe UI", sans-serif; color: var(--fg);
       background: var(--bg); }
header { padding: 20px 24px 8px; border-bottom: 1px solid var(--line); }
header h1 { margin: 0 0 4px; font-size: 22px; }
nav { padding: 8px 24px; border-bottom: 1px solid var(--line); position: sticky; top: 0; background: var(--bg);
      z-index: 1; overflow-x: auto; white-space: nowrap; }
nav a { margin-right: 14px; color: var(--accent); text-decoration: none; }
main { padding: 0 24px 40px; max-width: 1280px; }
h2 { margin: 32px 0 8px; font-size: 19px; border-bottom: 1px solid var(--line); padding-bottom: 4px; }
h3 { margin: 24px 0 6px; font-size: 16px; }
h4 { margin: 16px 0 4px; font-size: 14px; color: var(--muted); }
.muted { color: var(--muted); }
figure { margin: 10px 0 18px; }
figure img { max-width: 100%; height: auto; background: #fff; border: 1px solid var(--line); }
figcaption { color: var(--muted); font-size: 12px; }
.table-wrap { overflow-x: auto; max-height: 420px; overflow-y: auto; border: 1px solid var(--line); margin: 4px 0 4px; }
table { border-collapse: collapse; font-size: 12px; font-variant-numeric: tabular-nums; }
th, td { padding: 3px 8px; border-bottom: 1px solid var(--line); text-align: left; white-space: nowrap; }
th { position: sticky; top: 0; background: var(--panel); cursor: pointer; user-select: none; }
th[data-dir="asc"]::after { content: " \\25B2"; } th[data-dir="desc"]::after { content: " \\25BC"; }
input.filter { margin: 6px 0 2px; padding: 3px 6px; width: 260px; max-width: 100%; font: inherit;
               color: var(--fg); background: var(--bg); border: 1px solid var(--line); }
.swatch { display: inline-block; width: 12px; height: 12px; vertical-align: middle; margin-right: 6px;
          border: 1px solid var(--line); }
.note { background: var(--panel); padding: 8px 10px; border-left: 3px solid var(--accent); }
ul.warnings li { margin: 2px 0; }
.ai-label { font-weight: 600; text-transform: uppercase; letter-spacing: .04em; }
pre.ai-draft { white-space: pre-wrap; font: inherit; background: var(--panel); padding: 10px 12px;
               border-left: 3px solid var(--muted); }
code { font-size: 12px; }
"""

SCRIPT = """
document.querySelectorAll("table.data").forEach(function (table) {
  var body = table.tBodies[0];
  table.querySelectorAll("th").forEach(function (th, col) {
    th.addEventListener("click", function () {
      var dir = th.dataset.dir === "asc" ? "desc" : "asc";
      table.querySelectorAll("th").forEach(function (h) { delete h.dataset.dir; });
      th.dataset.dir = dir;
      var rows = Array.prototype.slice.call(body.rows);
      rows.sort(function (a, b) {
        var x = a.cells[col].textContent, y = b.cells[col].textContent;
        var nx = parseFloat(x), ny = parseFloat(y);
        var c = (!isNaN(nx) && !isNaN(ny)) ? nx - ny : x.localeCompare(y);
        return dir === "asc" ? c : -c;
      });
      rows.forEach(function (r) { body.appendChild(r); });
    });
  });
});
document.querySelectorAll("input.filter").forEach(function (input) {
  var table = document.getElementById(input.dataset.table);
  input.addEventListener("input", function () {
    var q = input.value.toLowerCase();
    Array.prototype.forEach.call(table.tBodies[0].rows, function (r) {
      r.style.display = r.textContent.toLowerCase().indexOf(q) >= 0 ? "" : "none";
    });
  });
});
"""


class Raw(str):
    """A table cell that is already HTML (not escaped)."""


def esc(x) -> str:
    return x if isinstance(x, Raw) else html.escape(str(x), quote=True)


class Page:
    """Builds the HTML body; gives each table a unique id for its filter box."""

    def __init__(self, out: Path):
        self.base = out.parent
        self.parts: list[str] = []
        self.n_tables = 0

    def add(self, text: str) -> None:
        self.parts.append(text)

    def rel(self, path) -> str:
        return os.path.relpath(path, self.base)

    def table(self, cols: list[str], rows: list[list], filterable: bool = True) -> None:
        self.n_tables += 1
        tid = f"t{self.n_tables}"
        if filterable and len(rows) > 5:
            self.add(f'<input class="filter" type="search" placeholder="Filter rows" data-table="{tid}">')
        self.add(f'<div class="table-wrap"><table class="data" id="{tid}"><thead><tr>'
                 + "".join(f"<th>{esc(c)}</th>" for c in cols) + "</tr></thead><tbody>"
                 + "".join("<tr>" + "".join(f"<td>{esc(v)}</td>" for v in r) + "</tr>" for r in rows)
                 + "</tbody></table></div>")

    def result_table(self, path: Path) -> None:
        """A result table: embedded when small, first rows and size when large; always linked."""
        path = Path(path)
        rows = read_tsv(path)
        cols = list(rows[0]) if rows else _header(path)
        size = f"{len(rows)} row{'s' * (len(rows) != 1)} × {len(cols)} columns"
        shown = rows if len(rows) <= LARGE_ROWS else rows[:PREVIEW_ROWS]
        extra = "" if shown is rows else f"; first {PREVIEW_ROWS} shown"
        self.add(f'<h4><a href="{esc(self.rel(path))}">{esc(self.rel(path))}</a> ({size}{extra})</h4>')
        if rows:
            self.table(cols, [[r[c] for c in cols] for r in shown], filterable=shown is rows)

    def figure(self, png: Path) -> None:
        self.add(f'<figure><img alt="{esc(png.stem)}" src="data:image/png;base64,{_png_b64(png)}">'
                 f"<figcaption>{esc(png.stem)}</figcaption></figure>")

    def html(self, title: str, nav: list[tuple[str, str]], subtitle: str) -> str:
        links = "".join(f'<a href="#{esc(i)}">{esc(t)}</a>' for i, t in nav)
        return ("<!doctype html>\n<html lang=\"en\"><head><meta charset=\"utf-8\">"
                "<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">"
                f"<title>{esc(title)}</title><style>{STYLE}</style></head><body>"
                f"<header><h1>{esc(title)}</h1><div class=\"muted\">{esc(subtitle)}</div></header>"
                f"<nav>{links}</nav><main>{''.join(self.parts)}</main><script>{SCRIPT}</script></body></html>\n")


def _header(path: Path) -> list[str]:
    first = path.read_text().split("\n", 1)[0]
    return first.split("\t") if first else []


def _png_b64(png: Path) -> str:
    """The PNG, downscaled to MAX_IMAGE_WIDTH when wider, as base64."""
    from PIL import Image
    with Image.open(png) as im:
        if im.width > MAX_IMAGE_WIDTH:
            im = im.resize((MAX_IMAGE_WIDTH, round(im.height * MAX_IMAGE_WIDTH / im.width)), Image.LANCZOS)
        buf = io.BytesIO()
        im.save(buf, format="PNG", optimize=True)
    return base64.b64encode(buf.getvalue()).decode("ascii")


def divergences(path: Path) -> dict[str, str]:
    """Register entries by id: the text under each "## <id>" heading."""
    if not path.is_file():
        return {}
    out, current = {}, None
    for line in path.read_text().splitlines():
        m = re.match(r"##\s+(\S+)\s*$", line)
        if m:
            current = m.group(1)
            out[current] = ""
        elif current and line.strip():
            out[current] += (" " if out[current] else "") + line.strip()
    return {k: re.sub(r"\*\*(.+?)\*\*", r"\1", v) for k, v in out.items()}


def callable_lengths(mask_dir: Path, subs: list[str], chroms: list[str]) -> dict[str, dict[str, int]]:
    """Callable bases per mask (global, then one per group) and chromosome."""
    out = {}
    for sub in subs:
        out[sub] = {}
        for c in chroms:
            total = 0
            with gzip.open(mask_dir / sub / f"{c}.callable.bed.gz", "rt") as fh:
                for line in fh:
                    f = line.split("\t")
                    if len(f) >= 3 and not line.startswith(("#", "track")):
                        total += int(f[2]) - int(f[1])
            out[sub][c] = total
    return out


def env_pins(paths: list[Path]) -> list[list[str]]:
    rows = []
    for p in paths:
        env = yaml.safe_load(p.read_text()) or {}
        deps = env.get("dependencies") or []
        pins = [d for d in deps if isinstance(d, str) and "=" in d]
        pins += [x for d in deps if isinstance(d, dict) for x in d.get("pip", [])]
        rows.append([env.get("name", p.stem), ", ".join(pins) or "(unpinned)"])
    return rows


def _value(v) -> str:
    return v if isinstance(v, str) else json.dumps(v)


# ---- sections ----------------------------------------------------------------------------------
def _overview(page: Page, spec: dict, report: dict, colors: dict, envs: list[Path]) -> None:
    page.add('<section id="overview"><h2>Run overview</h2>')
    page.table(["", ""], [["Dataset", spec["dataset"]], ["Global seed", spec["seed"]],
                          ["Moira commit", spec["commit"]], ["Config digest (sha256)", spec["config_digest"]],
                          ["Haplotype source", spec["haplotype_source"]]],
               filterable=False)
    page.add("<h3>Groups</h3>")
    sizes = report.get("groups", {})

    def colour(c: dict) -> Raw:
        return Raw(f'<span class="swatch" style="background:{esc(c.get("color", "#ffffff"))}"></span>'
                   f"{esc(c.get('color', ''))}")

    page.table(["Group", "Label", "Samples", "Colour"],
               [[g, colors.get(g, {}).get("label", g), sizes.get(g, ""), colour(colors.get(g, {}))]
                for g in spec["groups"]], filterable=False)
    contrasts = report.get("contrasts") or []
    page.add("<h3>Contrasts</h3><p>" + (esc(", ".join(" vs ".join(c) if isinstance(c, list) else str(c)
                                                       for c in contrasts)) or "none") + "</p>")
    page.add("<h3>Environments (pinned versions)</h3>")
    page.table(["Environment", "Pinned packages"], env_pins(envs), filterable=False)
    page.add("</section>")


def _input_check(page: Page, report: dict) -> None:
    page.add('<section id="input-check"><h2>Input check</h2>')
    samples = report.get("samples", {})
    rows = [["Status", report.get("status", "")],
            *([f"Samples: {k.replace('_', ' ')}", _value(v)] for k, v in samples.items()),
            *([f"Sites: {k.replace('_', ' ')}", _value(v)] for k, v in (report.get("sites") or {}).items()),
            *([f"Raw VCF phase: {k}", _value(v)] for k, v in (report.get("phasing") or {}).items()),
            *([f"Phased VCF: {k.replace('_', ' ')}", ", ".join(v) or "none"]
              for k, v in (report.get("phased_vcf") or {}).items()),
            ["Minimum group size", report.get("min_group_size", "")],
            ["Groups under the minimum", ", ".join(report.get("small_groups") or []) or "none"]]
    page.table(["", ""], rows, filterable=False)
    page.add("</section>")


def _mask(page: Page, spec: dict) -> None:
    if spec["mask_dir"] is None:
        page.add('<section id="mask"><h2>Callable mask</h2><p class="muted">No enabled analysis uses '
                 "the callable mask in this run, so none was built.</p></section>")
        return
    chroms = spec["chromosomes"]
    lengths = read_fai(Path(spec["reference"]))
    subs = ["global"] + [f"groups/{g}" for g in spec["groups"]]
    callable_bp = callable_lengths(Path(spec["mask_dir"]), subs, chroms)
    total = sum(lengths[c] for c in chroms)
    page.add('<section id="mask"><h2>Callable mask</h2>'
             '<p class="muted">Callable bases per mask (global: all samples; then each group), '
             "and their share of the selected chromosomes.</p>")
    rows = []
    for sub in subs:
        n = sum(callable_bp[sub].values())
        rows.append([sub.removeprefix("groups/"), n, f"{100 * n / total:.1f}%" if total else "",
                     *(callable_bp[sub][c] for c in chroms)])
    page.table(["Mask", "Callable bases", "Callable share", *chroms], rows, filterable=False)
    page.add("</section>")


def _analysis(page: Page, entry: dict, register: dict[str, str]) -> None:
    a = entry["analysis"]
    page.add(f'<section data-analysis="{esc(a)}" id="a-{esc(a)}"><h3>{esc(entry["title"])}</h3>')
    for note in entry["notes"]:
        page.add(f'<p class="note">{esc(note)}</p>')
    if not entry["figures"] and not entry["tables"]:
        page.add('<p class="muted">No result for this analysis in this run (see the warnings).</p>')
    for png in entry["figures"]:
        page.figure(Path(png))
    if entry["tables"]:
        page.add("<h4>Result tables</h4>")
        for t in entry["tables"]:
            page.result_table(Path(t))
    if entry["settings"]:
        page.add("<h4>Parameters used</h4>")
        page.table(["Parameter", "Value"], [[k, _value(v)] for k, v in sorted(entry["settings"].items())],
                   filterable=False)
    known = [d for d in entry["divergences"] if d in register]
    if known:
        page.add("<h4>Divergences register</h4><ul>"
                 + "".join(f"<li><b>{esc(d)}</b>: {esc(register[d])}</li>" for d in known) + "</ul>")
    page.add("</section>")


def _ai_draft(page: Page, src: dict) -> None:
    """An AI draft: labelled AI-generated, its provenance, then its text as written
    (escaped, never rendered as HTML)."""
    draft_path = Path(src["table"])
    prov_path = Path(src["provenance"]) if src.get("provenance") else None
    prov = json.loads(prov_path.read_text()) if prov_path and prov_path.is_file() else {}
    page.add('<p class="note"><span class="ai-label">AI-generated draft</span>: written by an AI model from '
             "aggregated result tables only, not reviewed; check every statement against the results above. "
             f'<a href="{esc(page.rel(draft_path))}">{esc(page.rel(draft_path))}</a></p>')
    page.table(["provenance", "value"], [[k, _value(v)] for k, v in prov.items()], filterable=False)
    page.add(f'<pre class="ai-draft">{esc(draft_path.read_text())}</pre>')


def build(spec: dict, report_json: Path, colors_tsv: Path, envs: list[Path], out: Path) -> None:
    report = json.loads(report_json.read_text())
    colors = read_colors(colors_tsv)
    register = divergences(Path(spec["divergences"]))
    page = Page(out)
    nav = [("overview", "Overview"), ("input-check", "Input check"), ("mask", "Callable mask")]
    _overview(page, spec, report, colors, envs)
    _input_check(page, report)
    _mask(page, spec)
    for cat, cat_title in CATEGORIES.items():
        shown = [e for e in spec["entries"] if dashboard_section(e["analysis"]) == cat]
        # preparation steps shown in this section (phasing) come before its analyses
        entries = ([e for e in shown if ANALYSES[e["analysis"]]["category"] != cat]
                   + [e for e in shown if ANALYSES[e["analysis"]]["category"] == cat])
        if not entries:
            continue
        page.add(f'<section class="category" id="cat-{cat}"><h2>{esc(cat_title)}</h2>')
        for e in entries:
            _analysis(page, e, register)
        page.add("</section>")
        nav.append((f"cat-{cat}", cat_title))
    for src in spec["optional"]:
        if Path(src["table"]).is_file():
            page.add(f'<section id="{esc(src["id"])}"><h2>{esc(src["title"])}</h2>')
            if src.get("kind") == AI_DRAFT:
                _ai_draft(page, src)
            else:
                page.result_table(Path(src["table"]))
            page.add("</section>")
            nav.append((src["id"], src["title"]))
    warnings = list(dict.fromkeys([*report.get("warnings", []), *spec["warnings"]]))
    page.add('<section id="warnings"><h2>Warnings of the run</h2>'
             + ('<ul class="warnings">' + "".join(f"<li>{esc(w)}</li>" for w in warnings) + "</ul>"
                if warnings else '<p class="muted">None.</p>') + "</section>")
    nav.append(("warnings", "Warnings"))
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(page.html(f"Moira — {spec['dataset']}", nav,
                             "Population-genomics results dashboard (self-contained, offline)"))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--spec-json", required=True)
    ap.add_argument("--report", required=True, type=Path)
    ap.add_argument("--colors", required=True, type=Path)
    ap.add_argument("--envs", nargs="*", default=[], type=Path)
    ap.add_argument("--out", required=True, type=Path)
    a = ap.parse_args(argv)
    build(json.loads(a.spec_json), a.report, a.colors, a.envs, a.out)
    return 0
