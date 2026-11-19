"""Reading the dashboard page in tests: the overview rows, the notes and the
order of the analysis entries of a section."""
import html
import re


def overview_value(page: str, label: str) -> str | None:
    """The value of a two-column row (overview, input check) labelled `label`."""
    m = re.search(rf"<td>{re.escape(html.escape(label))}</td><td>(.*?)</td>", page)
    return html.unescape(m.group(1)) if m else None


def entry_html(page: str, analysis: str) -> str:
    m = re.search(rf'<section data-analysis="{re.escape(analysis)}".*?</section>', page, re.DOTALL)
    assert m, f"no dashboard entry for {analysis}"
    return m.group(0)


def notes(page: str, analysis: str) -> list[str]:
    """The notes of an analysis entry, in page order."""
    return [html.unescape(n) for n in re.findall(r'<p class="note">(.*?)</p>', entry_html(page, analysis))]


def entry_order(page: str, category: str) -> list[str]:
    """The analyses of a category section, in page order."""
    m = re.search(rf'<section class="category" id="cat-{re.escape(category)}">(.*?)</section>\s*'
                  r'(?=<section class="category"|<section id=)', page, re.DOTALL)
    assert m, f"no {category} section"
    return re.findall(r'<section data-analysis="([^"]+)"', m.group(1))
