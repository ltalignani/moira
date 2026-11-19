"""AI report: what one category's request holds. Only aggregated tables leave
the machine; per-sample tables, coordinates and individual metadata never do,
and group names are replaced by aliases unless send_group_names is set."""
import json

from moira.ai_report import payload
from moira.tables import write_tsv

METADATA = [
    {"code": "S001", "population": "Kisumu", "sex": "F", "latitude": "-0.09", "longitude": "34.77"},
    {"code": "S002", "population": "Kisumu", "sex": "M", "latitude": "-0.09", "longitude": "34.77"},
    {"code": "S003", "population": "Tiassale", "sex": "F", "latitude": "5.89", "longitude": "-4.82"},
]
GROUPS = ["Kisumu", "Tiassale"]


def setup(tmp_path, tables, settings=None, notes=(), **extra):
    """Writes the metadata table and `tables` ({relative path: rows}) under a results
    directory; returns the spec of one category with one analysis declaring them."""
    meta = tmp_path / "samples.tsv"
    write_tsv(meta, list(METADATA[0]), METADATA)
    results = tmp_path / "results"
    for rel, rows in tables.items():
        write_tsv(results / rel, list(rows[0]), rows)
    entry = {"analysis": "fst", "title": "Fst", "tables": [str(results / rel) for rel in tables],
             "settings": settings or {}, "notes": list(notes)}
    spec = {"category": "diversity", "entries": [entry], "results": str(results), "groups": GROUPS,
            "metadata": str(meta), "grouping_column": "population", "send_group_names": False,
            "max_table_rows": 100, "validation": None}
    spec.update(extra)
    return spec


def table(p, name):
    return next(t for a in p["analyses"] for t in a["tables"] if t["name"] == name)


def test_aggregated_tables_are_sent_and_per_sample_tables_are_withheld(tmp_path):
    spec = setup(tmp_path, {
        "diversity/fst/fst.tsv": [{"pair": "Kisumu_vs_Tiassale", "fst": "0.12", "se": "0.01"}],
        "diversity/roh/froh.tsv": [{"code": "S001", "froh": "0.05"}, {"code": "S003", "froh": "0.02"}],
        # a sample identifier anywhere, not only in an id column
        "diversity/roh/notes.tsv": [{"region": "chr1:1-100", "carrier": "S002"}],
    })
    p = payload(spec)
    assert table(p, "diversity/fst/fst.tsv") == {
        "name": "diversity/fst/fst.tsv", "columns": ["pair", "fst", "se"], "rows": [["group1_vs_group2", "0.12", "0.01"]]}
    assert {w["name"]: w["reason"] for w in p["withheld"]} == {
        "diversity/roh/froh.tsv": "per-sample table (holds sample identifiers)",
        "diversity/roh/notes.tsv": "per-sample table (holds sample identifiers)"}
    text = json.dumps(p)
    assert not any(code in text for code in ("S001", "S002", "S003"))


def test_tables_with_coordinates_or_individual_metadata_columns_are_withheld(tmp_path):
    spec = setup(tmp_path, {
        "a/coords.tsv": [{"group": "Kisumu", "latitude": "-0.09"}],
        "a/lat.tsv": [{"group": "Kisumu", "lat": "-0.09"}],
        "a/sex.tsv": [{"group": "Kisumu", "sex": "F", "n": "2"}],
        "a/ok.tsv": [{"population": "Kisumu", "pi": "0.01"}],  # the grouping column is not individual
    })
    p = payload(spec)
    assert {w["name"]: w["reason"] for w in p["withheld"]} == {
        "a/coords.tsv": "coordinates or individual metadata (column latitude)",
        "a/lat.tsv": "coordinates or individual metadata (column lat)",
        "a/sex.tsv": "coordinates or individual metadata (column sex)"}
    assert table(p, "a/ok.tsv")["rows"] == [["group1", "0.01"]]


def test_group_names_become_aliases_everywhere_unless_allowed(tmp_path):
    tables = {"diversity/pi/Tiassale.windows.tsv": [{"group": "Tiassale", "Kisumu_pi": "0.01"}]}
    settings = {"reference_group": "Kisumu", "window": 1000}
    notes = ["Kisumu_vs_Tiassale: Kisumu first"]
    p = payload(setup(tmp_path, tables, settings, notes))
    text = json.dumps(p)
    assert "Kisumu" not in text and "Tiassale" not in text
    assert p["groups"] == ["group1", "group2"]
    t = table(p, "diversity/pi/group2.windows.tsv")
    assert t["columns"] == ["group", "group1_pi"] and t["rows"] == [["group2", "0.01"]]
    assert p["analyses"][0]["settings"] == {"reference_group": "group1", "window": 1000}
    assert p["analyses"][0]["notes"] == ["group1_vs_group2: group1 first"]

    allowed = payload(setup(tmp_path / "allowed", tables, settings, notes, send_group_names=True))
    assert allowed["groups"] == GROUPS
    assert table(allowed, "diversity/pi/Tiassale.windows.tsv")["rows"] == [["Tiassale", "0.01"]]


def test_tables_longer_than_max_table_rows_are_summarised(tmp_path):
    rows = [{"chrom": "chr1" if i < 3 else "chr2", "pi": str(i), "tajima_d": "" if i == 0 else str(-i)}
            for i in range(5)]
    p = payload(setup(tmp_path, {"d/w.tsv": rows}, max_table_rows=4))
    assert table(p, "d/w.tsv") == {
        "name": "d/w.tsv", "columns": ["chrom", "pi", "tajima_d"], "rows_total": 5,
        "summary": {"chrom": {"distinct": 2},
                    "pi": {"n": 5, "min": 0.0, "median": 2.0, "max": 4.0},
                    "tajima_d": {"n": 4, "min": -4.0, "median": -2.5, "max": -1.0}}}


def test_settings_that_name_files_are_left_out(tmp_path):
    settings = {"annotation": "/home/someone/genes.gff", "profile": "pca", "omega_region_set": "sets/omega.bed"}
    p = payload(setup(tmp_path, {"d/t.tsv": [{"x": "1"}]}, settings))
    assert p["analyses"][0]["settings"] == {"profile": "pca"}


def test_the_validation_rows_of_the_category_are_sent_without_their_detail(tmp_path):
    val = tmp_path / "report.tsv"
    write_tsv(val, ["analysis", "class", "chrom", "status", "max_difference", "detail"], [
        {"analysis": "fst", "class": "A", "chrom": "", "status": "pass", "max_difference": "0.001",
         "detail": "/data/legacy/Kisumu_fst.txt"},
        {"analysis": "pca", "class": "A", "chrom": "", "status": "fail", "max_difference": "0.3", "detail": ""},
    ])
    p = payload(setup(tmp_path, {"d/t.tsv": [{"x": "1"}]}, validation=str(val)))
    assert p["validation"] == {"columns": ["analysis", "class", "chrom", "status", "max_difference"],
                               "rows": [["fst", "A", "", "pass", "0.001"]]}


def test_sample_identifiers_inside_a_cell_a_column_name_a_file_name_a_setting_or_a_note_are_caught(tmp_path):
    spec = setup(tmp_path, {
        "d/pairs.tsv": [{"pair": "S001_vs_S002", "ibs": "0.9"}],
        "d/wide.tsv": [{"S003.froh": "0.1"}],
        "d/S002.tsv": [{"x": "1"}],
        "d/ok.tsv": [{"region": "chrS001x", "value": "1"}],  # inside a longer word: not a sample
    }, settings={"outlier": "S001", "k": 3}, notes=["S003 removed", "computed per group"])
    p = payload(spec)
    assert [w["reason"] for w in p["withheld"]] == ["per-sample table (holds sample identifiers)"] * 3
    assert [t["name"] for a in p["analyses"] for t in a["tables"]] == ["d/ok.tsv"]
    assert p["analyses"][0]["settings"] == {"k": 3} and p["analyses"][0]["notes"] == ["computed per group"]
    assert not any(code in json.dumps(p) for code in ("S001_", "S002", "S003"))


def test_a_sample_code_made_of_digits_only_is_caught_as_a_whole_value_only(tmp_path):
    meta = [{"code": "1023", "population": "Kisumu"}, {"code": "S2", "population": "Tiassale"}]
    spec = setup(tmp_path, {"d/n.tsv": [{"n": "1023"}], "d/m.tsv": [{"pos": "11023", "x": "1023.5"}]})
    write_tsv(tmp_path / "samples.tsv", ["code", "population"], meta)
    p = payload(spec)
    assert [w["name"] for w in p["withheld"]] == ["d/n.tsv"]
    assert table(p, "d/m.tsv")["rows"] == [["11023", "1023.5"]]


def test_a_group_named_with_digits_never_rewrites_numbers(tmp_path):
    spec = setup(tmp_path, {"d/fst.tsv": [{"pair": "12_vs_7", "fst": "0.12", "n": "12.5"}]}, groups=["12", "7"])
    assert table(payload(spec), "d/fst.tsv")["rows"] == [["group1_vs_group2", "0.12", "12.5"]]


def test_settings_naming_a_file_without_a_path_are_left_out(tmp_path):
    settings = {"vcf": "cohort.vcf.gz", "gff": "genes.gff", "scaler": "patterson", "rate": 0.5}
    p = payload(setup(tmp_path, {"d/t.tsv": [{"x": "1"}]}, settings))
    assert p["analyses"][0]["settings"] == {"scaler": "patterson", "rate": 0.5}


def test_titles_name_groups_by_their_alias(tmp_path):
    spec = setup(tmp_path, {"d/t.tsv": [{"x": "1"}]})
    spec["entries"][0]["title"] = "Fst against Kisumu"
    assert payload(spec)["analyses"][0]["title"] == "Fst against group1"
