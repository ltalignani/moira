"""Result tables: one cell format and the concatenation of table parts."""
import math

import numpy as np

from moira.tables import concat_tsv, fmt, read_tsv, write_tsv


def test_cells_keep_text_integers_and_booleans_and_round_other_numbers():
    assert [fmt("popA"), fmt(12), fmt(np.int64(7)), fmt(True), fmt(np.bool_(False))] == \
        ["popA", "12", "7", "True", "False"]
    assert fmt(1 / 3) == "0.3333333333" and fmt(np.float32(0.5)) == "0.5"


def test_undefined_values_are_empty_cells():
    assert [fmt(None), fmt(math.nan), fmt(np.inf)] == ["", "", ""]


def test_parts_are_concatenated_under_one_header(tmp_path):
    a, b = tmp_path / "a.tsv", tmp_path / "b.tsv"
    write_tsv(a, ["x", "y"], [{"x": 1, "y": 0.5}])
    write_tsv(b, ["x", "y"], [{"x": 2, "y": math.nan}, {"x": 3, "y": 2.0}])
    concat_tsv([a, b], tmp_path / "out" / "all.tsv")
    assert read_tsv(tmp_path / "out" / "all.tsv") == [{"x": "1", "y": "0.5"}, {"x": "2", "y": ""},
                                                      {"x": "3", "y": "2"}]
