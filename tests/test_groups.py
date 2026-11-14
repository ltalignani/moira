"""Narrow unit tests for decision-rich pure logic: groups, contrasts, minimum
size policy, sample renaming."""
import pytest

from moira.groups import (ConfigError, apply_rename, contrasts, derive_groups,
                          group_policy)

ROWS = [{"code": f"A{i}", "pop": "alpha"} for i in range(9)] + \
       [{"code": f"B{i}", "pop": "beta"} for i in range(8)] + \
       [{"code": f"C{i}", "pop": "gamma"} for i in range(3)]


def test_groups_are_distinct_values_of_the_column():
    g = derive_groups(ROWS, "pop", exclude=set())
    assert sorted(g) == ["alpha", "beta", "gamma"]
    assert len(g["alpha"]) == 9


def test_excluded_samples_leave_their_group():
    g = derive_groups(ROWS, "pop", exclude={"A0", "A1", "C0", "C1", "C2"})
    assert len(g["alpha"]) == 7
    assert "gamma" not in g  # empty group disappears


def test_every_ordered_pair_is_a_contrast():
    c = contrasts(["alpha", "beta", "gamma"])
    assert sorted(c) == sorted([
        "alpha_vs_beta", "beta_vs_alpha", "alpha_vs_gamma",
        "gamma_vs_alpha", "beta_vs_gamma", "gamma_vs_beta"])
    assert contrasts(["only"]) == []


def test_missing_grouping_column_is_an_error():
    with pytest.raises(ConfigError, match="grouping column 'nope'"):
        derive_groups(ROWS, "nope", exclude=set())


def test_blank_group_value_is_an_error():
    rows = ROWS + [{"code": "Z1", "pop": ""}]
    with pytest.raises(ConfigError, match="Z1"):
        derive_groups(rows, "pop", exclude=set())


def test_duplicate_codes_are_an_error():
    rows = ROWS + [{"code": "A0", "pop": "alpha"}]
    with pytest.raises(ConfigError, match="A0"):
        derive_groups(rows, "pop", exclude=set())


def test_small_groups_skip_strict_tests_and_warn_on_lenient_ones():
    g = derive_groups(ROWS, "pop", exclude=set())
    # default minimum size is 8: beta has exactly 8, gamma has 3
    assert group_policy("fst", g, 8) == {"alpha": "run", "beta": "run", "gamma": "skip"}
    assert group_policy("pi_theta_tajima", g, 8)["gamma"] == "warn"
    assert group_policy("pi_theta_tajima", g, 8)["alpha"] == "run"
    assert group_policy("pca", g, 8) == {"alpha": "run", "beta": "run", "gamma": "run"}


def test_rename_by_table_and_by_regex():
    assert apply_rename(["x1", "x2"], {"table": {"x1": "S1"}}) == {"x1": "S1", "x2": "x2"}
    out = apply_rename(["run_S01.sorted", "run_S02.sorted"],
                       {"regex": r"^run_(\w+)\.sorted$", "replacement": r"\1"})
    assert out == {"run_S01.sorted": "S01", "run_S02.sorted": "S02"}


def test_rename_collision_is_an_error():
    with pytest.raises(ConfigError, match="same name"):
        apply_rename(["a", "b"], {"regex": ".*", "replacement": "x"})


@pytest.mark.parametrize("name", ["Gado Badzere", "Hi+Lo", "a(b", "X_vs_Y", "-lead"])
def test_group_names_must_be_safe_in_paths_and_contrasts(name):
    rows = ROWS + [{"code": "Z1", "pop": name}]
    with pytest.raises(ConfigError, match="figures.labels"):
        derive_groups(rows, "pop", exclude=set())


def test_group_names_may_use_letters_digits_dots_dashes_and_underscores():
    rows = [{"code": "Z1", "pop": "Gado_Badzere-2.b"}]
    assert list(derive_groups(rows, "pop", exclude=set())) == ["Gado_Badzere-2.b"]
