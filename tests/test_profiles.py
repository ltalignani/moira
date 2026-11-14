"""Narrow unit tests: named filter profiles with defaults and user overrides."""
from moira.stages import profile


def test_builtin_pca_profile_defaults():
    p = profile({}, "pca")
    assert p["maf"] == 0.05 and p["max_missing"] == 0.05 and p["mask"] is True
    assert p["ld"] == {"window": 500, "step": 200, "r2": 0.1}


def test_user_overrides_merge_over_defaults():
    p = profile({"filters": {"pca": {"maf": 0.1, "ld": {"r2": 0.5}}}}, "pca")
    assert p["maf"] == 0.1 and p["max_missing"] == 0.05
    assert p["ld"] == {"window": 500, "step": 200, "r2": 0.5}


def test_ld_can_be_switched_off_and_new_profiles_defined():
    assert profile({"filters": {"pca": {"ld": None}}}, "pca")["ld"] is None
    custom = profile({"filters": {"mine": {"maf": 0.2}}}, "mine")
    assert custom["maf"] == 0.2 and custom["ld"] is None and custom["mask"] is True


def test_admixture_and_localpca_defaults():
    assert profile({}, "admixture")["maf"] == 0.01
    assert profile({}, "admixture")["ld"] == {"window": 500, "step": 500, "r2": 0.1}
    assert profile({}, "localpca")["ld"] is None
