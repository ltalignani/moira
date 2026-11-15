"""Pieces of the dashboard read from files: the divergences register and the
callable lengths of the masks."""
import gzip

from moira.dashboard import callable_lengths, divergences

REGISTER = """# Register of intentional divergences

Intro text that belongs to no entry.

## weighted-froh
**What:** FROH = callable bases inside ROH / callable bases.
**Why:** the legacy value ignored the mask.

## derived-seeds
**What:** every random step derives its seed from one global seed.
"""


def test_register_entries_by_id(tmp_path):
    path = tmp_path / "divergences.md"
    path.write_text(REGISTER)
    assert divergences(path) == {
        "weighted-froh": "What: FROH = callable bases inside ROH / callable bases. Why: the legacy value ignored the mask.",
        "derived-seeds": "What: every random step derives its seed from one global seed.",
    }


def test_a_missing_register_has_no_entries(tmp_path):
    assert divergences(tmp_path / "absent.md") == {}


def test_callable_lengths_sum_the_mask_intervals(tmp_path):
    for sub, chrom, lines in [("global", "chr1", ["chr1\t0\t100", "chr1\t150\t160"]),
                              ("global", "chr2", []),
                              ("groups/popA", "chr1", ["chr1\t10\t20"]),
                              ("groups/popA", "chr2", ["chr2\t0\t5", "chr2\t5\t7"])]:
        (tmp_path / sub).mkdir(parents=True, exist_ok=True)
        with gzip.open(tmp_path / sub / f"{chrom}.callable.bed.gz", "wt") as fh:
            fh.write("".join(f"{line}\n" for line in lines))
    assert callable_lengths(tmp_path, ["global", "groups/popA"], ["chr1", "chr2"]) == {
        "global": {"chr1": 110, "chr2": 0}, "groups/popA": {"chr1": 10, "chr2": 7}}
