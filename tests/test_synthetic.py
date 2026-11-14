import gzip
import hashlib
from pathlib import Path

from moira.synthetic import generate


def digest(path: Path) -> str:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()


def test_same_seed_gives_identical_dataset(tmp_path):
    a = generate(tmp_path / "a", seed=11, chrom_length=20_000)
    b = generate(tmp_path / "b", seed=11, chrom_length=20_000)
    for key in ("vcf", "reference", "metadata"):
        assert digest(a[key]) == digest(b[key]), key


def test_different_seed_gives_different_genotypes(tmp_path):
    a = generate(tmp_path / "a", seed=11, chrom_length=20_000)
    b = generate(tmp_path / "b", seed=12, chrom_length=20_000)
    assert digest(a["vcf"]) != digest(b["vcf"])


def test_dataset_shape(synthetic):
    meta = synthetic["metadata"].read_text().splitlines()
    header, rows = meta[0].split("\t"), [r.split("\t") for r in meta[1:]]
    assert header[0] == "code" and "population" in header
    assert len(rows) == 30
    pops = {r[header.index("population")] for r in rows}
    assert len(pops) == 3
    assert all(sum(r[header.index("population")] == p for r in rows) == 10 for p in pops)
    with gzip.open(synthetic["vcf"], "rt") as fh:
        lines = [l for l in fh if not l.startswith("##")]
    cols = lines[0].rstrip("\n").split("\t")
    assert len(cols) == 9 + 30
    assert {l.split("\t")[0] for l in lines[1:]} == {"chr1", "chr2", "chr3"}
    assert len(lines) - 1 == 3 * 100_000  # all sites present
    first = lines[1].rstrip("\n").split("\t")
    assert first[8] == "GT:DP"
    gt = first[9].split(":")[0]
    assert "|" in gt  # phased
    assert (synthetic["vcf"].parent / (synthetic["vcf"].name + ".tbi")).exists()
    assert (synthetic["reference"].parent / (synthetic["reference"].name + ".fai")).exists()


def test_generated_config_names_existing_files(synthetic):
    import yaml
    cfg = yaml.safe_load(synthetic["config"].read_text())
    assert Path(cfg["input"]["vcf"]["files"][0]).exists()
    assert Path(cfg["input"]["reference"]).exists()
    assert Path(cfg["input"]["metadata"]["table"]).exists()
