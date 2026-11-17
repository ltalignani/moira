"""Seeded synthetic dataset generator (tests and demos).

Simulates 3 populations of diploids with msprime and writes an all-sites,
phased, bgzipped VCF with a depth layer, a reference FASTA (+ .fai), a sample
metadata table and a ready-to-use dataset config. Same seed -> same content.

Run: python -m moira.synthetic --out DIR [--seed N] [--chrom-length BP]
"""
from __future__ import annotations

import argparse
import subprocess
from pathlib import Path

import numpy as np
import yaml

BASES = np.array(list("ACGT"))
POPS = ("popA", "popB", "popC")
SAMPLES_PER_POP = 10
CHROMS = ("chr1", "chr2", "chr3")
MUTATION_RATE = 2e-8
RECOMBINATION_RATE = 1e-8
GENERATION_TIME = 1.0


def _seeds(seed: int, n: int) -> list[int]:
    return [int(s.generate_state(1)[0] % (2**31 - 1)) + 1
            for s in np.random.SeedSequence(seed).spawn(n)]


def _simulate(length: int, seed_anc: int, seed_mut: int, recombination_rate: float,
              samples_per_pop: int = SAMPLES_PER_POP):
    import msprime

    demog = msprime.Demography()
    for name, size in zip(POPS, (8000, 12000, 6000)):
        demog.add_population(name=name, initial_size=size)
    demog.add_population(name="anc", initial_size=10000)
    demog.add_population_split(time=6000, derived=list(POPS), ancestral="anc")
    ts = msprime.sim_ancestry(
        samples={p: samples_per_pop for p in POPS}, demography=demog, ploidy=2,
        sequence_length=length, recombination_rate=recombination_rate,
        random_seed=seed_anc)
    return msprime.sim_mutations(ts, rate=MUTATION_RATE, model=msprime.JC69(),
                                 random_seed=seed_mut)


def _sample_names(samples_per_pop: int = SAMPLES_PER_POP) -> list[str]:
    return [f"S{i + 1:02d}" for i in range(len(POPS) * samples_per_pop)]


def _chrom_records(ts, chrom: str, length: int, rng: np.random.Generator,
                   n_samples: int, ref_seq: np.ndarray, bad_out: np.ndarray):
    """Yield VCF lines (all sites) for one chromosome; fill ref_seq and flag
    the simulated uncallable sites in bad_out."""
    # low-coverage / poorly called intervals (callable-mask material)
    bad = np.zeros(length, dtype=bool)
    for _ in range(max(1, length // 50_000)):
        start = int(rng.integers(0, max(1, length - 2000)))
        bad[start:start + 2000] = True
    bad_out[:] = bad
    depth_mean = np.where(bad, 1.5, 15.0)
    variants = {int(v.site.position): v for v in ts.variants()}
    pos_sorted = sorted(variants)
    ref_seq[:] = rng.integers(0, 4, size=length).astype("int8")
    for p in pos_sorted:
        ref_seq[p] = "ACGT".index(variants[p].alleles[0])
    dp_all = rng.poisson(depth_mean[:, None], size=(length, n_samples)).astype(np.int16)
    miss_all = bad[:, None] & (rng.random((length, n_samples)) < 0.6)
    for i in range(length):
        dp, miss = dp_all[i], miss_all[i]
        refb = BASES[ref_seq[i]]
        if i in variants:
            var = variants[i]
            alts = [a for a in var.alleles[1:] if a is not None]
            gts = var.genotypes
            alt_str = ",".join(alts) if alts else "."
            fields = []
            for s in range(n_samples):
                if miss[s]:
                    fields.append(f"./.:{dp[s]}")
                else:
                    fields.append(f"{gts[2 * s]}|{gts[2 * s + 1]}:{dp[s]}")
        else:
            alt_str = "."
            fields = [f"./.:{dp[s]}" if miss[s] else f"0|0:{dp[s]}" for s in range(n_samples)]
        flt = "LowQual" if bad[i] else "PASS"
        yield f"{chrom}\t{i + 1}\t.\t{refb}\t{alt_str}\t50\t{flt}\t.\tGT:DP\t" + "\t".join(fields)


def _bed_lines(chrom: str, flag: np.ndarray) -> list[str]:
    padded = np.concatenate(([False], flag, [False])).astype(np.int8)
    edges = np.flatnonzero(np.diff(padded))
    return [f"{chrom}\t{a}\t{b}\n" for a, b in zip(edges[::2], edges[1::2])]


def generate(out: Path, seed: int = 1, chrom_length: int = 5_000_000,
             recombination_rate: float = RECOMBINATION_RATE,
             samples_per_pop: int = SAMPLES_PER_POP) -> dict[str, Path]:
    """`recombination_rate` (per base per generation) is simulated and written to
    species.recombination_rate; GONE2 needs chromosomes of at least 20 cM.
    `samples_per_pop`: diploid samples simulated in each of the three populations
    (SHAPEIT5 needs at least 50 samples in all)."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    names = _sample_names(samples_per_pop)
    n_samples = len(names)
    seeds = _seeds(seed, 2 * len(CHROMS))

    vcf_plain = out / "synthetic.vcf"
    fasta = out / "reference.fa"
    truth_lines: list[str] = []
    with open(vcf_plain, "w") as vcf, open(fasta, "w") as fa:
        vcf.write("##fileformat=VCFv4.2\n")
        vcf.writelines(f"##contig=<ID={c},length={chrom_length}>\n" for c in CHROMS)
        vcf.write('##FILTER=<ID=PASS,Description="All filters passed">\n'
                  '##FILTER=<ID=LowQual,Description="Low quality">\n'
                  '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                  '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">\n')
        vcf.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(names) + "\n")
        for k, chrom in enumerate(CHROMS):
            ts = _simulate(chrom_length, seeds[2 * k], seeds[2 * k + 1], recombination_rate, samples_per_pop)
            ref_seq = np.zeros(chrom_length, dtype="int8")
            rng = np.random.default_rng(seeds[2 * k] + 17)
            bad = np.zeros(chrom_length, dtype=bool)
            vcf.writelines(line + "\n" for line in _chrom_records(ts, chrom, chrom_length, rng, n_samples, ref_seq, bad))
            truth_lines.extend(_bed_lines(chrom, bad))
            fa.write(f">{chrom}\n")
            seq = "".join(BASES[ref_seq])
            fa.writelines(seq[s:s + 60] + "\n" for s in range(0, chrom_length, 60))
    # known simulated uncallable sites (BED, 0-based half-open), for tests
    (out / "uncallable_truth.bed").write_text("".join(truth_lines))
    # fasta index (60 bases per line)
    with open(str(fasta) + ".fai", "w") as fai:
        offset = 0
        for chrom in CHROMS:
            offset += len(chrom) + 2
            fai.write(f"{chrom}\t{chrom_length}\t{offset}\t60\t61\n")
            offset += chrom_length + (chrom_length + 59) // 60

    vcf_gz = out / "synthetic.vcf.gz"
    with open(vcf_gz, "wb") as fh:
        subprocess.run(["bgzip", "-c", str(vcf_plain)], check=True, stdout=fh)
    vcf_plain.unlink()
    subprocess.run(["tabix", "-f", "-p", "vcf", str(vcf_gz)], check=True)

    meta = out / "samples.meta.txt"
    with open(meta, "w") as fh:
        fh.write("code\tpopulation\tsex\n")
        fh.writelines(f"{name}\t{POPS[i // samples_per_pop]}\t{'F' if i % 2 else 'M'}\n" for i, name in enumerate(names))

    config = out / "dataset.yaml"
    config.write_text(yaml.safe_dump(_dataset_config(out, vcf_gz, fasta, meta, recombination_rate), sort_keys=False))
    return {"vcf": vcf_gz, "reference": fasta, "metadata": meta, "config": config, "dir": out,
            "uncallable_truth": out / "uncallable_truth.bed"}


def _dataset_config(out: Path, vcf: Path, fasta: Path, meta: Path, recombination_rate: float) -> dict:
    return {
        "dataset": {"name": "synthetic"},
        "paths": {"results": str(out / "results"), "scratch": str(out / "scratch")},
        "input": {
            "vcf": {"files": [str(vcf)], "sites": "all", "phased": True},
            "reference": str(fasta),
            "metadata": {"table": str(meta), "grouping_column": "population"},
        },
        "genome": {"chromosomes": {c: {"type": "autosome"} for c in CHROMS}},
        "species": {"mutation_rate": MUTATION_RATE, "recombination_rate": recombination_rate,
                    "generation_time": GENERATION_TIME},
        "analyses": [],
        "seed": 42,
    }


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--chrom-length", type=int, default=5_000_000)
    ap.add_argument("--recombination-rate", type=float, default=RECOMBINATION_RATE)
    a = ap.parse_args(argv)
    res = generate(a.out, a.seed, a.chrom_length, a.recombination_rate)
    print(f"synthetic dataset written to {res['dir']} (config: {res['config']})")


if __name__ == "__main__":
    main()
