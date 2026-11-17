"""Helpers shared by the phasing tests: the SHAPEIT5 stand-in, an unphased copy
of a simulated raw VCF, and the genotypes of a stage."""
import gzip
import subprocess
from pathlib import Path

FAKE = Path(__file__).resolve().parent / "bin" / "fake_shapeit5"
CHROMS = ("chr1", "chr2", "chr3")


def sh(cmd: str) -> str:
    return subprocess.run(["bash", "-o", "pipefail", "-c", cmd], check=True, capture_output=True, text=True).stdout


def unphased_copy(src_vcf: Path, d: Path, missing_every: int | None = None):
    """`src_vcf` (simulated, true haplotypes) with every '|' turned into '/' and,
    with `missing_every`, every n-th call of a PASS record set missing. Returns
    the indexed copy, the (chrom, pos, sample index) set missing and the true
    genotypes of the PASS records {(chrom, pos): [GT per sample]}."""
    lines, missing, truth, k = [], set(), {}, 0
    with gzip.open(src_vcf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                lines.append(line)
                continue
            f = line.rstrip("\n").split("\t")
            if f[6] == "PASS":
                truth[(f[0], int(f[1]))] = [c.split(":")[0] for c in f[9:]]
            for i in range(9, len(f)):
                gt, sep, rest = f[i].partition(":")
                gt = gt.replace("|", "/")
                if missing_every and f[6] == "PASS" and "." not in gt:
                    k += 1
                    if k % missing_every == 0:
                        gt = "./."
                        missing.add((f[0], int(f[1]), i - 9))
                f[i] = gt + sep + rest
            lines.append("\t".join(f) + "\n")
    d.mkdir(parents=True, exist_ok=True)
    plain, vcf = d / "unphased.vcf", d / "unphased.vcf.gz"
    plain.write_text("".join(lines))
    sh(f"bgzip -c {plain} > {vcf} && tabix -f -p vcf {vcf}")
    plain.unlink()
    return vcf, missing, truth


def gts(bcf: Path) -> dict[int, list[str]]:
    """Genotypes per position of a single-chromosome stage."""
    out = sh(f"bcftools query -f '%POS[\\t%GT]\\n' {bcf}")
    return {int(r[0]): r[1:] for r in (line.split("\t") for line in out.splitlines())}
