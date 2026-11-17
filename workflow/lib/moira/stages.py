"""Data stages derived on demand from the raw VCF, and named filter profiles.

Stage chain (per chromosome, in the scratch directory):
  subset (samples kept, renamed to metadata codes, optional genotype filters)
   -> biallelic (PASS biallelic SNPs, polymorphic)   [shared]
   -> multiallelic (PASS SNPs incl. multiallelic, no indels / spanning alleles)
   -> profile/<name>: global mask, MAF and missingness filters, LD pruning
      and its formats (bcf, vcf.gz, zarr, plink)
   -> group/<group>/<masked|unmasked>/<biallelic|multiallelic>: per-group subsets
Haplotype stages, read only by the haplotype-based analyses, from one source:
  phased_vcf (input.phased_vcf: samples renamed and kept as for the raw VCF,
  reconciled with the raw biallelic stage, unphased calls set missing), or
  phased (Moira's phased stage, moira.phasing: the raw biallelic stage phased)
   -> <source>/group/<group>/<masked|unmasked>: per-group subsets (H12)
   -> <source>/profile/<name>: a filter profile and its vcf.gz, zarr (XP-EHH)
"""
from __future__ import annotations

import argparse
import itertools
import json
import shutil
import subprocess
import sys
from pathlib import Path

from .groups import apply_rename, read_rename
from .haplotypes import RECONCILE_COLUMNS, reconcile
from .inputcheck import index_counts
from .mask import mask_bed, read_samples
from .tables import concat_tsv, write_tsv

# variant types excluded from the multiallelic stage: indels, MNPs, spanning alleles (*), others
NON_SNP = "indels,mnps,bnd,other,overlap"
DEFAULT_PROFILE = {"maf": 0.0, "max_missing": 1.0, "ld": None, "mask": True}
PROFILE_DEFAULTS = {
    "default": {},
    "pca": {"maf": 0.05, "max_missing": 0.05, "ld": {"window": 500, "step": 200, "r2": 0.1}},
    "admixture": {"maf": 0.01, "ld": {"window": 500, "step": 500, "r2": 0.1}},
    "localpca": {"maf": 0.01},
    "fst": {},
    "doubletons": {},
    "panmixia": {},
    "xpehh": {},
    "windowed_fst_dxy": {},
    "baypass": {},
    "ld_decay": {"maf": 0.10},
}


def profile(cfg: dict, name: str) -> dict:
    """Named filter profile: built-in defaults overridden by config `filters`.
    `params.<name>.use_mask: false` (the per-analysis mask switch of the analysis
    the profile is named after) turns the profile's mask off."""
    out = {**DEFAULT_PROFILE, **PROFILE_DEFAULTS.get(name, {})}
    user = (cfg.get("filters") or {}).get(name, {})
    for k, v in user.items():
        if k == "ld" and isinstance(v, dict) and isinstance(out.get("ld"), dict):
            out["ld"] = {**out["ld"], **v}
        else:
            out[k] = v
    if ((cfg.get("params") or {}).get(name) or {}).get("use_mask") is False:
        out["mask"] = False
    return out


# ---- disk-space estimate ------------------------------------------------------
def disk_estimate(cfg: dict) -> int:
    """Rough bytes needed for derived stages: raw VCF size x factor (default 2)."""
    raw = sum(Path(f).stat().st_size for f in cfg["input"]["vcf"]["files"] if Path(f).exists())
    return int(raw * (cfg.get("resources") or {}).get("disk_estimate_factor", 2.0))


def free_bytes(path: Path) -> int:
    p = Path(path)
    while not p.exists():
        p = p.parent
    return shutil.disk_usage(p).free


def disk_warning(cfg: dict) -> str | None:
    need = disk_estimate(cfg)
    free = free_bytes(Path(cfg["paths"]["scratch"]))
    if need > free:
        return (f"Low disk space: derived stages are estimated at {need / 1e9:.1f} GB but only "
                f"{free / 1e9:.1f} GB are free in {cfg['paths']['scratch']}")
    return None


# ---- stage commands -----------------------------------------------------------
def _sh(cmd: str) -> None:
    subprocess.run(["bash", "-o", "pipefail", "-c", cmd], check=True)


def _q(x) -> str:
    import shlex
    return shlex.quote(str(x))


def regions_option(regions: list[dict] | None, bed: Path) -> str:
    """bcftools `-R <bed> ` restricting to a region set (the BED is written), or ""."""
    if not regions:
        return ""
    bed.write_text("".join(f"{r['chrom']}\t{r['start']}\t{r['end']}\n" for r in regions))
    return f"-R {_q(bed)} "


def _index(bcf: Path) -> None:
    _sh(f"bcftools index -f {_q(bcf)}")


def subset(cfg: dict, chrom: str, samples_tsv: Path, out: Path) -> None:
    files = [f for f in cfg["input"]["vcf"]["files"] if index_counts(Path(f)).get(chrom, 0) > 0]
    if len(files) != 1:
        raise SystemExit(f"{chrom} must be in exactly one raw VCF, found it in {len(files)}")
    rows = read_samples(samples_tsv)
    out.parent.mkdir(parents=True, exist_ok=True)
    names, rename = out.with_suffix(".names.txt"), out.with_suffix(".rename.tsv")
    names.write_text("".join(f"{v}\n" for v, _c, _g in rows))
    rename.write_text("".join(f"{v}\t{c}\n" for v, c, _g in rows))
    gf = cfg["input"].get("genotype_filters") or {}
    conds = [f"FMT/{tag}<{gf[key]}" for key, tag in (("min_dp", "DP"), ("min_gq", "GQ")) if gf.get(key) is not None]
    filt = f" | bcftools filter -S . -e {_q(' | '.join(conds))} -Ou" if conds else ""
    try:
        _sh(f"bcftools view -r {_q(chrom)} -S {_q(names)} -Ou {_q(files[0])} "
            f"| bcftools reheader -s {_q(rename)}{filt} | bcftools view -Ob -o {_q(out)}")
    finally:
        names.unlink(missing_ok=True)
        rename.unlink(missing_ok=True)
    _index(out)


def biallelic(src: Path, out: Path) -> None:
    out.parent.mkdir(parents=True, exist_ok=True)
    _sh(f"bcftools view -m2 -M2 -v snps -f 'PASS,.' -Ou {_q(src)} "
        f"| bcftools +fill-tags -Ou -- -t AN,AC "
        f"| bcftools view -i 'AC>0 && AC<AN' -Ob -o {_q(out)}")
    _index(out)


def multiallelic(src: Path, out: Path) -> None:
    out.parent.mkdir(parents=True, exist_ok=True)
    _sh(f"bcftools view -V {NON_SNP} -f 'PASS,.' -Ou {_q(src)} "
        f"| bcftools +fill-tags -Ou -- -t AN,AC "
        f"| bcftools view -i 'AC>0' -Ob -o {_q(out)}")
    _index(out)


def filtered(cfg: dict, name: str, chrom: str, src: Path, out: Path, masked: bool) -> None:
    """The profile's frequency and missingness filters, on the global mask when
    `masked` (decided by the rule from the profile and the analysis' use_mask)."""
    p = profile(cfg, name)
    out.parent.mkdir(parents=True, exist_ok=True)
    mask = f"-T {_q(mask_bed(cfg, 'global', chrom))} " if masked else ""
    _sh(f"bcftools view {mask}-Ou {_q(src)} "
        f"| bcftools +fill-tags -Ou -- -t AN,AC,MAF,F_MISSING "
        f"| bcftools view -i {_q(f'MAF>={float(p['maf'])} && F_MISSING<={float(p['max_missing'])}')} "
        f"-Ob -o {_q(out)}")


def finalize(cfg: dict, name: str, chrom: str, src: Path, out: Path) -> None:
    """LD pruning (plink2 --indep-pairwise window step r2) when the profile has `ld`."""
    ld = profile(cfg, name)["ld"]
    out.parent.mkdir(parents=True, exist_ok=True)
    if not ld:
        _sh(f"bcftools view -Ob -o {_q(out)} {_q(src)}")
    else:
        prefix = out.with_suffix(".prune")
        n = len(subprocess.run(["bcftools", "query", "-l", str(src)], capture_output=True,
                               text=True, check=True).stdout.split())
        bad_ld = ""
        if n < 50:  # plink2 refuses LD estimates from fewer than 50 samples unless told otherwise
            print(f"WARNING: only {n} samples: LD pruning estimates are unreliable", file=sys.stderr)
            bad_ld = "--bad-ld "
        _sh(f"plink2 --bcf {_q(src)} --allow-extra-chr --set-missing-var-ids '@:#' {bad_ld}"
            f"--indep-pairwise {ld['window']} {ld['step']} {ld['r2']} --out {_q(prefix)} > /dev/null")
        keep = Path(str(prefix) + ".prune.in")
        pos = out.with_suffix(".prune.pos")
        # plink2 renames chromosomes (chr1 -> 1): keep only the position and restore the contig name
        _sh(f"awk -F: -v c={_q(chrom)} '{{print c\"\\t\"$2}}' {_q(keep)} > {_q(pos)}")
        _sh(f"bcftools view -T {_q(pos)} -Ob -o {_q(out)} {_q(src)}")
        for f in out.parent.glob(out.stem + ".prune*"):
            f.unlink()
    _index(out)


def to_vcf(src: Path, out: Path) -> None:
    out.parent.mkdir(parents=True, exist_ok=True)
    _sh(f"bcftools view -Oz -o {_q(out)} {_q(src)} && tabix -f -p vcf {_q(out)}")


def to_zarr(src_vcf: Path, out: Path) -> None:
    import allel2
    if out.exists():
        shutil.rmtree(out)
    allel2.vcf_to_zarr(str(src_vcf), str(out),
                       fields=["variants/CHROM", "variants/POS", "variants/REF", "variants/ALT",
                               "calldata/GT", "samples"], alt_number=1, overwrite=True)


def to_plink(src: Path, prefix: Path) -> None:
    prefix.parent.mkdir(parents=True, exist_ok=True)
    _sh(f"plink2 --bcf {_q(src)} --allow-extra-chr --set-missing-var-ids '@:#' "
        f"--make-bed --out {_q(prefix)} > /dev/null")


def _samples(vcf: Path) -> list[str]:
    return subprocess.run(["bcftools", "query", "-l", str(vcf)], capture_output=True, text=True,
                          check=True).stdout.split()


def group_stage(cfg: dict, group: str, chrom: str, kind: str, masked: bool,
                samples_tsv: Path, src: Path, out: Path, present_only: bool = False) -> None:
    """The group's samples; with `present_only` (the phased stage, which may lack
    some, already warned at workflow start), only those `src` holds."""
    out.parent.mkdir(parents=True, exist_ok=True)
    names = out.with_suffix(".names.txt")
    members = [c for _v, c, g in read_samples(samples_tsv) if g == group]
    if present_only:
        present = set(_samples(src))
        members = [c for c in members if c in present]
    names.write_text("".join(f"{c}\n" for c in members))
    mask = f"-T {_q(mask_bed(cfg, group, chrom))} " if masked else ""
    if kind == "biallelic":
        sel = "-m2 -M2 -v snps -f 'PASS,.'"
        keep = "AC>0 && AC<AN"
    else:
        sel = f"-V {NON_SNP} -f 'PASS,.'"
        keep = "AC>0"
    try:
        _sh(f"bcftools view -S {_q(names)} {mask}{sel} -Ou {_q(src)} "
            f"| bcftools +fill-tags -Ou -- -t AN,AC | bcftools view -i {_q(keep)} -Ob -o {_q(out)}")
    finally:
        names.unlink(missing_ok=True)
    _index(out)


def _fields(lines):
    return (line.rstrip("\n").split("\t") for line in lines)


def _phased_call(gt_field: str, counts: dict) -> str:
    """The call with an unphased genotype ('/') set missing ('.|.'), counted
    unless already missing."""
    gt, sep, rest = gt_field.partition(":")
    if "/" not in gt:
        return gt_field
    if "." not in gt:
        counts["unphased_calls"] += 1
    return ".|." + sep + rest


def phased(cfg: dict, chrom: str, samples_tsv: Path, raw: Path, out: Path, counts_out: Path) -> None:
    """The phased VCF's records of `chrom` at the raw biallelic stage's sites with
    the same REF and ALT (FILTER set to PASS), samples renamed as for the raw VCF
    and restricted to those of the sample table; the counts by reason go to
    `counts_out` (moira.haplotypes.RECONCILE_COLUMNS)."""
    files = [f for f in cfg["input"]["phased_vcf"]["files"] if index_counts(Path(f)).get(chrom, 0) > 0]
    if len(files) != 1:
        raise SystemExit(f"{chrom} must be in exactly one phased VCF, found it in {len(files)}")
    names = _samples(Path(files[0]))
    code = apply_rename(names, read_rename(cfg))
    wanted = {c for _v, c, _g in read_samples(samples_tsv)}
    out.parent.mkdir(parents=True, exist_ok=True)
    names_txt, rename_tsv = out.with_suffix(".names.txt"), out.with_suffix(".rename.tsv")
    names_txt.write_text("".join(f"{n}\n" for n in names if code[n] in wanted))
    rename_tsv.write_text("".join(f"{n}\t{code[n]}\n" for n in names if code[n] in wanted))
    counts = {"unphased_calls": 0}
    read_cmd = (f"bcftools view -r {_q(chrom)} -S {_q(names_txt)} -Ou {_q(files[0])} "
                f"| bcftools reheader -s {_q(rename_tsv)} | bcftools view -Ov")
    with subprocess.Popen(["bash", "-o", "pipefail", "-c", read_cmd], stdout=subprocess.PIPE, text=True) as reader, \
            subprocess.Popen(["bcftools", "query", "-f", "%POS\t%REF\t%ALT\n", str(raw)], stdout=subprocess.PIPE,
                             text=True) as raw_sites, \
            subprocess.Popen(["bcftools", "view", "-Ob", "-o", str(out)], stdin=subprocess.PIPE, text=True) as writer:
        for line in reader.stdout:
            writer.stdin.write(line)
            if line.startswith("#CHROM"):
                break
        records, for_reconcile = itertools.tee(_fields(reader.stdout))
        sites = ((rec[1], rec[3], rec[4]) for rec in for_reconcile)  # POS, REF, ALT
        for keep, rec in zip(reconcile(sites, _fields(raw_sites.stdout), counts), records):
            if keep:
                rec[6] = "PASS"
                rec[9:] = [_phased_call(call, counts) for call in rec[9:]]
                writer.stdin.write("\t".join(rec) + "\n")
        writer.stdin.close()
    names_txt.unlink(missing_ok=True)
    rename_tsv.unlink(missing_ok=True)
    if reader.returncode or raw_sites.returncode or writer.returncode:
        raise SystemExit(f"phased stage of {chrom}: bcftools failed")
    _index(out)
    row = {"chrom": chrom, **counts}
    write_tsv(counts_out, RECONCILE_COLUMNS, [row])
    print(f"phased stage of {chrom} from {files[0]}: " + ", ".join(f"{k} {row[k]}" for k in RECONCILE_COLUMNS[1:]),
          file=sys.stderr)


def phased_profile(cfg: dict, name: str, chrom: str, src: Path, out: Path, masked: bool) -> None:
    """A filter profile of the phased stage, as an indexed vcf.gz."""
    filt, final = out.parent / f"{chrom}.filtered.bcf", out.parent / f"{chrom}.final.bcf"
    try:
        filtered(cfg, name, chrom, src, filt, masked)
        finalize(cfg, name, chrom, filt, final)
        to_vcf(final, out)
    finally:
        for f in (filt, final, Path(str(final) + ".csi")):
            f.unlink(missing_ok=True)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["subset", "biallelic", "multiallelic", "filtered", "finalize",
                                    "vcf", "zarr", "plink", "group", "phased", "phased-profile", "concat"])
    ap.add_argument("--config-json")
    ap.add_argument("--chrom")
    ap.add_argument("--profile")
    ap.add_argument("--group")
    ap.add_argument("--kind")
    ap.add_argument("--masked", default="masked")
    ap.add_argument("--present-only", action="store_true")
    ap.add_argument("--samples", type=Path)
    ap.add_argument("--src", type=Path)
    ap.add_argument("--raw", type=Path)
    ap.add_argument("--counts", type=Path)
    ap.add_argument("--parts", nargs="*", type=Path)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    cfg = json.loads(a.config_json) if a.config_json else {}
    if a.cmd == "subset":
        subset(cfg, a.chrom, a.samples, a.out)
    elif a.cmd == "biallelic":
        biallelic(a.src, a.out)
    elif a.cmd == "multiallelic":
        multiallelic(a.src, a.out)
    elif a.cmd == "filtered":
        filtered(cfg, a.profile, a.chrom, a.src, a.out, a.masked == "masked")
    elif a.cmd == "finalize":
        finalize(cfg, a.profile, a.chrom, a.src, a.out)
    elif a.cmd == "vcf":
        to_vcf(a.src, a.out)
    elif a.cmd == "zarr":
        to_zarr(a.src, a.out)
    elif a.cmd == "plink":
        to_plink(a.src, a.out)
    elif a.cmd == "group":
        group_stage(cfg, a.group, a.chrom, a.kind, a.masked == "masked", a.samples, a.src, a.out,
                    a.present_only)
    elif a.cmd == "phased":
        phased(cfg, a.chrom, a.samples, a.raw, a.out, a.counts)
    elif a.cmd == "phased-profile":
        phased_profile(cfg, a.profile, a.chrom, a.src, a.out, a.masked == "masked")
    elif a.cmd == "concat":
        concat_tsv(a.parts, a.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
