"""Genome-wide axis shared by the scan figures: the analysed chromosomes end to
end (lengths from the reference index), position in Mb, chromosome names as
ticks."""
from __future__ import annotations

from ..inputcheck import chromosome_lengths


class GenomeAxis:
    def __init__(self, cfg: dict, chroms: list[str]):
        lengths = chromosome_lengths(cfg)
        self.chroms = list(chroms)
        self.offsets, self.total = {}, 0
        for c in self.chroms:
            self.offsets[c] = self.total
            self.total += lengths[c]

    def mb(self, chrom: str, pos: float) -> float:
        """Position on the genome axis, in Mb."""
        return (self.offsets[chrom] + pos) / 1e6

    def finish(self, ax) -> None:
        ends = [self.offsets[c] for c in self.chroms[1:]] + [self.total]
        ax.set_xticks([(self.offsets[c] + e) / 2e6 for c, e in zip(self.chroms, ends)])
        ax.set_xticklabels(self.chroms)
        ax.set_xlim(0, self.total / 1e6)
        ax.set_xlabel("Genome position (chromosomes end to end)")


def shades(color: str) -> tuple[tuple, tuple]:
    """The colour and a lighter shade of it, alternated between chromosomes."""
    from matplotlib.colors import to_rgb

    base = to_rgb(color)
    return base, tuple(0.55 * c + 0.45 for c in base)
