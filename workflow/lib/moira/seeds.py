"""Seeds of random steps, all derived from the one global seed of the config."""
from __future__ import annotations

import hashlib

DEFAULT_SEED = 42


def global_seed(cfg: dict) -> int:
    return int(cfg.get("seed", DEFAULT_SEED))


def derive_seed(seed: int, *parts) -> int:
    """Deterministic seed in [1, 2**31 - 1] for one random step, e.g.
    derive_seed(seed, "admixture", subset, k, replicate)."""
    text = ":".join(str(p) for p in (seed, *parts))
    return int.from_bytes(hashlib.sha256(text.encode()).digest()[:8], "big") % (2**31 - 1) + 1
