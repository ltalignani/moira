"""CLI wrapper: python phasing.py --chrom CHROM ... (one SHAPEIT5 phase_common run)."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lib"))
from moira.phasing import main

if __name__ == "__main__":
    sys.exit(main())
