"""CLI wrapper: python figures_colors.py colors --config-json J --samples F --out F"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lib"))
from moira.figures import main  # noqa: E402

if __name__ == "__main__":
    sys.exit(main())
