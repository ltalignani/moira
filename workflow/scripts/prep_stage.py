"""CLI wrapper: python prep_stage.py {subset|biallelic|...} ..."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lib"))
from moira.stages import main  # noqa: E402

if __name__ == "__main__":
    sys.exit(main())
