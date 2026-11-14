"""CLI wrapper: python prep_input_check.py --config-json JSON --report F --samples F"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lib"))
from moira.inputcheck import main  # noqa: E402

if __name__ == "__main__":
    sys.exit(main())
