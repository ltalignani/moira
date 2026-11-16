"""CLI wrapper: python selection_windowed_fst_dxy.py {compute|gather|plot} ..."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lib"))
from moira.windowed_fst_dxy import main

if __name__ == "__main__":
    sys.exit(main())
