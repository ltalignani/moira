"""CLI wrapper: python selection_h12.py {scan|gather|plot} ..."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lib"))
from moira.h12 import main

if __name__ == "__main__":
    sys.exit(main())
