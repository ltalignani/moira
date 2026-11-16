"""CLI wrapper: python demography_stairway.py {install|spectrum|train|gather|plot} ..."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lib"))
from moira.stairway import main

if __name__ == "__main__":
    sys.exit(main())
