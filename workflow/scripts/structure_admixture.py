"""CLI wrapper: python structure_admixture.py {prepare|subset|run|gather|plot|pong-prepare|pong-align|pong-plot} ..."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lib"))
from moira.admixture import main

if __name__ == "__main__":
    sys.exit(main())
