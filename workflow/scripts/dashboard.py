"""CLI wrapper: python dashboard.py --spec-json ... --report ... --colors ... --envs ... --out ..."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lib"))
from moira.dashboard import main

if __name__ == "__main__":
    sys.exit(main())
