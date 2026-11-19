"""CLI wrapper: python ai_report.py --spec-json ... (AI draft of one analysis category)"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lib"))
from moira.ai_report import main

if __name__ == "__main__":
    sys.exit(main())
