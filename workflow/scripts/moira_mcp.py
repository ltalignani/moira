"""Moira MCP server over stdio: python moira_mcp.py --configfile CONFIG [LOCAL_CONFIG...]"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lib"))
from moira.mcp_server import main

if __name__ == "__main__":
    sys.exit(main())
