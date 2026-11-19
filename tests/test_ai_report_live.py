"""AI report against the real provider: one small call. Excluded by default; runs
only with MOIRA_AI_LIVE=1 and a key, ANTHROPIC_API_KEY, or ALBERT_API_KEY otherwise
(with MOIRA_ALBERT_MODEL and MOIRA_ALBERT_BASE_URL)."""
import os

import pytest

from moira.ai_providers import PROVIDERS, call
from moira.ai_report import ai_cfg, request


def live_ai() -> dict | None:
    if os.environ.get("MOIRA_AI_LIVE") != "1":
        return None
    if os.environ.get("ANTHROPIC_API_KEY"):
        return {"provider": "anthropic"}
    if os.environ.get("ALBERT_API_KEY") and os.environ.get("MOIRA_ALBERT_MODEL") \
            and os.environ.get("MOIRA_ALBERT_BASE_URL"):
        return {"provider": "albert", "model": os.environ["MOIRA_ALBERT_MODEL"],
                "base_url": os.environ["MOIRA_ALBERT_BASE_URL"]}
    return None


AI = live_ai()
pytestmark = pytest.mark.skipif(AI is None, reason="live AI test: set MOIRA_AI_LIVE=1 and a provider key")


def test_the_provider_answers_a_small_request():
    ai = ai_cfg({"ai": {**AI, "max_output_tokens": 200}})
    content = {"category": "Diversity", "groups": ["group1", "group2"], "validation": None, "withheld": [],
               "analyses": [{"analysis": "fst", "title": "Fst", "settings": {}, "notes": [],
                             "tables": [{"name": "diversity/fst/fst.tsv", "columns": ["pair", "fst"],
                                         "rows": [["group1_vs_group2", "0.12"]]}]}]}
    text, model = call(ai, request(ai, content), os.environ[PROVIDERS[AI["provider"]].key_env])
    assert text.strip() and model
