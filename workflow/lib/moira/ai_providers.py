"""AI providers of the AI report: where the request goes, how it is shaped and
how the answer is read. Keys come only from the environment (`key_env`), never
from the config, and go only over https (or to this machine)."""
from __future__ import annotations

import json
import urllib.error
import urllib.parse
import urllib.request

TIMEOUT_S = 300
LOCAL_HOSTS = {"localhost", "127.0.0.1", "::1"}


class Anthropic:
    name = "anthropic"
    key_env = "ANTHROPIC_API_KEY"
    default_model = "claude-sonnet-5-5"
    required: tuple[str, ...] = ()
    base_url = "https://api.anthropic.com"
    version = "2023-06-01"

    def url(self, ai: dict) -> str:
        return (ai.get("base_url") or self.base_url).rstrip("/") + "/v1/messages"

    def headers(self, key: str) -> dict:
        return {"x-api-key": key, "anthropic-version": self.version}

    def body(self, ai: dict, system: str, user: str) -> dict:
        return {"model": ai["model"], "max_tokens": ai["max_output_tokens"], "system": system,
                "messages": [{"role": "user", "content": user}]}

    def answer(self, data: dict) -> tuple[str, bool]:
        """(text, whether it is complete rather than cut at max_tokens)."""
        text = "".join(b.get("text") or "" for b in data.get("content") or [] if b.get("type") == "text")
        return text, data.get("stop_reason") != "max_tokens"


class Albert:
    """OpenAI-compatible service: the user sets the model and base URL (up to /v1)."""
    name = "albert"
    key_env = "ALBERT_API_KEY"
    default_model = None
    required = ("model", "base_url")

    def url(self, ai: dict) -> str:
        return ai["base_url"].rstrip("/") + "/chat/completions"

    def headers(self, key: str) -> dict:
        return {"Authorization": f"Bearer {key}"}

    def body(self, ai: dict, system: str, user: str) -> dict:
        return {"model": ai["model"], "max_tokens": ai["max_output_tokens"],
                "messages": [{"role": "system", "content": system}, {"role": "user", "content": user}]}

    def answer(self, data: dict) -> tuple[str, bool]:
        choice = (data.get("choices") or [{}])[0]
        return (choice.get("message") or {}).get("content") or "", choice.get("finish_reason") != "length"


PROVIDERS = {p.name: p for p in (Anthropic(), Albert())}


def base_url_problem(url: str) -> str | None:
    """Why the key may not be sent to `url` (None: it may)."""
    parts = urllib.parse.urlsplit(url)
    if parts.scheme == "https" or (parts.scheme == "http" and parts.hostname in LOCAL_HOSTS):
        return None
    return f"ai.base_url must be an https URL (plain http only to this machine), got {url!r}"


def call(ai: dict, body: dict, key: str) -> tuple[str, str]:
    """Send the request; returns (text, model that answered). An empty answer or
    one cut at max_output_tokens stops with a message (it is not a draft)."""
    p = PROVIDERS[ai["provider"]]
    url = p.url(ai)
    req = urllib.request.Request(url, data=json.dumps(body).encode(), method="POST",
                                 headers={**p.headers(key), "content-type": "application/json"})
    try:
        with urllib.request.urlopen(req, timeout=TIMEOUT_S) as resp:
            data = json.loads(resp.read())
    except urllib.error.HTTPError as exc:
        raise SystemExit(f"{p.name} answered HTTP {exc.code}: {exc.read().decode(errors='replace')[:2000]}")
    except urllib.error.URLError as exc:
        raise SystemExit(f"{p.name} could not be reached at {url}: {exc.reason}")
    text, complete = p.answer(data)
    if not complete:
        raise SystemExit(f"{p.name} cut the draft at ai.max_output_tokens ({body['max_tokens']}); raise it")
    if not text.strip():
        raise SystemExit(f"{p.name} answered with an empty text")
    return text, data.get("model") or body["model"]
