"""AI report (optional module `ai_report`) through the workflow on the synthetic
dataset. The provider is a local fake HTTP server answering like the Anthropic or
Albert API (ai.base_url points to it), so the real client runs and no real API is
called."""
import json
import re
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

import pytest
import yaml

from moira.groups import read_table

KEY = "sk-ant-test-not-a-real-key-0123456789"
FAKE_TEXT = "Fake draft: the groups differ (Fst 0.1)."
TRUNCATED_BELOW = 50  # the fake cuts drafts asked with fewer output tokens


class FakeProvider:
    def __init__(self):
        self.requests = []
        fake = self

        class Handler(BaseHTTPRequestHandler):
            def do_POST(self):
                body = json.loads(self.rfile.read(int(self.headers["content-length"])))
                fake.requests.append({"path": self.path, "headers": {k.lower(): v for k, v in self.headers.items()}, "body": body})
                if self.path.endswith("/v1/messages"):
                    # a small budget cuts the draft, as the real API does
                    answer = {"model": "fake-claude", "content": [{"type": "text", "text": FAKE_TEXT}],
                              "stop_reason": "max_tokens" if body["max_tokens"] < TRUNCATED_BELOW else "end_turn"}
                else:
                    answer = {"model": "fake-albert", "choices": [{"message": {"content": FAKE_TEXT}}]}
                data = json.dumps(answer).encode()
                self.send_response(200)
                self.send_header("content-type", "application/json")
                self.send_header("content-length", str(len(data)))
                self.end_headers()
                self.wfile.write(data)

            def log_message(self, *args):
                pass

        self.server = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
        self.url = f"http://127.0.0.1:{self.server.server_address[1]}"
        threading.Thread(target=self.server.serve_forever, daemon=True).start()


@pytest.fixture(scope="module")
def provider():
    fake = FakeProvider()
    yield fake
    fake.server.shutdown()


def make_cfg(tmp_path, synthetic, ai, analyses=("pca", "fst", "ai_report")):
    cfg = yaml.safe_load(synthetic["config"].read_text())
    cfg["paths"] = {"results": str(tmp_path / "r"), "scratch": str(tmp_path / "s")}
    cfg["analyses"] = list(analyses)
    cfg["filters"] = {"pca": {"ld": None}}  # the synthetic genome is too small for LD pruning
    cfg["params"] = {"fst": {"block_variants": 50}}
    cfg["figures"] = {"dpi": 72}
    cfg["ai"] = ai
    tmp_path.mkdir(parents=True, exist_ok=True)
    p = tmp_path / "cfg.yaml"
    p.write_text(yaml.safe_dump(cfg))
    return cfg, p


def results(cfg) -> Path:
    return Path(cfg["paths"]["results"]) / cfg["dataset"]["name"]


@pytest.fixture(scope="module")
def drafted(run_snakemake, synthetic, tmp_path_factory, provider):
    cfg, p = make_cfg(tmp_path_factory.mktemp("ai_report"), synthetic,
                      {"provider": "anthropic", "base_url": provider.url, "max_output_tokens": 500})
    res = run_snakemake(p, env={"ANTHROPIC_API_KEY": KEY})
    assert res.returncode == 0, res.stdout + res.stderr
    return cfg, p


def test_each_category_gets_a_draft_marked_ai_generated_with_its_provenance(drafted):
    cfg, _ = drafted
    report = results(cfg) / "ai_report"
    for cat, title in (("structure", "Structure"), ("diversity", "Diversity")):
        text = (report / f"{cat}.md").read_text()
        assert text.startswith(f"# AI-generated draft: {title}\n")
        assert "AI-generated draft, not reviewed" in text and FAKE_TEXT in text
        prov = json.loads((report / f"{cat}.provenance.json").read_text())
        assert prov["provider"] == "anthropic" and prov["model"] == "fake-claude"
        assert prov["requested_model"] == "claude-sonnet-5-5" and prov["prompt_version"] == "1"
        assert re.fullmatch(r"sha256:[0-9a-f]{64}", prov["input_hash"])
        assert re.fullmatch(r"\d{4}-\d\d-\d\dT\d\d:\d\d:\d\d\+00:00", prov["timestamp"])
    assert sorted(f.name for f in report.iterdir()) == sorted(
        f"{c}.{x}" for c in ("structure", "diversity") for x in ("md", "provenance.json", "request.json"))


def test_the_provider_receives_exactly_the_saved_request_and_only_aggregates(drafted, provider, synthetic):
    cfg, _ = drafted
    report = results(cfg) / "ai_report"
    sent = [r for r in provider.requests if r["headers"].get("x-api-key") == KEY]
    assert len(sent) == 2 and all(r["path"] == "/v1/messages" for r in sent)
    saved = [json.loads((report / f"{c}.request.json").read_text()) for c in ("structure", "diversity")]
    assert sorted(json.dumps(r["body"], sort_keys=True) for r in sent) == sorted(
        json.dumps(s, sort_keys=True) for s in saved)
    assert all(r["body"]["max_tokens"] == 500 for r in sent)
    text = json.dumps([r["body"] for r in sent])
    codes = [r["code"] for r in read_table(cfg["input"]["metadata"]["table"])]
    assert not [c for c in codes if c in text]
    assert not [g for g in ("popA", "popB", "popC") if g in text]
    structure = json.loads(saved[0]["messages"][0]["content"].split("\n\n", 1)[1])
    assert {"name": "structure/pca/pca_coords.tsv", "reason": "per-sample table (holds sample identifiers)"} \
        in structure["withheld"]


def test_the_key_is_written_nowhere(drafted):
    cfg, _ = drafted
    for root in (Path(cfg["paths"]["results"]), Path(cfg["paths"]["scratch"])):
        for f in root.rglob("*"):
            if f.is_file():
                assert KEY.encode() not in f.read_bytes(), f


def test_the_dashboard_shows_each_draft_labelled_with_its_provenance(drafted, run_snakemake):
    cfg, p = drafted
    # an optional source: a page built before the drafts existed is rebuilt by the next run
    res = run_snakemake(p, env={"ANTHROPIC_API_KEY": KEY})
    assert res.returncode == 0, res.stdout + res.stderr
    page = (results(cfg) / "dashboard.html").read_text()
    for cat in ("structure", "diversity"):
        section = page.split(f'<section id="ai-{cat}">', 1)[1].split("</section>", 1)[0]
        assert '<span class="ai-label">AI-generated draft</span>' in section
        assert "input_hash" in section and "fake-claude" in section and FAKE_TEXT in section


def test_a_forced_rerun_with_the_same_request_calls_nothing_unless_regenerate(drafted, provider, run_snakemake):
    cfg, p = drafted
    before = len(provider.requests)
    res = run_snakemake(p, "--forcerun", "ai_report_draft", env={"ANTHROPIC_API_KEY": KEY})
    assert res.returncode == 0, res.stdout + res.stderr
    assert len(provider.requests) == before
    cfg["ai"]["regenerate"] = True
    p.write_text(yaml.safe_dump(cfg))
    res = run_snakemake(p, env={"ANTHROPIC_API_KEY": KEY})  # a changed parameter reruns the drafts
    assert res.returncode == 0, res.stdout + res.stderr
    assert len(provider.requests) == before + 2


def test_without_a_key_the_module_is_disabled_and_the_run_goes_on(run_snakemake, synthetic, tmp_path):
    _cfg, p = make_cfg(tmp_path, synthetic, {"provider": "anthropic"})
    res = run_snakemake(p, "--dry-run", env={"ANTHROPIC_API_KEY": None})
    out = res.stdout + res.stderr
    assert res.returncode == 0, out
    assert "ai_report: ANTHROPIC_API_KEY is not set; the AI report is disabled" in out
    assert "ai_report_draft" not in out and "diversity_fst" in out


def test_a_dry_run_prints_and_saves_the_request_and_calls_nothing(run_snakemake, synthetic, tmp_path, provider):
    before = len(provider.requests)
    cfg, p = make_cfg(tmp_path, synthetic, {"provider": "anthropic", "base_url": provider.url, "dry_run": True},
                      analyses=("fst", "ai_report"))
    res = run_snakemake(p, env={"ANTHROPIC_API_KEY": None})
    assert res.returncode == 0, res.stdout + res.stderr
    assert len(provider.requests) == before
    report = results(cfg) / "ai_report"
    assert sorted(f.name for f in report.iterdir()) == ["diversity.request.json"]
    body = json.loads((report / "diversity.request.json").read_text())
    assert f"would be sent to anthropic at {provider.url}/v1/messages:" in res.stdout
    assert json.dumps(body, indent=1, ensure_ascii=False) in res.stdout
    assert "diversity/fst/fst.tsv" in body["messages"][0]["content"]


def test_max_calls_limits_the_drafts_in_report_order(run_snakemake, synthetic, tmp_path):
    _cfg, p = make_cfg(tmp_path, synthetic, {"provider": "anthropic", "max_calls": 1})
    res = run_snakemake(p, "--dry-run", env={"ANTHROPIC_API_KEY": KEY})
    out = res.stdout + res.stderr
    assert res.returncode == 0, out
    assert "ai_report: ai.max_calls (1) reached; no draft for diversity" in out
    assert "ai_report/structure.md" in out and "ai_report/diversity.md" not in out


def test_albert_needs_a_model_and_a_base_url(run_snakemake, synthetic, tmp_path):
    _cfg, p = make_cfg(tmp_path, synthetic, {"provider": "albert"})
    res = run_snakemake(p, "--dry-run", env={"ALBERT_API_KEY": KEY})
    assert res.returncode != 0
    assert "the albert provider needs ai.model and ai.base_url" in res.stdout + res.stderr


def test_albert_is_called_as_an_openai_compatible_service(run_snakemake, synthetic, tmp_path, provider):
    cfg, p = make_cfg(tmp_path, synthetic, {"provider": "albert", "model": "albert-large",
                                            "base_url": provider.url + "/v1"}, analyses=("fst", "ai_report"))
    res = run_snakemake(p, env={"ALBERT_API_KEY": KEY, "ANTHROPIC_API_KEY": None})
    assert res.returncode == 0, res.stdout + res.stderr
    call = provider.requests[-1]
    assert call["path"] == "/v1/chat/completions" and call["headers"]["authorization"] == f"Bearer {KEY}"
    assert [m["role"] for m in call["body"]["messages"]] == ["system", "user"]
    assert call["body"]["model"] == "albert-large"
    prov = json.loads((results(cfg) / "ai_report" / "diversity.provenance.json").read_text())
    assert prov["provider"] == "albert" and prov["model"] == "fake-albert"


def test_a_draft_cut_at_the_token_budget_fails_and_is_not_kept(run_snakemake, synthetic, tmp_path, provider):
    cfg, p = make_cfg(tmp_path, synthetic, {"provider": "anthropic", "base_url": provider.url,
                                            "max_output_tokens": TRUNCATED_BELOW - 1}, analyses=("fst", "ai_report"))
    res = run_snakemake(p, env={"ANTHROPIC_API_KEY": KEY})
    assert res.returncode != 0
    log = (results(cfg) / "logs" / "ai_report_draft" / "diversity.log").read_text()
    assert "cut the draft at ai.max_output_tokens (49); raise it" in log
    assert not (results(cfg) / "ai_report" / "diversity.md").exists()
    assert not list((Path(cfg["paths"]["scratch"])).rglob("ai_cache/*.json"))


def test_the_key_is_sent_over_https_only(run_snakemake, synthetic, tmp_path):
    _cfg, p = make_cfg(tmp_path, synthetic, {"provider": "anthropic", "base_url": "http://proxy.example.org"})
    res = run_snakemake(p, "--dry-run", env={"ANTHROPIC_API_KEY": KEY})
    assert res.returncode != 0
    assert "ai.base_url must be an https URL (plain http only to this machine)" in res.stdout + res.stderr
