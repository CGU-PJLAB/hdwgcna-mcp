"""The network is never built with a guessed soft power; every script states its seed and records its software."""
import json
from pathlib import Path

import pytest

import hdwgcna_mcp_app
from hdwgcna_mcp_app.runners.hdwgcna import HDWGCNA_STEPS, HDWGCNARunner, HDWGCNAStepRequest, render_hdwgcna_script
from hdwgcna_mcp_app.server import construct_hdwgcna_network, mcp
from hdwgcna_mcp_app.tool_schemas import HDWGCNAStateStepRequest


class NeverRuns:
    def run_step(self, step, request):
        raise AssertionError("must not run")


def _call(tmp_path: Path, **extra):
    tool = getattr(construct_hdwgcna_network, "fn", construct_hdwgcna_network)
    return tool(HDWGCNAStateStepRequest(output_dir=str(tmp_path), group_name="N", state_rds_path=str(tmp_path / "s.rds"), confirmed=True, **extra))


def _selected(tmp_path: Path, **summary):
    (tmp_path / "results").mkdir(exist_ok=True)
    (tmp_path / "results" / "select_soft_power_result.json").write_text(json.dumps({"summary": summary}))


def test_missing_power_returns_the_suggestion_and_asks(tmp_path: Path) -> None:
    _selected(tmp_path, selected_soft_power=5, selected_r2=0.8123, r2_threshold=0.8)
    response = _call(tmp_path)
    assert response["status"] == "needs_review" and response["missing_required"] == ["soft_power"]
    assert "Suggested soft_power: 5" in response["required_edits"][0] and "R² >= 0.8" in response["required_edits"][0]


def test_missing_power_says_when_threshold_was_not_reached(tmp_path: Path) -> None:
    _selected(tmp_path, selected_soft_power=30, selected_r2=0.6, r2_threshold=0.8)
    assert "no tested power reached" in _call(tmp_path)["required_edits"][0]


def test_missing_power_without_selection(tmp_path: Path) -> None:
    assert "Run select_hdwgcna_soft_power first" in _call(tmp_path)["required_edits"][0]


def test_runner_refuses_network_without_power(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="soft_power is required"):
        HDWGCNARunner().run_step("construct_network", HDWGCNAStepRequest(output_dir=tmp_path, group_name="N"))


@pytest.mark.parametrize("step", HDWGCNA_STEPS)
def test_every_script_has_seed_and_software(step: str, tmp_path: Path) -> None:
    script = render_hdwgcna_script(step, HDWGCNAStepRequest(output_dir=tmp_path, group_name="N", soft_power=7), tmp_path / "r.json")
    assert "set.seed(random_seed)" in script and "software = software" in script
    assert f'app_version <- "{hdwgcna_mcp_app.__version__}"' in script


def test_one_version_everywhere() -> None:
    project = (Path(__file__).parents[1] / "pyproject.toml").read_text()
    assert f'version = "{hdwgcna_mcp_app.__version__}"' in project and mcp.version == hdwgcna_mcp_app.__version__
