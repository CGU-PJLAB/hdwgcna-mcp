from pathlib import Path

from hdwgcna_mcp_app.models import AnalysisRequest
from hdwgcna_mcp_app.hdwgcna import HDWGCNA_DEFAULTS, HDWGCNAPlugin, hdwgcna_plugin
from hdwgcna_mcp_app.runners.hdwgcna import HDWGCNAStepResult


def test_hdwgcna_incomplete_prepare_data_request_needs_review(tmp_path: Path):
    normalized = hdwgcna_plugin.normalize_request(
        AnalysisRequest(
            analysis_type="hdwgcna",
            inputs={"step": "prepare_data", "output_dir": str(tmp_path / "out")},
        )
    )

    response = hdwgcna_plugin.run(normalized)

    assert response.status == "needs_review"
    assert response.executed is False
    assert "input_rds_path" in response.missing_required
    assert "group_name" in response.missing_required
    assert "dme_group_1" not in response.missing_required
    assert "dme_group_2" not in response.missing_required


def test_hdwgcna_defaults_are_recorded_only_when_applied(tmp_path: Path):
    normalized = hdwgcna_plugin.normalize_request(
        AnalysisRequest(
            analysis_type="hdwgcna",
            inputs={
                "step": "prepare_data",
                "input_rds_path": str(tmp_path / "input.rds"),
                "output_dir": str(tmp_path / "out"),
            },
            parameters={
                "wgcna_name": "Custom_WGCNA",
                "group_name": "Classical Mono",
            },
        )
    )

    assert normalized.values["wgcna_name"] == "Custom_WGCNA"
    assert "wgcna_name" not in normalized.defaults_applied
    assert normalized.defaults_applied["n_threads"] == HDWGCNA_DEFAULTS["n_threads"]


def test_hdwgcna_complete_prepare_data_executes_runner(tmp_path: Path):
    input_path = tmp_path / "input.rds"
    input_path.write_bytes(b"placeholder")

    class FakeRunner:
        def run_step(self, step, request):
            assert step == "prepare_data"
            return HDWGCNAStepResult(
                step=step,
                output_dir=request.output_dir,
                script_path=request.output_dir / "scripts" / "prepare_data.R",
                result_json_path=request.output_dir / "results" / "prepare_data_result.json",
                command=["Rscript", str(request.output_dir / "scripts" / "prepare_data.R")],
                state_rds_path=request.output_dir / "state" / "01_prepared.rds",
                artifacts=[],
            )

    plugin = HDWGCNAPlugin(runner=FakeRunner())
    normalized = plugin.normalize_request(
        AnalysisRequest(
            analysis_type="hdwgcna",
            inputs={
                "step": "prepare_data",
                "input_rds_path": str(input_path),
                "output_dir": str(tmp_path / "out"),
            },
            parameters={
                "group_name": "Classical Mono",
            },
            confirmed=True,
        )
    )

    response = plugin.run(normalized)

    assert response.status == "completed"
    assert response.executed is True
    assert response.payload["step"] == "prepare_data"


def test_hdwgcna_unknown_step_needs_review(tmp_path: Path):
    normalized = hdwgcna_plugin.normalize_request(
        AnalysisRequest(
            analysis_type="hdwgcna",
            inputs={"step": "missing", "output_dir": str(tmp_path / "out")},
        )
    )

    response = hdwgcna_plugin.run(normalized)

    assert response.status == "needs_review"
    assert "supported_step" in response.missing_required


def test_hdwgcna_complete_prepare_data_requires_confirmation_before_execution(tmp_path: Path):
    input_path = tmp_path / "input.rds"
    input_path.write_bytes(b"placeholder")

    class FakeRunner:
        def run_step(self, step, request):
            raise AssertionError("runner should not execute before confirmation")

    plugin = HDWGCNAPlugin(runner=FakeRunner())
    normalized = plugin.normalize_request(
        AnalysisRequest(
            analysis_type="hdwgcna",
            inputs={
                "step": "prepare_data",
                "input_rds_path": str(input_path),
                "output_dir": str(tmp_path / "out"),
            },
            parameters={
                "group_name": "Classical Mono",
            },
        )
    )

    response = plugin.run(normalized)

    assert response.status == "needs_review"
    assert response.executed is False
    assert response.missing_required == []
    assert response.confirmation_required is True
    assert "confirmed=true" in response.required_edits[0]
    assert response.confirmation_summary["analysis_type"] == "hdwgcna"
    assert response.confirmation_summary["values"]["step"] == "prepare_data"


def test_hdwgcna_group_inputs_are_not_defaulted(tmp_path: Path):
    normalized = hdwgcna_plugin.normalize_request(
        AnalysisRequest(
            analysis_type="hdwgcna",
            inputs={
                "step": "prepare_data",
                "input_rds_path": str(tmp_path / "input.rds"),
                "output_dir": str(tmp_path / "out"),
            },
        )
    )

    assert "group_name" not in normalized.defaults_applied
    assert "dme_group_1" not in normalized.defaults_applied
    assert "dme_group_2" not in normalized.defaults_applied

    response = hdwgcna_plugin.run(normalized)

    assert response.status == "needs_review"
    assert "group_name" in response.missing_required
    assert "dme_group_1" not in response.missing_required
    assert "dme_group_2" not in response.missing_required
