from pathlib import Path

from hdwgcna_mcp_app.runners.hdwgcna import HDWGCNAStepResult


def _fake_result(step: str, output_dir: Path) -> HDWGCNAStepResult:
    return HDWGCNAStepResult(
        step=step,
        output_dir=output_dir,
        script_path=output_dir / "scripts" / f"{step}.R",
        result_json_path=output_dir / "results" / f"{step}_result.json",
        command=["Rscript", str(output_dir / "scripts" / f"{step}.R")],
        state_rds_path=output_dir / "state" / f"{step}.rds" if step != "setup_environment" else None,
        artifacts=[],
    )


def test_hdwgcna_prepare_data_tool_uses_prepare_data_step(tmp_path: Path):
    from hdwgcna_mcp_app.server import run_hdwgcna_prepare_data_impl

    class FakeRunner:
        def run_step(self, step, request):
            assert step == "prepare_data"
            assert request.input_rds_path == (tmp_path / "input.rds").resolve()
            return _fake_result(step, request.output_dir)

    input_path = tmp_path / "input.rds"
    input_path.write_bytes(b"placeholder")

    response = run_hdwgcna_prepare_data_impl(
        input_rds_path=input_path,
        output_dir=tmp_path / "out",
        group_name="Classical Mono",
        confirmed=True,
        runner=FakeRunner(),
    )

    assert response["status"] == "completed"
    assert response["analysis_type"] == "hdwgcna"
    assert response["executed"] is True
    assert response["step"] == "prepare_data"


def test_setup_metacells_passes_grouping_limits_to_runner(tmp_path: Path):
    from hdwgcna_mcp_app.server import run_hdwgcna_setup_metacells_impl

    state_path = tmp_path / "prepared.rds"
    state_path.write_bytes(b"placeholder")

    class FakeRunner:
        def run_step(self, step, request):
            assert step == "setup_metacells"
            assert request.group_by == ["annotation", "Sample", "Assignment"]
            assert request.annotation_column == "annotation"
            assert request.ident_group == "Sample"
            assert request.min_cells == 35
            assert request.target_metacells == 250
            return _fake_result(step, request.output_dir)

    response = run_hdwgcna_setup_metacells_impl(
        state_rds_path=state_path,
        output_dir=tmp_path / "out",
        group_name="MHb-1",
        annotation_column="annotation",
        sample_column="Sample",
        condition_column="Assignment",
        group_by=["annotation", "Sample", "Assignment"],
        ident_group="Sample",
        min_cells=35,
        target_metacells=250,
        confirmed=True,
        runner=FakeRunner(),
    )
    assert response["status"] == "completed"


def test_hdwgcna_select_soft_power_tool_uses_select_step(tmp_path: Path):
    from hdwgcna_mcp_app.server import run_hdwgcna_select_soft_power_impl

    class FakeRunner:
        def run_step(self, step, request):
            assert step == "select_soft_power"
            assert request.r2_threshold == 0.85
            return HDWGCNAStepResult(
                step=step,
                output_dir=request.output_dir,
                script_path=request.output_dir / "scripts" / "select_soft_power.R",
                result_json_path=request.output_dir / "results" / "select_soft_power_result.json",
                command=["Rscript", str(request.output_dir / "scripts" / "select_soft_power.R")],
                state_rds_path=request.state_rds_path,
                summary={"selected_soft_power": 7},
            )

    response = run_hdwgcna_select_soft_power_impl(
        output_dir=tmp_path / "out",
        state_rds_path=tmp_path / "state.rds",
        group_name="Classical Mono",
        r2_threshold=0.85,
        confirmed=True,
        runner=FakeRunner(),
    )

    assert response["status"] == "completed"
    assert response["step"] == "select_soft_power"
    assert response["summary"] == {"selected_soft_power": 7}


def test_hdwgcna_state_step_requires_state_rds_path(tmp_path: Path):
    from hdwgcna_mcp_app.server import run_hdwgcna_select_soft_power_impl

    response = run_hdwgcna_select_soft_power_impl(
        output_dir=tmp_path / "out",
        group_name="Classical Mono",
    )

    assert response["status"] == "needs_review"
    assert response["analysis_type"] == "hdwgcna"
    assert "state_rds_path" in response["missing_required"]
    assert "previous hdWGCNA step" in " ".join(response["required_edits"])


def test_hdwgcna_state_step_rejects_blank_state_rds_path(tmp_path: Path):
    from hdwgcna_mcp_app.server import run_hdwgcna_select_soft_power_impl

    class FakeRunner:
        def run_step(self, step, request):
            raise AssertionError("runner should not be called when state_rds_path is blank")

    response = run_hdwgcna_select_soft_power_impl(
        output_dir=tmp_path / "out",
        state_rds_path="",
        group_name="Classical Mono",
        runner=FakeRunner(),
    )

    assert response["status"] == "needs_review"
    assert response["analysis_type"] == "hdwgcna"
    assert "state_rds_path" in response["missing_required"]


def test_prepare_hdwgcna_data_public_tool_accepts_request_model(monkeypatch, tmp_path: Path):
    from hdwgcna_mcp_app import server
    from hdwgcna_mcp_app.tool_schemas import HDWGCNAPrepareDataRequest

    calls = {}

    def fake_impl(**kwargs):
        calls.update(kwargs)
        return {"status": "completed", "analysis_type": "hdwgcna", "step": "prepare_data"}

    monkeypatch.setattr(server, "run_hdwgcna_prepare_data_impl", fake_impl)

    request = HDWGCNAPrepareDataRequest.model_validate(
        {
            "input_rds_path": str(tmp_path / "input.rds"),
            "output_dir": str(tmp_path / "out"),
            "group_name": "Classical Mono",
        }
    )

    response = server.prepare_hdwgcna_data(request)

    assert response["step"] == "prepare_data"
    assert calls["input_rds_path"] == str(tmp_path / "input.rds")


def test_construct_hdwgcna_network_public_tool_accepts_request_model(monkeypatch, tmp_path: Path):
    from hdwgcna_mcp_app import server
    from hdwgcna_mcp_app.tool_schemas import HDWGCNAStateStepRequest

    calls = {}

    def fake_impl(**kwargs):
        calls.update(kwargs)
        return {"status": "completed", "analysis_type": "hdwgcna", "step": "construct_network"}

    monkeypatch.setattr(server, "run_hdwgcna_construct_network_impl", fake_impl)

    request = HDWGCNAStateStepRequest.model_validate(
        {
            "output_dir": str(tmp_path / "out"),
            "state_rds_path": str(tmp_path / "state.rds"),
            "group_name": "Classical Mono",
            "soft_power": 9,
            "cor_type": "bicor",
        }
    )

    response = server.construct_hdwgcna_network(request)

    assert response["step"] == "construct_network"
    assert calls["soft_power"] == 9
    assert calls["cor_type"] == "bicor"
