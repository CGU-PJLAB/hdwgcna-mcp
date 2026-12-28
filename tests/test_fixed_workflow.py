"""R program, report text, job status and reruns."""
import json
import os
import re
import time
from pathlib import Path

import pytest
from fastmcp import Client

from hdwgcna_mcp_app import app
from hdwgcna_mcp_app.runners.hdwgcna import HDWGCNARunner, HDWGCNAStepRequest
from hdwgcna_mcp_app.runners.hdwgcna_report_maker import HDWGCNAReportRequest, HDWGCNAReportRunner, _plain_text
from hdwgcna_mcp_app.runners.history import outdated_steps
from hdwgcna_mcp_app.server import mcp

ATTACK = "Nine modules.\n\n```{r}\nfile.create('x')\n```\n`r 1+1`\n---\ntitle: other\n---\n<script>1</script>"


def test_report_text_has_no_active_characters() -> None:
    text = _plain_text(ATTACK)
    assert not re.search(r"[`{}\-]", text) and "<script" not in text and text.startswith("<p>Nine modules")


@pytest.mark.anyio
async def test_no_tool_accepts_another_r_program() -> None:
    async with Client(mcp) as client:
        assert "rscript_bin" not in json.dumps([t.model_dump(mode="json") for t in await client.list_tools()])


@pytest.mark.anyio
@pytest.mark.parametrize("ends", [True, False])
async def test_status_waits_for_the_job(tmp_path: Path, monkeypatch, ends: bool) -> None:
    import asyncio
    monkeypatch.setattr(app, "STATUS_WAIT_SECONDS", 2.0)
    job = "0" * 32
    path = tmp_path / "app_jobs" / f"{job}.json"
    app.write_status(path, {"job_id": job, "step": "module_network", "status": "running", "pid": os.getpid()})
    async with Client(mcp) as client:
        start = time.monotonic()
        call = asyncio.create_task(client.call_tool("get_hdwgcna_app_step_status", {"request": {"output_dir": str(tmp_path), "job_id": job}}))
        await asyncio.sleep(0.6)
        if ends:
            app.write_status(path, {"job_id": job, "step": "module_network", "status": "completed", "result": {}})
        status = (await call).structured_content["status"]
    assert status == ("completed" if ends else "running")
    assert (time.monotonic() - start < 1.9) == ends


def _runner(value: str, files: tuple[str, ...], fail: bool = False) -> HDWGCNARunner:
    def process(command, cwd):
        if fail:
            raise __import__("subprocess").CalledProcessError(1, command, stderr="stop")
        step = Path(command[1]).stem
        for name in files:
            (cwd / name).parent.mkdir(exist_ok=True)
            new = cwd / (name + ".new"); new.write_text(value); new.replace(cwd / name)
        (cwd / "results" / f"{step}_result.json").write_text(json.dumps({"step": step, "summary": {"v": value}, "artifacts": [{"path": str(cwd / n), "type": "x"} for n in files]}))
    return HDWGCNARunner(process)


def _step(tmp_path, step, value, files, **kw):
    time.sleep(0.01)
    return _runner(value, files, **kw).run_step(step, HDWGCNAStepRequest(output_dir=tmp_path, group_name="N", soft_power=7))


def test_rerun_keeps_the_old_files_and_marks_later_results(tmp_path: Path) -> None:
    _step(tmp_path, "test_soft_powers", "a", ("tables/soft_power_table.csv",))
    _step(tmp_path, "construct_network", "power7", ("state/04_network.rds", "plots/dendrogram.png"))
    _step(tmp_path, "module_connectivity", "power7", ("state/05.rds",))
    _step(tmp_path, "export_modules", "power7", ("tables/modules.csv",))
    _step(tmp_path, "enrichment_analysis", "power7", ("enrichr_plots/blue.pdf", "enrichr_plots/red.pdf"))
    assert outdated_steps(tmp_path) == [] and not (tmp_path / "history").exists()
    _step(tmp_path, "construct_network", "power9", ("state/04_network.rds", "plots/dendrogram.png"))
    old = next((tmp_path / "history").iterdir())
    assert (old / "state/04_network.rds").read_text() == "power7" and (tmp_path / "state/04_network.rds").read_text() == "power9"
    assert (old / "scripts/construct_network.R").is_file() and (old / "results/construct_network_result.json").is_file()
    assert outdated_steps(tmp_path) == ["module_connectivity", "export_modules", "enrichment_analysis"]

    captured = {}
    def render(command, cwd):
        captured["rmd"] = (cwd / "hdwgcna_report.Rmd").read_text(); (cwd / "hdwgcna_report.html").write_text("x")
    HDWGCNAReportRunner(render).run(HDWGCNAReportRequest(hdwgcna_output_dir=tmp_path, narration_markdown=ATTACK))
    assert "Steps to Run Again" in captured["rmd"] and "modules.csv" not in captured["rmd"] and "dendrogram.png" in captured["rmd"]
    assert "file.create(" not in captured["rmd"]

    _step(tmp_path, "module_connectivity", "power9", ("state/05.rds",))
    _step(tmp_path, "enrichment_analysis", "power9", ("enrichr_plots/blue.pdf",))
    assert outdated_steps(tmp_path) == ["export_modules"]
    assert not (tmp_path / "enrichr_plots/red.pdf").exists() and list(tmp_path.glob("history/*/enrichr_plots/red.pdf"))


def test_failed_rerun_leaves_the_old_output(tmp_path: Path) -> None:
    _step(tmp_path, "test_soft_powers", "a", ())
    _step(tmp_path, "construct_network", "power7", ("state/04_network.rds",))
    _step(tmp_path, "module_connectivity", "power7", ("state/05.rds",))
    with pytest.raises(RuntimeError):
        _step(tmp_path, "construct_network", "x", (), fail=True)
    assert (tmp_path / "state/04_network.rds").read_text() == "power7"
    assert outdated_steps(tmp_path) == ["module_connectivity"]
