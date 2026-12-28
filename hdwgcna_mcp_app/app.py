"""Register the hdWGCNA MCP App entry tool and UI resource.

The analysis tools stay in ``hdwgcna_mcp_app.server``. This module links
the entry tool to the built UI resource, with a source HTML fallback for
local development.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Literal
import base64
import csv
import json
import math
import os
import subprocess
import sys
import tempfile
import time
from urllib.request import Request, urlopen
from datetime import datetime, timezone
from uuid import UUID, uuid4

from fastmcp import FastMCP
from pydantic import BaseModel, ConfigDict, Field

from hdwgcna_mcp_app.runners.hdwgcna import read_script_settings
from hdwgcna_mcp_app.tool_schemas import HDWGCNABaseRequest
from hdwgcna_mcp_app.app_job_worker import write_status
from hdwgcna_mcp_app.inspection import inspect_hdwgcna


APP_RESOURCE_URI = "ui://hdwgcna-mcp-app/v2/index.html"
APP_MIME_TYPE = "text/html;profile=mcp-app"
BUILT_HTML_PATH = Path(__file__).parent / "view" / "dist" / "index.html"
SOURCE_HTML_PATH = Path(__file__).parents[1] / "src" / "view" / "index.html"

_PENDING_VIEW = """<!doctype html>
<html lang="en">
<head><meta charset="utf-8"><title>hdWGCNA</title></head>
<body><main><h1>hdWGCNA</h1><p>The interactive analysis view is being designed.</p></main></body>
</html>"""

APP_PLOTS = {
    "metacell": "metacell_distribution.png",
    "metacell_counts": "metacell_counts.png",
    "soft_power": "soft_power.png",
    "dendrogram": "dendrogram.png",
    "kme": "kme_distributions.png",
    "module_activity": "module_eigengene_umap.png",
    "correlogram": "module_correlogram.png",
    "module_scores": "module_scores_umap.png",
    "hub_network": "hub_gene_network.png",
    "gene_umap": "gene_network_umap.png",
}


class HDWGCNAAppStepRequest(BaseModel):
    model_config = ConfigDict(extra="forbid")
    step: str
    output_dir: str
    input_rds_path: str | None = None
    state_rds_path: str | None = None
    settings: dict[str, Any] = Field(default_factory=dict)


class HDWGCNAAppPlotRequest(BaseModel):
    model_config = ConfigDict(extra="forbid")
    output_dir: str
    plot_kind: Literal["metacell", "metacell_counts", "soft_power", "dendrogram", "kme", "module_activity", "correlogram", "module_scores", "hub_network", "gene_umap"]


class HDWGCNAAppEnrichmentPlotRequest(BaseModel):
    model_config = ConfigDict(extra="forbid")
    output_dir: str
    filename: str
    database: str | None = None


def _enrichment_databases(output_dir: Path) -> list[str]:
    """Preserve the table order used by EnrichrBarPlot for its PDF pages."""
    table = output_dir / "tables" / "enrichment.csv"
    if not table.is_file():
        # Existing runs may still use the former cell-type-specific filename.
        table = output_dir / "tables" / "monocyte_enrichment.csv"
    if not table.is_file():
        return []
    with table.open(newline="", encoding="utf-8-sig") as source:
        rows = csv.DictReader(source)
        if not rows.fieldnames or "db" not in rows.fieldnames:
            return []
        return list(dict.fromkeys(row["db"] for row in rows if row.get("db")))


def _enrichment_dotplot_data(output_dir: Path) -> dict[str, Any]:
    """Read saved enrichment and GetModules tables; never execute analysis or R."""
    source = output_dir / "tables" / "enrichment.csv"
    if not source.is_file():
        source = output_dir / "tables" / "monocyte_enrichment.csv"
    if not source.is_file():
        return {"status": "empty", "rows": [], "modules": [], "message": "No saved enrichment results. Run enrichment analysis first."}
    if not source.resolve().is_relative_to(output_dir.resolve()):
        raise ValueError("Enrichment table is outside the selected output folder")
    rows: list[dict[str, Any]] = []
    skipped = 0
    with source.open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream)
        fields = set(reader.fieldnames or [])
        enrichr = {"Term", "Adjusted.P.value", "Combined.Score"} <= fields
        cluster = {"Description", "p.adjust", "GeneRatio"} <= fields
        module_key = "module" if "module" in fields else "Module"
        database_key = next((key for key in ("db", "database", "Database") if key in fields), None)
        if module_key not in fields or not (enrichr or cluster):
            return {"status": "invalid", "rows": [], "modules": [], "message": "Saved enrichment table needs module and either Enrichr (Term, Adjusted.P.value, Combined.Score) or clusterProfiler (Description, p.adjust, GeneRatio) columns."}
        for row in reader:
            try:
                adjusted_p = float(row["Adjusted.P.value" if enrichr else "p.adjust"])
                module = row[module_key].strip()
                pathway = row["Term" if enrichr else "Description"].strip()
                database = (row.get(database_key) or "").strip() if database_key else ""
                combined_score = float(row["Combined.Score"]) if enrichr else None
                gene_ratio = None
                if enrichr:
                    if not math.isfinite(combined_score) or combined_score <= 0:
                        raise ValueError("Invalid Combined.Score")
                else:
                    numerator, denominator = map(float, row["GeneRatio"].split("/"))
                    gene_ratio = numerator / denominator
                    if not math.isfinite(gene_ratio) or numerator <= 0 or denominator <= 0 or gene_ratio > 1:
                        raise ValueError("Invalid GeneRatio")
                if not math.isfinite(adjusted_p) or not 0 <= adjusted_p <= 1 or not module or not pathway:
                    raise ValueError("Invalid enrichment row")
            except (ValueError, TypeError, AttributeError, ZeroDivisionError):
                skipped += 1
                continue
            rows.append({"module": module, "pathway": pathway, "database": database, "padj": adjusted_p,
                         "source": "enrichr" if enrichr else "clusterProfiler", "combinedScore": combined_score, "geneRatio": gene_ratio})
    # GetModules export retains the workflow's module order and original colors.
    modules: dict[str, str] = {}
    for name in ("modules.csv", "monocyte_modules.csv"):
        table = output_dir / "tables" / name
        if table.is_file() and table.resolve().is_relative_to(output_dir.resolve()):
            with table.open(newline="", encoding="utf-8-sig") as stream:
                for row in csv.DictReader(stream):
                    module = (row.get("module") or "").strip()
                    if module and module not in modules:
                        modules[module] = (row.get("color") or module).strip()
            break
    observed = dict.fromkeys(row["module"] for row in rows)
    module_info = [{"name": name, "color": color} for name, color in modules.items() if name in observed]
    module_info += [{"name": name, "color": name} for name in observed if name not in modules]
    return {"status": "available" if rows else "empty", "rows": rows, "modules": module_info, "skipped_rows": skipped,
            "message": "" if rows else "No plottable enrichment results: adjusted P values and enrichment scores must be valid.", "source_path": str(source)}


class HDWGCNAAppOutputRequest(BaseModel):
    model_config = ConfigDict(extra="forbid")
    output_dir: str
    include_dotplot_data: bool = False
    selected_module: str | None = None


STATUS_WAIT_SECONDS = 15.0


class HDWGCNAAppJobStatusRequest(BaseModel):
    model_config = ConfigDict(extra="forbid")
    output_dir: str
    job_id: str


class HDWGCNAAppResumeRequest(BaseModel):
    model_config = ConfigDict(extra="forbid")
    input_rds_path: str
    output_dir: str


_SAVED_SETTINGS = {
    "sample_column", "annotation_column", "condition_column", "group_name",
    "reduction", "umap_reduction", "assay_name", "gene_select", "fraction",
    "metacell_k", "max_shared", "min_cells", "target_metacells",
    "network_type", "tom_type", "cor_type", "soft_power", "r2_threshold",
    "min_module_size", "merge_cut_height", "n_hubs", "n_other", "edge_prop",
    "module_umap_edge_prop", "module_umap_label_hubs", "module_score_method",
    "module_score_n_genes", "enrichr_max_genes", "enrichr_n_terms",
    "enrichr_dbs",
    "group_by", "ident_group", "wgcna_name",
}

_APP_STAGE_STEPS = {
    "prepare": ("setup_environment", "prepare_data", "setup_metacells"),
    "test_power": ("test_soft_powers",),
    "build_network": ("select_soft_power", "construct_network"),
    "modules": ("module_connectivity", "export_modules", "export_hub_genes", "plot_kmes", "plot_module_activity_umap", "plot_module_correlogram", "compute_module_scores", "plot_hub_gene_network", "plot_gene_network_umap"),
    "downstream": ("enrichment_analysis", "save_results"),
}
_APP_STEPS = tuple(step for steps in _APP_STAGE_STEPS.values() for step in steps)


def load_saved_hdwgcna_progress(request: HDWGCNAAppResumeRequest) -> dict[str, Any]:
    """Restore completed App stages using their persisted RDS checkpoints."""
    directory = Path(request.output_dir).expanduser().resolve()
    prepare_script = directory / "scripts" / "prepare_data.R"
    if not prepare_script.is_file():
        return {"status": "unavailable", "reason": "No completed analysis was found in this output folder."}
    saved_input = read_script_settings(prepare_script, {"input_rds_path"}).get("input_rds_path")
    if not isinstance(saved_input, str) or Path(saved_input).expanduser().resolve() != Path(request.input_rds_path).expanduser().resolve():
        return {"status": "unavailable", "reason": "The saved analysis used a different Seurat data file."}

    inspection_path = directory / "dataset_inspection" / "dataset_exploration.json"
    if not inspection_path.is_file():
        return {"status": "unavailable", "reason": "Saved metadata inspection is missing. Inspect the data before resuming."}
    inspection = json.loads(inspection_path.read_text(encoding="utf-8"))
    stages: dict[str, dict[str, Any]] = {}
    partial_stage: str | None = None
    partial: dict[str, Any] | None = None
    current_state: str | None = None
    last_result_time = 0.0
    latest_step: str | None = None
    module_core_time = 0.0
    legacy_module_state: str | None = None
    legacy_plot_time = 0.0
    step_reports: list[dict[str, Any]] = []
    for stage, steps in _APP_STAGE_STEPS.items():
        # Seven-section runs generated network plots after enrichment. Their final
        # object already contains both; retain it while restoring the older tables.
        if stage == "downstream" and legacy_module_state:
            last_result_time = module_core_time
        completed_steps: list[str] = []
        artifacts: list[dict[str, Any]] = []
        for step in steps:
            result_path = directory / "results" / f"{step}_result.json"
            script_path = directory / "scripts" / f"{step}.R"
            if not result_path.is_file() or not script_path.is_file():
                break
            result_time = result_path.stat().st_mtime
            # A newer script or an earlier step rerun makes later results stale.
            required_time = max(last_result_time, legacy_plot_time) if step == "save_results" else last_result_time
            if script_path.stat().st_mtime > result_time or result_time < required_time:
                break
            result = json.loads(result_path.read_text(encoding="utf-8"))
            state = result.get("state_rds_path")
            if state is not None:
                if not isinstance(state, str):
                    break
                state_path = Path(state).expanduser().resolve()
                if not state_path.is_relative_to(directory) or not state_path.is_file():
                    break
                current_state = (legacy_module_state if stage == "downstream" and result_time < legacy_plot_time
                                 else str(state_path))
                if step == "plot_gene_network_umap" and state_path.name == "analyzed_hdwgcna_seurat.rds":
                    legacy_module_state = str(state_path)
                    legacy_plot_time = result_time
            elif step != "setup_environment" and current_state is None:
                break
            artifacts.extend(item for item in result.get("artifacts", [])
                             if isinstance(item, dict) and isinstance(item.get("path"), str)
                             and Path(item["path"]).expanduser().resolve().is_relative_to(directory))
            output_files = [str(path) for path in (script_path, result_path, result_path.with_name(f"{step}.log")) if path.is_file()]
            step_reports.append({"step": step, "summary": result.get("summary", {}), "outputs": output_files})
            completed_steps.append(step)
            last_result_time = result_time
            if step == "compute_module_scores":
                module_core_time = result_time
            latest_step = step
        if len(completed_steps) != len(steps):
            if completed_steps and current_state:
                partial_stage = stage
                partial = {"completed_steps": completed_steps, "state_rds_path": current_state, "artifacts": list({item["path"]: item for item in artifacts}.values())}
            break
        if current_state:
            stages[stage] = {"state_rds_path": current_state, "artifacts": list({item["path"]: item for item in artifacts}.values())}
    if not stages:
        return {"status": "unavailable", "reason": "No completed metacell checkpoint was found in this output folder."}
    assert latest_step is not None
    settings = read_script_settings(directory / "scripts" / f"{latest_step}.R", _SAVED_SETTINGS)
    settings.pop("input_rds_path", None)
    from hdwgcna_mcp_app.module_exploration import saved_selection, read_module, ModuleRequest
    selection = saved_selection(directory)
    exploration_ready = False
    if selection.get("selected_module"):
        try:
            explored = read_module(ModuleRequest(output_dir=str(directory), include_image=False))
            exploration_ready = explored.get("network", {}).get("status") == "completed" and bool(explored.get("hub_columns"))
            if exploration_ready and "downstream" in stages:
                network = explored["network"]
                stages["downstream"]["artifacts"].extend({"path": network[key], "type": "module_network_plot"} for key in ("pdf_path", "png_path", "record_path"))
        except (OSError, ValueError, KeyError, TypeError):
            pass
    return {"status": "available", "workflow_sections": 6, "module_exploration": selection, "module_exploration_ready": exploration_ready, "inspection": inspection, "settings": settings, "stages": stages,
            "step_reports": step_reports,
            "partial_stage": partial_stage, "partial": partial,
            "latest_stage": partial_stage or next(reversed(stages))}


def _validated_app_step(request: HDWGCNAAppStepRequest) -> dict[str, Any]:
    if request.step not in _APP_STEPS:
        raise ValueError(f"Unsupported hdWGCNA step: {request.step}")
    values = HDWGCNABaseRequest.model_validate({
        **request.settings,
        "output_dir": request.output_dir,
        "confirmed": True,
    })
    return values.model_dump(
        exclude={"output_dir", "confirmed"},
        exclude_none=True,
    )


def register_hdwgcna_app(mcp: FastMCP) -> None:
    """Attach the app entry point and its HTML resource to this server."""

    @mcp.tool(
        name="inspect_hdwgcna_tool",
        description="Read-only inventory of all registered MCP tools and analysis environment readiness. Display results in English: environment Ready/Not ready, total registered MCP tools, every available tool, and unavailable tools with reasons. Analysis tools check registration and dependencies; support tools check registration only, without testing runtime behavior or external services. Preserve this distinction from summary/tool_checks. input_rds_path is accepted for compatibility and ignored. Never inspects input files or executes analysis.",
        annotations={"readOnlyHint": True, "destructiveHint": False},
    )
    async def inspect_hdwgcna_tool(
        input_rds_path: str | None = None,
    ) -> dict[str, Any]:
        return await inspect_hdwgcna(mcp, input_rds_path)

    @mcp.tool(
        name="open_hdwgcna_app",
        title="Open hdWGCNA App",
        description="Open the hdWGCNA workflow and inventory all registered MCP tools without analysis. In the SAME host reply as the App, show in English the analysis environment Ready/Not ready, total registered MCP tools, every available tool, and unavailable tools with reasons. Include support tools, not just analysis tools. Analysis tools check dependencies; support tools check registration only. Preserve this distinction from summary/tool_checks and never claim analysis tests passed. Do not show input-file checks or upstream waiting states. Pass supplied input_rds_path/output_dir to prefill. Host rendering is controlled by the host, not guaranteed by this server.",
        app={"resourceUri": APP_RESOURCE_URI},
    )
    async def open_hdwgcna_app(
        input_rds_path: str | None = None,
        output_dir: str | None = None,
    ) -> dict[str, Any]:
        readiness = await inspect_hdwgcna(mcp, input_rds_path)
        return {
            "analysis_type": "hdwgcna",
            "step_order": list(_APP_STEPS),
            "input_rds_path": str(Path(input_rds_path).expanduser()) if input_rds_path else None,
            "output_dir": str(Path(output_dir).expanduser()) if output_dir else None,
            "status_summary": readiness["summary"],
            "environment": readiness["environment"],
            "available_tools": readiness["available_tools"],
            "unavailable_tools": readiness["unavailable_tools"],
            "tool_checks": readiness["tool_checks"],
            "readiness": readiness,
            "host_display_limitation": readiness["host_display_limitation"],
        }

    @mcp.tool(
        name="load_hdwgcna_app_saved_run",
        title="Continue saved hdWGCNA analysis",
        description="Read completed hdWGCNA checkpoints and settings from an output folder so the App can continue without rerunning finished steps.",
    )
    def load_hdwgcna_app_saved_run(request: HDWGCNAAppResumeRequest) -> dict[str, Any]:
        return load_saved_hdwgcna_progress(request)

    @mcp.resource(
        APP_RESOURCE_URI,
        name="hdwgcna_app_view",
        title="hdWGCNA App View",
        description="Interactive hdWGCNA workflow view.",
        mime_type=APP_MIME_TYPE,
    )
    def hdwgcna_app_view() -> str:
        if BUILT_HTML_PATH.is_file():
            return BUILT_HTML_PATH.read_text(encoding="utf-8")
        if SOURCE_HTML_PATH.is_file():
            return SOURCE_HTML_PATH.read_text(encoding="utf-8")
        return _PENDING_VIEW

    @mcp.tool(
        name="start_hdwgcna_app_step",
        title="Start hdWGCNA App Step",
        description="Start a confirmed hdWGCNA analysis step in the background and return a job ID immediately.",
    )
    def start_hdwgcna_app_step(request: HDWGCNAAppStepRequest) -> dict[str, Any]:
        parameters = _validated_app_step(request)
        output_dir = Path(request.output_dir).expanduser().resolve()
        jobs_dir = output_dir / "app_jobs"
        jobs_dir.mkdir(parents=True, exist_ok=True)
        job_id = uuid4().hex
        status_path = jobs_dir / f"{job_id}.json"
        spec_path = jobs_dir / f"{job_id}.request.json"
        log_path = jobs_dir / f"{job_id}.log"
        spec = {
            "job_id": job_id,
            "step": request.step,
            "output_dir": str(output_dir),
            "input_rds_path": request.input_rds_path,
            "state_rds_path": request.state_rds_path,
            "parameters": parameters,
            "status_path": str(status_path),
        }
        spec_path.write_text(json.dumps(spec, ensure_ascii=False), encoding="utf-8")
        write_status(status_path, {"job_id": job_id, "step": request.step, "status": "queued"})
        try:
            with log_path.open("ab") as log:
                subprocess.Popen(
                    [sys.executable, "-m", "hdwgcna_mcp_app.app_job_worker", str(spec_path)],
                    cwd=Path(__file__).parents[1],
                    env=os.environ.copy(),
                    stdin=subprocess.DEVNULL,
                    stdout=log,
                    stderr=subprocess.STDOUT,
                    start_new_session=True,
                )
        except OSError as exc:
            write_status(status_path, {"job_id": job_id, "step": request.step, "status": "failed", "error": str(exc)})
            return {"status": "failed", "job_id": job_id, "step": request.step, "error": str(exc)}
        return {"status": "queued", "job_id": job_id, "step": request.step}

    @mcp.tool(
        name="get_hdwgcna_app_step_status",
        title="Get hdWGCNA App Step Status",
        description="Read the status and result of a background analysis job. The call returns as soon as the job ends, or after 15 seconds if it is still running.",
    )
    def get_hdwgcna_app_step_status(request: HDWGCNAAppJobStatusRequest) -> dict[str, Any]:
        deadline = time.monotonic() + STATUS_WAIT_SECONDS
        while True:
            status = _job_status(request)
            if status.get("status") not in ("queued", "running") or time.monotonic() >= deadline:
                return status
            time.sleep(0.5)

    def _job_status(request: HDWGCNAAppJobStatusRequest) -> dict[str, Any]:
        job_id = UUID(request.job_id).hex
        if job_id != request.job_id:
            raise ValueError("Invalid hdWGCNA job ID")
        status_path = Path(request.output_dir).expanduser().resolve() / "app_jobs" / f"{job_id}.json"
        if not status_path.is_file():
            raise FileNotFoundError(f"hdWGCNA job status is unavailable: {job_id}")
        status = json.loads(status_path.read_text(encoding="utf-8"))
        if status.get("status") == "running" and isinstance(status.get("pid"), int):
            try:
                os.kill(status["pid"], 0)
            except ProcessLookupError:
                return {**status, "status": "failed", "error": "The analysis worker stopped before saving a result. Check the job log."}
            except PermissionError:
                pass
        if status.get("status") == "queued":
            updated = datetime.fromisoformat(status["updated_at"])
            if (datetime.now(timezone.utc) - updated).total_seconds() > 60:
                return {**status, "status": "failed", "error": "The analysis worker did not start. Check the job log."}
        return status

    @mcp.tool(
        name="read_hdwgcna_app_plot",
        title="Read hdWGCNA App Plot",
        description="Read one generated hdWGCNA plot from the selected analysis output folder for display in the App.",
    )
    def read_hdwgcna_app_plot(request: HDWGCNAAppPlotRequest) -> dict[str, Any]:
        directory = Path(request.output_dir).expanduser().resolve()
        plot_path = (directory / "plots" / APP_PLOTS[request.plot_kind]).resolve()
        if not plot_path.is_relative_to(directory):
            raise ValueError("Plot path is outside the selected output folder")
        if not plot_path.is_file():
            return {"status": "pending", "plot_kind": request.plot_kind}
        if plot_path.stat().st_size > 8 * 1024 * 1024:
            return {"status": "too_large", "plot_kind": request.plot_kind}
        return {
            "status": "available",
            "plot_kind": request.plot_kind,
            "data_uri": "data:image/png;base64," + base64.b64encode(plot_path.read_bytes()).decode("ascii"),
        }

    @mcp.tool(
        name="list_hdwgcna_enrichr_databases",
        title="List Enrichr databases",
        description="Get the current Enrichr gene set library names for the App's multiple selection menu.",
    )
    def list_hdwgcna_enrichr_databases() -> dict[str, Any]:
        source = "https://maayanlab.cloud/Enrichr/datasetStatistics"
        try:
            with urlopen(Request(source, headers={"User-Agent": "hdwgcna-mcp-app/1.0"}), timeout=15) as response:
                payload = json.load(response)
            names = sorted({row["libraryName"] for row in payload["statistics"]
                            if isinstance(row, dict) and isinstance(row.get("libraryName"), str)})
            if not names:
                raise ValueError("Enrichr returned an empty database list")
            return {"status": "available", "databases": names, "source": source}
        except (OSError, ValueError, KeyError) as exc:
            return {"status": "unavailable", "databases": [], "error": str(exc)}

    @mcp.tool(
        name="list_hdwgcna_app_enrichment_plots",
        title="List hdWGCNA enrichment plots",
        description="List saved module enrichment plots. Optionally read saved enrichment CSV rows for the App dot plot with include_dotplot_data=true. Read-only; never reruns enrichment.",
        annotations={"readOnlyHint": True},
    )
    def list_hdwgcna_app_enrichment_plots(request: HDWGCNAAppOutputRequest) -> dict[str, Any]:
        directory = Path(request.output_dir).expanduser().resolve()
        plot_dir = (directory / "enrichr_plots").resolve()
        if not plot_dir.is_relative_to(directory):
            raise ValueError("Enrichment plot folder is outside the selected output folder")
        files = sorted(path.name for path in plot_dir.glob("*.pdf") if path.is_file() and path.resolve().is_relative_to(plot_dir))
        result = {"status": "available" if files else "pending", "plots": files,
                  "databases": _enrichment_databases(directory) if files else []}
        if request.selected_module is not None:
            from hdwgcna_mcp_app.module_exploration import validate_module
            selected = validate_module(directory, request.selected_module)
            result["plots"] = [name for name in files if name == f"{selected}.pdf"]
        if request.include_dotplot_data:
            result["dotplot"] = _enrichment_dotplot_data(directory)
            if request.selected_module is not None:
                result["dotplot"]["rows"] = [row for row in result["dotplot"]["rows"] if row["module"] == request.selected_module]
                result["dotplot"]["modules"] = [row for row in result["dotplot"].get("modules", []) if row["name"] == request.selected_module]
                if not result["dotplot"]["rows"]:
                    result["dotplot"].update(status="empty", message="No saved enrichment results are available for this module.")
        return result

    @mcp.tool(
        name="read_hdwgcna_app_enrichment_plot",
        title="Read hdWGCNA enrichment plot",
        description="Render one generated Enrichr PDF result as a PNG for display in the App.",
    )
    def read_hdwgcna_app_enrichment_plot(request: HDWGCNAAppEnrichmentPlotRequest) -> dict[str, Any]:
        if Path(request.filename).name != request.filename or not request.filename.lower().endswith(".pdf"):
            raise ValueError("Invalid enrichment plot filename")
        directory = Path(request.output_dir).expanduser().resolve()
        plot_dir = (directory / "enrichr_plots").resolve()
        plot_path = (plot_dir / request.filename).resolve()
        if not plot_dir.is_relative_to(directory) or not plot_path.is_relative_to(plot_dir):
            raise ValueError("Enrichment plot path is outside the selected output folder")
        if not plot_path.is_file():
            return {"status": "pending", "filename": request.filename}
        databases = _enrichment_databases(directory)
        if request.database is not None and request.database not in databases:
            raise ValueError("Database is not available in this enrichment result")
        page = databases.index(request.database) + 1 if request.database is not None else 1
        if plot_path.stat().st_size > 8 * 1024 * 1024:
            return {"status": "too_large", "filename": request.filename}
        with tempfile.TemporaryDirectory(prefix="hdwgcna-enrichr-") as temporary:
            target = Path(temporary) / "preview"
            subprocess.run(
                ["pdftoppm", "-f", str(page), "-l", str(page), "-singlefile", "-scale-to", "1400", "-png", str(plot_path), str(target)],
                check=True, capture_output=True, timeout=30,
            )
            image_path = target.with_suffix(".png")
            if image_path.stat().st_size > 8 * 1024 * 1024:
                return {"status": "too_large", "filename": request.filename}
            return {
                "status": "available", "filename": request.filename, "database": request.database,
                "data_uri": "data:image/png;base64," + base64.b64encode(image_path.read_bytes()).decode("ascii"),
            }
