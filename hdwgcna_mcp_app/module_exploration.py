"""CSV-backed single-module inspection and cached ModuleNetworkPlot jobs."""
from __future__ import annotations

import base64
import csv
import hashlib
import json
import math
import os
import re
import subprocess
import sys
import threading
from pathlib import Path
from typing import Any
from uuid import uuid4

from pydantic import BaseModel, ConfigDict, Field
from fastmcp import FastMCP
from hdwgcna_mcp_app.app_job_worker import write_status
from hdwgcna_mcp_app import __version__
from hdwgcna_mcp_app.runners.hdwgcna import RANDOM_SEED, SOFTWARE_VERSIONS_R, TOM_PATH_REPAIR_R

_LOCK = threading.RLock()


class ModuleRequest(BaseModel):
    model_config = ConfigDict(extra="forbid")
    output_dir: str
    selected_module: str | None = None
    n_inner: int = Field(default=10, ge=1, le=100)
    n_outer: int = Field(default=15, ge=1, le=200)
    wgcna_name: str | None = Field(default=None, min_length=1)
    include_image: bool = True


def inside(root: Path, path: Path) -> Path:
    resolved = path.resolve()
    if not resolved.is_relative_to(root.resolve()):
        raise ValueError("Module output path is outside the selected output folder")
    return resolved


def read_table(root: Path, filename: str, legacy: str | None = None) -> tuple[Path, list[str], list[dict[str, str]]]:
    path = inside(root, root / "tables" / filename)
    if not path.is_file() and legacy:
        path = inside(root, root / "tables" / legacy)
    if not path.is_file():
        return path, [], []
    with path.open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream)
        return path, reader.fieldnames or [], list(reader)


def module_catalog(root: Path) -> tuple[Path, list[dict[str, str]]]:
    path, fields, rows = read_table(root, "modules.csv", "monocyte_modules.csv")
    if "module" not in fields:
        raise ValueError("tables/modules.csv is missing or has no module column. Generate module results first.")
    result: dict[str, str] = {}
    for row in rows:
        name = (row.get("module") or "").strip()
        if name and name != "grey":
            result.setdefault(name, (row.get("color") or name).strip())
    return path, [{"name": name, "color": color} for name, color in result.items()]


def validate_module(root: Path, name: str) -> str:
    _, modules = module_catalog(root)
    if name not in {m["name"] for m in modules}:
        raise ValueError("Select a module that exists in tables/modules.csv (grey is unassigned).")
    # ModuleNetworkPlot itself incorporates the validated name in its PDF filename.
    if name in {".", ".."} or any(c in name for c in '/\\') or any(ord(c) < 32 for c in name):
        raise ValueError("The saved module name is not safe for ModuleNetworkPlot PDF output")
    return name


def saved_selection(root: Path) -> dict[str, Any]:
    path = inside(root, root / "results" / "module_selection.json")
    try:
        return json.loads(path.read_text()) if path.is_file() else {}
    except (ValueError, OSError):
        return {}


def source_state(root: Path) -> Path:
    path = inside(root, root / "state" / "04_module_analysis.rds")
    if path.is_file():
        return path
    for step in ("compute_module_scores", "module_connectivity"):
        record = inside(root, root / "results" / f"{step}_result.json")
        if record.is_file():
            value = json.loads(record.read_text()).get("state_rds_path")
            if isinstance(value, str):
                path = inside(root, Path(value))
                if path.is_file():
                    return path
    raise ValueError("No module-connectivity checkpoint is available. Complete Modules overview first.")


def network_context(request: ModuleRequest) -> tuple[Path, Path, dict[str, Any], Path]:
    root = Path(request.output_dir).expanduser().resolve()
    name = validate_module(root, request.selected_module or "")
    state = source_state(root)
    modules_path, fields, _ = read_table(root, "modules.csv", "monocyte_modules.csv")
    if not any(field.startswith("kME_") for field in fields):
        raise ValueError("Module connectivity (kME) is missing from the modules table")
    wgcna_name = request.wgcna_name
    if not wgcna_name:
        script = inside(root, root / "scripts" / "module_connectivity.R")
        match = re.search(r'^wgcna_name <- (".*")$', script.read_text(), re.M) if script.is_file() else None
        wgcna_name = json.loads(match[1]) if match else "WGCNA"
    stat = state.stat()
    config = {"module": name, "wgcna_name": wgcna_name, "n_inner": request.n_inner, "n_outer": request.n_outer,
              "edge_alpha": 0.25, "vertex_size": 6, "plot_size": [5.5, 5.5], "renderer_version": 1,
              "state_path": str(state), "state_size": stat.st_size, "state_mtime_ns": stat.st_mtime_ns,
              "modules_signature": hashlib.sha256(modules_path.read_bytes()).hexdigest()}
    key = hashlib.sha256(json.dumps(config, sort_keys=True).encode()).hexdigest()[:24]
    folder = inside(root, root / "plots" / "module_networks" / key)
    return root, state, config, folder


def network_result(request: ModuleRequest) -> dict[str, Any]:
    _, _, config, folder = network_context(request)
    record = inside(folder, folder / "module_network_result.json")
    if not record.is_file():
        return {"status": "pending", "module": config["module"], "parameters": config}
    result = json.loads(record.read_text())
    if result.get("parameters") != config:
        return {"status": "pending", "module": config["module"]}
    if result.get("status") != "completed":
        return result
    pdf, png = (inside(folder, Path(result[key])) for key in ("pdf_path", "png_path"))
    if not pdf.is_file() or not png.is_file():
        return {"status": "pending", "module": config["module"]}
    result = {**result, "cached": True}
    if request.include_image:
        result["data_uri"] = "data:image/png;base64," + base64.b64encode(png.read_bytes()).decode()
        result["pdf_data_uri"] = "data:application/pdf;base64," + base64.b64encode(pdf.read_bytes()).decode()
    return result


def read_module(request: ModuleRequest) -> dict[str, Any]:
    root = Path(request.output_dir).expanduser().resolve()
    path, modules = module_catalog(root)
    selection = saved_selection(root)
    chosen = request.selected_module or selection.get("selected_module")
    if chosen not in {m["name"] for m in modules}:
        chosen = modules[0]["name"] if modules else None
    if not chosen:
        return {"status": "empty", "modules": [], "message": "No assigned modules are available."}
    validate_module(root, chosen)
    hubs_path, fields, hubs = read_table(root, "hub_genes.csv", "monocyte_hub_genes.csv")
    columns = [key for key in fields if key in ("gene_name", "gene", "Gene", "gene_symbol", "rank", "Rank", "ranking", "kME") or key.startswith("kME_")]
    selected_hubs = [{key: row.get(key, "") for key in columns} for row in hubs if row.get("module") == chosen]
    _, gene_fields, gene_rows = read_table(root, "modules.csv", "monocyte_modules.csv")
    gene_column = next((key for key in ("gene_name", "gene", "Gene", "gene_symbol") if key in gene_fields), None)
    kme_column = f"kME_{chosen}" if f"kME_{chosen}" in gene_fields else "kME" if "kME" in gene_fields else None
    module_genes = []
    for row in gene_rows:
        if row.get("module") != chosen or not gene_column:
            continue
        try:
            value = float(row.get(kme_column, "")) if kme_column else None
            value = value if value is not None and math.isfinite(value) else None
        except (ValueError, TypeError):
            value = None
        module_genes.append({"gene": row.get(gene_column, ""), "kme": value})
    parameters = {key: selection.get(key, default) for key, default in (("n_inner", 10), ("n_outer", 15))}
    # Explicit requests win; otherwise restore the last selected module's settings.
    if request.selected_module is not None:
        parameters = {"n_inner": request.n_inner, "n_outer": request.n_outer}
    resolved = ModuleRequest.model_validate({**request.model_dump(), "selected_module": chosen, **parameters})
    return {"status": "available", "modules": modules, "selected_module": chosen, **parameters,
            "modules_path": str(path), "hub_genes_path": str(hubs_path), "hub_columns": columns,
            "hub_genes": selected_hubs, "module_genes": module_genes, "module_gene_kme_column": kme_column, "network": network_result(resolved)}


def save_module_selection(request: ModuleRequest) -> dict[str, Any]:
    root = Path(request.output_dir).expanduser().resolve()
    if not request.selected_module:
        raise ValueError("Select a module before saving the selection")
    validate_module(root, request.selected_module)
    with _LOCK:
        path = inside(root, root / "results" / "module_selection.json")
        write_status(path, {"selected_module": request.selected_module,
                           "n_inner": request.n_inner, "n_outer": request.n_outer})
    return read_module(request)


def render_network_script(root: Path, state: Path, config: dict[str, Any], folder: Path) -> str:
    q = lambda value: json.dumps(str(value), ensure_ascii=False)
    return f'''suppressPackageStartupMessages(library(hdWGCNA, attach.required = FALSE))
app_version <- {q(__version__)}
random_seed <- {RANDOM_SEED}
set.seed(random_seed)
seurat_obj <- readRDS({q(state)})
output_dir <- {q(root)}
wgcna_name <- {q(config['wgcna_name'])}
selected_module <- {q(config['module'])}
plot_dir <- {q(folder)}
{TOM_PATH_REPAIR_R}
modules <- GetModules(seurat_obj, wgcna_name = wgcna_name)
stopifnot(selected_module %in% as.character(modules$module))
stopifnot(paste0("kME_", selected_module) %in% colnames(modules))
ModuleNetworkPlot(seurat_obj, mods = selected_module, outdir = plot_dir,
  n_inner = {config['n_inner']}, n_outer = {config['n_outer']}, edge.alpha = 0.25,
  vertex.size = 6, plot_size = c(5.5, 5.5), wgcna_name = wgcna_name)
{SOFTWARE_VERSIONS_R}
jsonlite::write_json(software, file.path(plot_dir, "software.json"), auto_unbox = TRUE, pretty = TRUE)
'''


def run_network_job(spec_path: Path) -> None:
    spec = json.loads(spec_path.read_text())
    request = ModuleRequest.model_validate(spec["request"])
    status_path = Path(spec["status_path"])
    base = {"job_id": spec["job_id"], "step": "module_network"}
    write_status(status_path, {**base, "status": "running", "pid": os.getpid()})
    record = None
    config = None
    try:
        root, state, config, folder = network_context(request)
        record = inside(folder, folder / "module_network_result.json")
        if spec.get("parameters") is not None and spec["parameters"] != config:
            raise ValueError("The module checkpoint changed while this plot was queued. Retry the plot.")
        script = inside(root, root / "scripts" / f"module_network_{folder.name}.R")
        log = inside(root, root / "results" / f"module_network_{folder.name}.log")
        script.write_text(render_network_script(root, state, config, folder))
        previous_pdfs = {inside(folder, path): path.stat().st_mtime_ns for path in folder.glob("*.pdf") if path.is_file()}
        result = subprocess.run(["Rscript", "--vanilla", str(script)], cwd=root, capture_output=True, text=True, check=False, timeout=1800)
        log.write_text(result.stdout + result.stderr)
        if result.returncode:
            raise RuntimeError(f"ModuleNetworkPlot failed: {result.stderr[-1600:]}")
        # Check the actual files created by hdWGCNA; never assume PDF creation succeeded.
        pdfs = [inside(folder, p) for p in folder.glob("*.pdf") if p.is_file()
                and previous_pdfs.get(inside(folder, p)) != p.stat().st_mtime_ns]
        expected = folder / f"{config['module']}.pdf"
        pdf = expected if expected in pdfs else pdfs[0] if len(pdfs) == 1 else None
        if pdf is None or not pdf.is_file():
            raise RuntimeError("ModuleNetworkPlot did not produce a module PDF (the module may contain too few genes).")
        target = folder / "preview"
        inside(folder, target.with_suffix(".png"))
        subprocess.run(["pdftoppm", "-f", "1", "-l", "1", "-singlefile", "-scale-to", "1400", "-png", str(pdf), str(target)], check=True, capture_output=True, timeout=60)
        if not target.with_suffix(".png").is_file():
            raise RuntimeError("PDF conversion did not produce a PNG")
        payload = {"status": "completed", "module": config["module"], "parameters": config,
                   "pdf_path": str(pdf), "png_path": str(target.with_suffix('.png')), "record_path": str(record),
                   "script_path": str(script), "log_path": str(log), "cached": False}
        write_status(record, payload)
        write_status(status_path, {**base, "status": "completed", "result": payload})
    except Exception as exc:
        payload = {"status": "failed", "module": request.selected_module, "parameters": config, "error": str(exc)[-2000:]}
        if record is not None:
            write_status(record, payload)
        write_status(status_path, {**base, **payload})


def generate_network(request: ModuleRequest) -> dict[str, Any]:
    root, _, config, folder = network_context(request)
    for directory in (folder, inside(root, root / "scripts"), inside(root, root / "results"), inside(root, root / "app_jobs")):
        directory.mkdir(parents=True, exist_ok=True)
    with _LOCK:
        write_status(root / "results" / "module_selection.json", {"selected_module": config["module"], "n_inner": request.n_inner, "n_outer": request.n_outer})
        cached = network_result(request)
        if cached.get("status") == "completed":
            return cached
        record = inside(folder, folder / "module_network_result.json")
        if cached.get("job_id") and cached.get("status") in ("queued", "running"):
            job_status = inside(root, root / "app_jobs" / f"{UUID_hex(cached['job_id'])}.json")
            if job_status.is_file():
                status = json.loads(job_status.read_text())
                alive = False
                if status.get("status") == "running" and isinstance(status.get("pid"), int):
                    try:
                        os.kill(status["pid"], 0)
                        alive = True
                    except PermissionError:
                        alive = True
                    except ProcessLookupError:
                        pass
                if status.get("status") == "queued":
                    from datetime import datetime, timezone
                    alive = (datetime.now(timezone.utc) - datetime.fromisoformat(status["updated_at"])).total_seconds() < 60
                if alive:
                    return {"status": status["status"], "job_id": cached["job_id"], "module": config["module"]}
        job_id = uuid4().hex
        status_path = root / "app_jobs" / f"{job_id}.json"
        spec_path = root / "app_jobs" / f"{job_id}.request.json"
        spec_path.write_text(json.dumps({"job_id": job_id, "request": request.model_dump(), "parameters": config, "status_path": str(status_path)}))
        queued = {"status": "queued", "job_id": job_id, "step": "module_network", "module": config["module"], "parameters": config}
        write_status(status_path, queued); write_status(record, queued)
        try:
            with (root / "app_jobs" / f"{job_id}.log").open("ab") as log:
                subprocess.Popen([sys.executable, "-m", "hdwgcna_mcp_app.module_exploration", str(spec_path)],
                                 cwd=Path(__file__).parents[1], env=os.environ.copy(), stdin=subprocess.DEVNULL,
                                 stdout=log, stderr=subprocess.STDOUT, start_new_session=True)
        except OSError as exc:
            write_status(status_path, {**queued, "status": "failed", "error": str(exc)})
            write_status(record, {**queued, "status": "failed", "error": str(exc)})
            raise
        return queued


def UUID_hex(value: str) -> str:
    from uuid import UUID
    return UUID(value).hex


def register_module_tools(mcp: FastMCP) -> None:
    @mcp.tool(name="save_hdwgcna_module_selection", description="Save a validated module selection and plot settings without generating a plot or running enrichment. Returns existing cached results only.", annotations={"readOnlyHint": False, "destructiveHint": False})
    def save_hdwgcna_module_selection(request: ModuleRequest) -> dict[str, Any]:
        return save_module_selection(request)

    @mcp.tool(name="read_hdwgcna_module", description="Read validated modules, all selected-module genes with their kME, and hub genes from saved CSVs, plus an existing cached static ModuleNetworkPlot PNG/PDF. Restores the selected module and plot settings. Never runs enrichment or analysis.", annotations={"readOnlyHint": True})
    def read_hdwgcna_module(request: ModuleRequest) -> dict[str, Any]:
        return read_module(request)

    @mcp.tool(name="generate_hdwgcna_module_network", annotations={"readOnlyHint": False, "destructiveHint": False}, description="Generate one static hdWGCNA ModuleNetworkPlot for a module validated against modules.csv, using saved connectivity and repaired TOM paths. Returns cached PNG/PDF immediately or a background job ID (poll get_hdwgcna_app_step_status). Never rebuilds the network or runs enrichment. Saves module selection, parameters, paths and status.")
    def generate_hdwgcna_module_network(request: ModuleRequest) -> dict[str, Any]:
        return generate_network(request)


if __name__ == "__main__":
    run_network_job(Path(sys.argv[1]))
