from __future__ import annotations

import inspect
from pathlib import Path
from typing import Any

from fastmcp import FastMCP

from hdwgcna_mcp_app import __version__
from hdwgcna_mcp_app.app import register_hdwgcna_app
from hdwgcna_mcp_app.module_exploration import register_module_tools
from hdwgcna_mcp_app.hdwgcna import HDWGCNAPlugin
from hdwgcna_mcp_app.models import AnalysisRequest, AnalysisResponse, ReviewMetadata
from hdwgcna_mcp_app.runners.explore_dataset import ExploreDatasetRequest, ExploreDatasetRunner
from hdwgcna_mcp_app.runners.hdwgcna_report_maker import HDWGCNAReportRequest, HDWGCNAReportRunner
from hdwgcna_mcp_app.tool_schemas import (
    HDWGCNAEnvironmentRequest,
    HDWGCNAPrepareDataRequest,
    HDWGCNAReportRequestModel,
    HDWGCNAStateStepRequest, InspectSeuratMetadataRequest,
    TOOL_DESCRIPTIONS,
)

mcp = FastMCP("hdwgcna_mcp_app", version=__version__)
register_hdwgcna_app(mcp)
register_module_tools(mcp)


def _call_with_request_model(func: Any, request: Any, *, exclude: set[str] | None = None) -> dict[str, Any]:
    data = request.model_dump(exclude=exclude or set(), exclude_none=True)
    signature = inspect.signature(func)
    if any(parameter.kind is inspect.Parameter.VAR_KEYWORD for parameter in signature.parameters.values()):
        return func(**data)
    allowed = {
        name
        for name, parameter in signature.parameters.items()
        if parameter.kind in {inspect.Parameter.POSITIONAL_OR_KEYWORD, inspect.Parameter.KEYWORD_ONLY}
    }
    return func(**{key: value for key, value in data.items() if key in allowed})


def explore_dataset_impl(
    *,
    seurat_rds_path: str | Path,
    output_dir: str | Path | None = None,
    max_rows: int = 20,
    max_unique_values: int = 50,
    runner: ExploreDatasetRunner | None = None,
) -> dict[str, Any]:
    request = ExploreDatasetRequest(
        seurat_rds_path=Path(seurat_rds_path),
        output_dir=Path(output_dir) if output_dir is not None else None,
        max_rows=max_rows,
        max_unique_values=max_unique_values,
    )
    result = (runner or ExploreDatasetRunner()).run(request)
    return AnalysisResponse.completed("dataset_exploration", result.to_mcp_response()).to_mcp_response()


@mcp.tool(name="inspect_seurat_metadata", description=TOOL_DESCRIPTIONS["inspect_seurat_metadata"])
def inspect_seurat_metadata(request: InspectSeuratMetadataRequest) -> dict[str, Any]:
    """Inspect a Seurat RDS object's metadata and object attributes."""
    return explore_dataset_impl(
        seurat_rds_path=request.seurat_rds_path,
        output_dir=request.output_dir,
        max_rows=request.max_rows,
        max_unique_values=request.max_unique_values,
    )




def run_hdwgcna_report_generation_impl(
    *,
    hdwgcna_output_dir: str | Path,
    report_output_path: str | Path | None = None,
    narration_markdown: str | None = None,
    runner: HDWGCNAReportRunner | None = None,
) -> dict[str, Any]:
    request = HDWGCNAReportRequest(
        hdwgcna_output_dir=Path(hdwgcna_output_dir),
        report_output_path=Path(report_output_path) if report_output_path is not None else None,
        narration_markdown=narration_markdown,
    )
    result = (runner or HDWGCNAReportRunner()).run(request)
    return AnalysisResponse.completed("hdwgcna_report", result.to_mcp_response()).to_mcp_response()


@mcp.tool(name="generate_hdwgcna_report", description=TOOL_DESCRIPTIONS["generate_hdwgcna_report"])
def generate_hdwgcna_report(request: HDWGCNAReportRequestModel) -> dict[str, Any]:
    """Generate an HTML report from an existing hdWGCNA output directory."""
    return run_hdwgcna_report_generation_impl(**request.model_dump())


def _hdwgcna_parameters(
    *,
    group_name: str,
    n_threads: int = 10,
    wgcna_name: str = "WGCNA",
    plots_dir: str = "plots",
    sample_column: str = "orig.ident",
    annotation_column: str = "final_annotation",
    condition_column: str = "condition",
    group_by: list[str] | None = None,
    ident_group: str | None = None,
    reduction: str = "integrated.cca",
    umap_reduction: str = "umap.cca",
    assay: str = "RNA",
    slot: str = "data",
    gene_select: str = "fraction",
    fraction: float = 0.05,
    metacell_k: int = 20,
    max_shared: int = 10,
    min_cells: int = 100,
    target_metacells: int = 1000,
    network_type: str = "signed",
    tom_type: str = "signed",
    cor_type: str = "pearson",
    soft_power: int | None = None,
    r2_threshold: float = 0.8,
    min_module_size: int = 30,
    merge_cut_height: float = 0.25,
    n_hubs: int = 10,
    n_other: int = 5,
    edge_prop: float = 0.75,
    module_umap_edge_prop: float = 0.05,
    module_umap_label_hubs: int = 5,
    module_score_n_genes: int = 25,
    module_score_method: str = "UCell",
    enrichr_dbs: list[str] | None = None,
    enrichr_max_genes: int = 100,
    enrichr_n_terms: int = 10,
) -> dict[str, Any]:
    return {
        "n_threads": n_threads,
        "wgcna_name": wgcna_name,
        "plots_dir": plots_dir,
        "sample_column": sample_column,
        "annotation_column": annotation_column,
        "condition_column": condition_column,
        "group_name": group_name,
        "group_by": group_by if group_by is not None else list(dict.fromkeys([annotation_column, sample_column, condition_column])),
        "ident_group": ident_group or annotation_column,
        "reduction": reduction,
        "umap_reduction": umap_reduction,
        "assay": assay,
        "slot": slot,
        "gene_select": gene_select,
        "fraction": fraction,
        "metacell_k": metacell_k,
        "max_shared": max_shared,
        "min_cells": min_cells,
        "target_metacells": target_metacells,
        "network_type": network_type,
        "tom_type": tom_type,
        "cor_type": cor_type,
        "soft_power": soft_power,
        "r2_threshold": r2_threshold,
        "min_module_size": min_module_size,
        "merge_cut_height": merge_cut_height,
        "n_hubs": n_hubs,
        "n_other": n_other,
        "edge_prop": edge_prop,
        "module_umap_edge_prop": module_umap_edge_prop,
        "module_umap_label_hubs": module_umap_label_hubs,
        "module_score_n_genes": module_score_n_genes,
        "module_score_method": module_score_method,
        "enrichr_dbs": enrichr_dbs or ["GO_Biological_Process_2021", "GO_Cellular_Component_2021", "GO_Molecular_Function_2021", "WikiPathways_2019_Mouse", "KEGG_2019_Mouse"],
        "enrichr_max_genes": enrichr_max_genes,
        "enrichr_n_terms": enrichr_n_terms,
    }


def _validate_hdwgcna_handoff(
    *,
    step: str,
    state_rds_path: str | Path | None,
) -> dict[str, Any] | None:
    state_rds_path_missing = state_rds_path is None or (
        isinstance(state_rds_path, str) and not state_rds_path.strip()
    )
    if step not in {"setup_environment", "prepare_data"} and state_rds_path_missing:
        return AnalysisResponse.needs_review(
            "hdwgcna",
            ReviewMetadata(
                missing_required=["state_rds_path"],
                required_edits=[
                    f"Pass state_rds_path returned by the previous hdWGCNA step before calling {step}."
                ],
            ),
        ).to_mcp_response()
    return None


def run_hdwgcna_step_impl(
    *,
    step: str,
    output_dir: str | Path,
    input_rds_path: str | Path | None = None,
    state_rds_path: str | Path | None = None,
    parameters: dict[str, Any] | None = None,
    confirmed: bool = False,
    runner: Any | None = None,
) -> dict[str, Any]:
    request = AnalysisRequest(
        analysis_type="hdwgcna",
        inputs={
            "step": step,
            "output_dir": Path(output_dir),
            "input_rds_path": Path(input_rds_path) if input_rds_path is not None else None,
            "state_rds_path": Path(state_rds_path) if state_rds_path is not None else None,
        },
        parameters=parameters or {},
        runtime={},
        confirmed=confirmed,
    )
    plugin = HDWGCNAPlugin(runner=runner)
    normalized = plugin.normalize_request(request)
    return plugin.run(normalized).to_mcp_response()


def run_hdwgcna_setup_environment_impl(
    *,
    output_dir: str | Path,
    confirmed: bool = False,
    runner: Any | None = None,
    **parameters: Any,
) -> dict[str, Any]:
    return run_hdwgcna_step_impl(
        step="setup_environment",
        output_dir=output_dir,
        parameters=_hdwgcna_parameters(**parameters),
        confirmed=confirmed,
        runner=runner,
    )


def run_hdwgcna_prepare_data_impl(
    *,
    input_rds_path: str | Path,
    output_dir: str | Path,
    confirmed: bool = False,
    runner: Any | None = None,
    **parameters: Any,
) -> dict[str, Any]:
    return run_hdwgcna_step_impl(
        step="prepare_data",
        output_dir=output_dir,
        input_rds_path=input_rds_path,
        parameters=_hdwgcna_parameters(**parameters),
        confirmed=confirmed,
        runner=runner,
    )


def _run_hdwgcna_state_step_impl(
    *,
    step: str,
    state_rds_path: str | Path | None = None,
    output_dir: str | Path,
    runner: Any | None = None,
    confirmed: bool = False,
    **parameters: Any,
) -> dict[str, Any]:
    review_response = _validate_hdwgcna_handoff(
        step=step,
        state_rds_path=state_rds_path,
    )
    if review_response is not None:
        return review_response

    return run_hdwgcna_step_impl(
        step=step,
        output_dir=output_dir,
        state_rds_path=state_rds_path,
        parameters=_hdwgcna_parameters(**parameters),
        confirmed=confirmed,
        runner=runner,
    )


def run_hdwgcna_setup_metacells_impl(**kwargs: Any) -> dict[str, Any]:
    return _run_hdwgcna_state_step_impl(step="setup_metacells", **kwargs)


def run_hdwgcna_test_soft_powers_impl(**kwargs: Any) -> dict[str, Any]:
    return _run_hdwgcna_state_step_impl(step="test_soft_powers", **kwargs)


def run_hdwgcna_construct_network_impl(**kwargs: Any) -> dict[str, Any]:
    return _run_hdwgcna_state_step_impl(step="construct_network", **kwargs)


def run_hdwgcna_select_soft_power_impl(**kwargs: Any) -> dict[str, Any]:
    return _run_hdwgcna_state_step_impl(step="select_soft_power", **kwargs)


def run_hdwgcna_module_connectivity_impl(**kwargs: Any) -> dict[str, Any]:
    return _run_hdwgcna_state_step_impl(step="module_connectivity", **kwargs)


def run_hdwgcna_export_modules_impl(**kwargs: Any) -> dict[str, Any]:
    return _run_hdwgcna_state_step_impl(step="export_modules", **kwargs)


def run_hdwgcna_export_hub_genes_impl(**kwargs: Any) -> dict[str, Any]:
    return _run_hdwgcna_state_step_impl(step="export_hub_genes", **kwargs)


def run_hdwgcna_plot_kmes_impl(**kwargs: Any) -> dict[str, Any]:
    return _run_hdwgcna_state_step_impl(step="plot_kmes", **kwargs)


def run_hdwgcna_plot_module_activity_umap_impl(**kwargs: Any) -> dict[str, Any]:
    return _run_hdwgcna_state_step_impl(step="plot_module_activity_umap", **kwargs)


def run_hdwgcna_plot_module_correlogram_impl(**kwargs: Any) -> dict[str, Any]:
    return _run_hdwgcna_state_step_impl(step="plot_module_correlogram", **kwargs)


def run_hdwgcna_compute_module_scores_impl(**kwargs: Any) -> dict[str, Any]:
    return _run_hdwgcna_state_step_impl(step="compute_module_scores", **kwargs)


def run_hdwgcna_enrichment_analysis_impl(**kwargs: Any) -> dict[str, Any]:
    return _run_hdwgcna_state_step_impl(step="enrichment_analysis", **kwargs)


def run_hdwgcna_plot_hub_gene_network_impl(**kwargs: Any) -> dict[str, Any]:
    return _run_hdwgcna_state_step_impl(step="plot_hub_gene_network", **kwargs)


def run_hdwgcna_plot_gene_network_umap_impl(**kwargs: Any) -> dict[str, Any]:
    return _run_hdwgcna_state_step_impl(step="plot_gene_network_umap", **kwargs)


def run_hdwgcna_save_results_impl(**kwargs: Any) -> dict[str, Any]:
    return _run_hdwgcna_state_step_impl(step="save_results", **kwargs)


@mcp.tool(name="initialize_hdwgcna_environment", description=TOOL_DESCRIPTIONS["initialize_hdwgcna_environment"])
def initialize_hdwgcna_environment(request: HDWGCNAEnvironmentRequest) -> dict[str, Any]:
    """Initialize hdWGCNA threading and output directories."""
    return _call_with_request_model(run_hdwgcna_setup_environment_impl, request)


@mcp.tool(name="prepare_hdwgcna_data", description=TOOL_DESCRIPTIONS["prepare_hdwgcna_data"])
def prepare_hdwgcna_data(request: HDWGCNAPrepareDataRequest) -> dict[str, Any]:
    """Load a Seurat RDS and write the initial hdWGCNA state."""
    return _call_with_request_model(run_hdwgcna_prepare_data_impl, request)


@mcp.tool(name="create_hdwgcna_metacells", description=TOOL_DESCRIPTIONS["create_hdwgcna_metacells"])
def create_hdwgcna_metacells(request: HDWGCNAStateStepRequest) -> dict[str, Any]:
    return run_hdwgcna_setup_metacells_impl(**request.model_dump(exclude_none=True))


@mcp.tool(name="test_hdwgcna_soft_powers", description=TOOL_DESCRIPTIONS["test_hdwgcna_soft_powers"])
def test_hdwgcna_soft_powers(request: HDWGCNAStateStepRequest) -> dict[str, Any]:
    return run_hdwgcna_test_soft_powers_impl(**request.model_dump(exclude_none=True))


@mcp.tool(name="select_hdwgcna_soft_power", description=TOOL_DESCRIPTIONS["select_hdwgcna_soft_power"])
def select_hdwgcna_soft_power(request: HDWGCNAStateStepRequest) -> dict[str, Any]:
    return run_hdwgcna_select_soft_power_impl(**request.model_dump(exclude_none=True))


@mcp.tool(name="construct_hdwgcna_network", description=TOOL_DESCRIPTIONS["construct_hdwgcna_network"])
def construct_hdwgcna_network(request: HDWGCNAStateStepRequest) -> dict[str, Any]:
    """Construct the hdWGCNA network and save a dendrogram."""
    return run_hdwgcna_construct_network_impl(**request.model_dump(exclude_none=True))


@mcp.tool(name="calculate_hdwgcna_module_connectivity", description=TOOL_DESCRIPTIONS["calculate_hdwgcna_module_connectivity"])
def calculate_hdwgcna_module_connectivity(request: HDWGCNAStateStepRequest) -> dict[str, Any]:
    return run_hdwgcna_module_connectivity_impl(**request.model_dump(exclude_none=True))


@mcp.tool(name="export_hdwgcna_modules", description=TOOL_DESCRIPTIONS["export_hdwgcna_modules"])
def export_hdwgcna_modules(request: HDWGCNAStateStepRequest) -> dict[str, Any]:
    return run_hdwgcna_export_modules_impl(**request.model_dump(exclude_none=True))


@mcp.tool(name="export_hdwgcna_hub_genes", description=TOOL_DESCRIPTIONS["export_hdwgcna_hub_genes"])
def export_hdwgcna_hub_genes(request: HDWGCNAStateStepRequest) -> dict[str, Any]:
    return run_hdwgcna_export_hub_genes_impl(**request.model_dump(exclude_none=True))


@mcp.tool(name="plot_hdwgcna_kmes", description=TOOL_DESCRIPTIONS["plot_hdwgcna_kmes"])
def plot_hdwgcna_kmes(request: HDWGCNAStateStepRequest) -> dict[str, Any]:
    return run_hdwgcna_plot_kmes_impl(**request.model_dump(exclude_none=True))


@mcp.tool(name="plot_hdwgcna_module_activity_umap", description=TOOL_DESCRIPTIONS["plot_hdwgcna_module_activity_umap"])
def plot_hdwgcna_module_activity_umap(request: HDWGCNAStateStepRequest) -> dict[str, Any]:
    return run_hdwgcna_plot_module_activity_umap_impl(**request.model_dump(exclude_none=True))


@mcp.tool(name="plot_hdwgcna_module_correlogram", description=TOOL_DESCRIPTIONS["plot_hdwgcna_module_correlogram"])
def plot_hdwgcna_module_correlogram(request: HDWGCNAStateStepRequest) -> dict[str, Any]:
    return run_hdwgcna_plot_module_correlogram_impl(**request.model_dump(exclude_none=True))


@mcp.tool(name="compute_hdwgcna_module_scores", description=TOOL_DESCRIPTIONS["compute_hdwgcna_module_scores"])
def compute_hdwgcna_module_scores(request: HDWGCNAStateStepRequest) -> dict[str, Any]:
    return run_hdwgcna_compute_module_scores_impl(**request.model_dump(exclude_none=True))


@mcp.tool(name="run_hdwgcna_enrichment_analysis", description=TOOL_DESCRIPTIONS["run_hdwgcna_enrichment_analysis"])
def run_hdwgcna_enrichment_analysis(request: HDWGCNAStateStepRequest) -> dict[str, Any]:
    return run_hdwgcna_enrichment_analysis_impl(**request.model_dump(exclude_none=True))


@mcp.tool(name="plot_hdwgcna_hub_gene_network", description=TOOL_DESCRIPTIONS["plot_hdwgcna_hub_gene_network"])
def plot_hdwgcna_hub_gene_network(request: HDWGCNAStateStepRequest) -> dict[str, Any]:
    return run_hdwgcna_plot_hub_gene_network_impl(**request.model_dump(exclude_none=True))


@mcp.tool(name="plot_hdwgcna_gene_network_umap", description=TOOL_DESCRIPTIONS["plot_hdwgcna_gene_network_umap"])
def plot_hdwgcna_gene_network_umap(request: HDWGCNAStateStepRequest) -> dict[str, Any]:
    return run_hdwgcna_plot_gene_network_umap_impl(**request.model_dump(exclude_none=True))


@mcp.tool(name="save_hdwgcna_results", description=TOOL_DESCRIPTIONS["save_hdwgcna_results"])
def save_hdwgcna_results(request: HDWGCNAStateStepRequest) -> dict[str, Any]:
    return run_hdwgcna_save_results_impl(**request.model_dump(exclude_none=True))


def main() -> None:
    mcp.run()


if __name__ == "__main__":
    main()
