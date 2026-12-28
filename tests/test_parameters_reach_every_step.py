"""Every value a client sends must appear unchanged in the review summary of every step tool."""
from pathlib import Path

import pytest

from hdwgcna_mcp_app import server
from hdwgcna_mcp_app.tool_schemas import HDWGCNABaseRequest

SENT = {
    "n_threads": 3, "wgcna_name": "W2", "plots_dir": "p2", "sample_column": "Sample", "annotation_column": "cell_type",
    "condition_column": "Group", "group_by": ["Sample", "cell_type", "annotation"], "ident_group": "annotation",
    "reduction": "harmony", "umap_reduction": "neuron_umap", "assay": "SCT", "slot": "counts", "gene_select": "variable",
    "fraction": 0.11, "metacell_k": 25, "max_shared": 15, "min_cells": 26, "target_metacells": 101,
    "network_type": "unsigned", "tom_type": "unsigned", "cor_type": "bicor", "soft_power": 9, "r2_threshold": 0.7,
    "min_module_size": 51, "merge_cut_height": 0.21, "n_hubs": 11, "n_other": 6, "edge_prop": 0.5,
    "module_umap_edge_prop": 0.06, "module_umap_label_hubs": 4, "module_score_n_genes": 24, "module_score_method": "Seurat",
    "enrichr_dbs": ["KEGG_2019_Mouse"], "enrichr_max_genes": 99, "enrichr_n_terms": 8,
}
TOOLS = [
    "initialize_hdwgcna_environment",
    "prepare_hdwgcna_data",
    "create_hdwgcna_metacells",
    "test_hdwgcna_soft_powers",
    "select_hdwgcna_soft_power",
    "construct_hdwgcna_network",
    "calculate_hdwgcna_module_connectivity",
    "export_hdwgcna_modules",
    "export_hdwgcna_hub_genes",
    "plot_hdwgcna_kmes",
    "plot_hdwgcna_module_activity_umap",
    "plot_hdwgcna_module_correlogram",
    "compute_hdwgcna_module_scores",
    "run_hdwgcna_enrichment_analysis",
    "plot_hdwgcna_hub_gene_network",
    "plot_hdwgcna_gene_network_umap",
    "save_hdwgcna_results",
]


def test_sent_values_cover_the_schema() -> None:
    assert set(HDWGCNABaseRequest.model_fields) - {"output_dir", "group_name", "rscript_bin", "confirmed"} == set(SENT)


@pytest.mark.parametrize("name", TOOLS)
def test_parameters_reach_the_step(name: str, tmp_path: Path) -> None:
    tool = getattr(server, name)
    tool = getattr(tool, "fn", tool)
    model = next(iter(__import__("typing").get_type_hints(tool).values()))
    request = {"output_dir": str(tmp_path), "group_name": "N", "confirmed": False, **SENT}
    fields = model.model_fields
    if "input_rds_path" in fields:
        request["input_rds_path"] = str(tmp_path / "x.rds")
    if "state_rds_path" in fields:
        request["state_rds_path"] = str(tmp_path / "s.rds")
    values = tool(model(**request))["confirmation_summary"]["values"]
    assert {key: values[key] for key in SENT} == SENT
