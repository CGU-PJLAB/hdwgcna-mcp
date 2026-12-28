from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Protocol

from hdwgcna_mcp_app.models import AnalysisRequest, AnalysisResponse, NormalizedAnalysisRequest, ReviewMetadata
from hdwgcna_mcp_app.review import build_confirmation_review, build_review_metadata
from hdwgcna_mcp_app.runners.hdwgcna import HDWGCNA_STEPS, HDWGCNAStepRequest, HDWGCNARunner


HDWGCNA_DEFAULTS: dict[str, Any] = {
    "n_threads": 10,
    "wgcna_name": "WGCNA",
    "plots_dir": "plots",
    "sample_column": "orig.ident",
    "annotation_column": "final_annotation",
    "condition_column": "condition",
    "group_by": ["final_annotation", "orig.ident", "condition"],
    "ident_group": None,
    "reduction": "integrated.cca",
    "umap_reduction": "umap.cca",
    "assay": "RNA",
    "slot": "data",
    "gene_select": "fraction",
    "fraction": 0.05,
    "metacell_k": 20,
    "max_shared": 10,
    "min_cells": 100,
    "target_metacells": 1000,
    "network_type": "signed",
    "tom_type": "signed",
    "cor_type": "pearson",
    "soft_power": None,  # never guessed: see _soft_power_review
    "r2_threshold": 0.8,
    "min_module_size": 30,
    "merge_cut_height": 0.25,
    "n_hubs": 10,
    "n_other": 5,
    "edge_prop": 0.75,
    "module_umap_edge_prop": 0.05,
    "module_umap_label_hubs": 5,
    "module_score_n_genes": 25,
    "module_score_method": "UCell",
    "enrichr_dbs": ["GO_Biological_Process_2021", "GO_Cellular_Component_2021", "GO_Molecular_Function_2021", "WikiPathways_2019_Mouse", "KEGG_2019_Mouse"],
    "enrichr_max_genes": 100,
    "enrichr_n_terms": 10,
}


class HDWGCNARunnerProtocol(Protocol):
    def run_step(self, step: str, request: HDWGCNAStepRequest) -> Any:
        ...


@dataclass(frozen=True)
class HDWGCNAPlugin:
    runner: HDWGCNARunnerProtocol | None = None
    analysis_type: str = "hdwgcna"

    def normalize_request(self, request: AnalysisRequest) -> NormalizedAnalysisRequest:
        values = {**request.inputs, **request.parameters, **request.runtime}
        defaults_applied: dict[str, Any] = {}
        for field_name, default_value in HDWGCNA_DEFAULTS.items():
            if field_name not in values or values[field_name] is None:
                if field_name == "group_by":
                    value = list(dict.fromkeys([
                        values.get("annotation_column", HDWGCNA_DEFAULTS["annotation_column"]),
                        values.get("sample_column", HDWGCNA_DEFAULTS["sample_column"]),
                        values.get("condition_column", HDWGCNA_DEFAULTS["condition_column"]),
                    ]))
                elif field_name == "ident_group":
                    annotation = values.get("annotation_column", HDWGCNA_DEFAULTS["annotation_column"])
                    groups = values.get("group_by") or []
                    value = annotation if annotation in groups else (groups[0] if groups else annotation)
                else:
                    value = default_value
                values[field_name] = value
                if value is not None:
                    defaults_applied[field_name] = value
        return NormalizedAnalysisRequest(
            analysis_type=self.analysis_type,
            values=values,
            defaults_applied=defaults_applied,
            confirmed=request.confirmed,
        )

    def review_request(self, request: NormalizedAnalysisRequest) -> ReviewMetadata:
        values = request.values
        missing_required = [field_name for field_name in _required_fields(values) if _is_missing(values.get(field_name))]
        if not _is_missing(values.get("step")) and values["step"] not in HDWGCNA_STEPS:
            missing_required.append("supported_step")
        return build_review_metadata(
            missing_required=missing_required,
            defaults_applied=request.defaults_applied,
            analysis_label="hdWGCNA",
        )

    def run(self, request: NormalizedAnalysisRequest) -> AnalysisResponse:
        review = self.review_request(request)
        if not review.is_complete:
            return AnalysisResponse.needs_review(self.analysis_type, review)
        if request.values["step"] == "construct_network" and request.values["soft_power"] is None:
            return AnalysisResponse.needs_review(self.analysis_type, _soft_power_review(request.values))
        if not request.confirmed:
            return AnalysisResponse.needs_review(
                self.analysis_type,
                build_confirmation_review(
                    analysis_type=self.analysis_type,
                    analysis_label="hdWGCNA",
                    values=request.values,
                    defaults_applied=request.defaults_applied,
                ),
            )
        step = request.values["step"]
        runner = self.runner or HDWGCNARunner()
        result = runner.run_step(step, _to_hdwgcna_step_request(request.values))
        return AnalysisResponse.completed(self.analysis_type, result.to_mcp_response())


def _soft_power_review(values: dict[str, Any]) -> ReviewMetadata:
    """The network is not built with a guessed power: return the automatic suggestion and ask."""
    results = Path(values["output_dir"]).expanduser() / "results"
    selected, tested = (results / f"{step}_result.json" for step in ("select_soft_power", "test_soft_powers"))
    summary: dict[str, Any] = {}
    if selected.is_file() and (not tested.is_file() or selected.stat().st_mtime >= tested.stat().st_mtime):
        summary = json.loads(selected.read_text(encoding="utf-8")).get("summary", {})
    power, r2, threshold = (summary.get(key) for key in ("selected_soft_power", "selected_r2", "r2_threshold"))
    if power is None:
        edit = "soft_power was not given and there is no automatic suggestion yet. Run select_hdwgcna_soft_power first."
    else:
        if r2 is not None and threshold is not None and r2 >= threshold:
            reason = f"the smallest tested power with scale-free fit R² >= {threshold} (R² = {r2:.3f})"
        else:
            reason = f"no tested power reached R² >= {threshold}; this one has the highest R²" + (f" ({r2:.3f})" if r2 is not None else "")
        edit = (f"soft_power was not given. Suggested soft_power: {power}, {reason}. "
                "Show this to the user and ask, then call construct_hdwgcna_network again with the soft_power that the user confirms.")
    return ReviewMetadata(missing_required=["soft_power"], defaults_applied={}, required_edits=[edit])


def _required_fields(values: dict[str, Any]) -> list[str]:
    fields = ["step", "output_dir", "group_name"]
    step = values.get("step")
    if step == "prepare_data":
        fields.append("input_rds_path")
    elif step in HDWGCNA_STEPS and step != "setup_environment":
        fields.append("state_rds_path")
    return fields


def _is_missing(value: Any) -> bool:
    if value is None:
        return True
    if isinstance(value, str):
        return not value.strip()
    if isinstance(value, list):
        return not value or any(_is_missing(item) for item in value)
    return False


def _to_hdwgcna_step_request(values: dict[str, Any]) -> HDWGCNAStepRequest:
    return HDWGCNAStepRequest(
        output_dir=Path(values["output_dir"]),
        input_rds_path=Path(values["input_rds_path"]) if values.get("input_rds_path") else None,
        state_rds_path=Path(values["state_rds_path"]) if values.get("state_rds_path") else None,
        n_threads=int(values["n_threads"]),
        wgcna_name=values["wgcna_name"],
        plots_dir=values["plots_dir"],
        sample_column=values["sample_column"],
        annotation_column=values["annotation_column"],
        condition_column=values["condition_column"],
        group_name=values["group_name"],
        group_by=list(values["group_by"]),
        ident_group=values["ident_group"],
        reduction=values["reduction"],
        umap_reduction=values["umap_reduction"],
        assay=values["assay"],
        slot=values["slot"],
        gene_select=values["gene_select"],
        fraction=float(values["fraction"]),
        metacell_k=int(values["metacell_k"]),
        max_shared=int(values["max_shared"]),
        min_cells=int(values["min_cells"]),
        target_metacells=int(values["target_metacells"]),
        network_type=values["network_type"],
        tom_type=values["tom_type"],
        cor_type=values["cor_type"],
        soft_power=int(values["soft_power"]) if values["soft_power"] is not None else None,
        r2_threshold=float(values["r2_threshold"]),
        min_module_size=int(values["min_module_size"]),
        merge_cut_height=float(values["merge_cut_height"]),
        n_hubs=int(values["n_hubs"]),
        n_other=int(values["n_other"]),
        edge_prop=float(values["edge_prop"]),
        module_umap_edge_prop=float(values["module_umap_edge_prop"]),
        module_umap_label_hubs=int(values["module_umap_label_hubs"]),
        module_score_n_genes=int(values["module_score_n_genes"]),
        module_score_method=values["module_score_method"],
        enrichr_dbs=list(values["enrichr_dbs"]),
        enrichr_max_genes=int(values["enrichr_max_genes"]),
        enrichr_n_terms=int(values["enrichr_n_terms"]),
    )


hdwgcna_plugin = HDWGCNAPlugin()
