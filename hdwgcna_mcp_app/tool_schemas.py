from __future__ import annotations

from typing import Annotated, Literal
from pydantic import BaseModel, ConfigDict, Field, StringConstraints, model_validator





SeuratSlot = Literal["counts", "data", "scale.data"]


NetworkType = Literal["signed", "unsigned", "signed hybrid"]


TomType = Literal["signed", "unsigned", "signed Nowick", "unsigned 2", "signed 2"]


CorType = Literal["pearson", "bicor"]


GeneSelect = Literal["fraction", "variable"]


ModuleScoreMethod = Literal["UCell", "Seurat"]




NonBlankString = Annotated[str, StringConstraints(strip_whitespace=True, min_length=1)]


class StrictSchema(BaseModel):
    model_config = ConfigDict(extra="forbid")


class InspectSeuratMetadataRequest(StrictSchema):
    seurat_rds_path: NonBlankString = Field(description="Path to a Seurat .rds file.")
    output_dir: NonBlankString | None = Field(
        default=None,
        description="Optional directory where dataset inspection artifacts will be written.",
    )
    max_rows: int = Field(
        default=20,
        ge=1,
        le=1000,
        description="Maximum metadata preview rows to return.",
    )
    max_unique_values: int = Field(
        default=50,
        ge=1,
        le=5000,
        description="Maximum distinct values to preview per metadata column.",
    )


class HDWGCNAReportRequestModel(StrictSchema):
    hdwgcna_output_dir: NonBlankString = Field(
        description="Existing hdWGCNA output directory."
    )
    report_output_path: NonBlankString | None = Field(default=None)
    narration_markdown: NonBlankString | None = Field(
        default=None, description="Optional interpretation supported by the saved results."
    )


class HDWGCNABaseRequest(StrictSchema):
    output_dir: NonBlankString = Field(
        description="Directory where hdWGCNA outputs will be written."
    )
    group_name: NonBlankString = Field(
        description="Cell population value passed to SetDatExpr as group_name; annotation_column is its group.by metadata column."
    )
    n_threads: int = Field(default=10, ge=1)
    wgcna_name: str = Field(default="WGCNA")
    plots_dir: str = Field(default="plots")
    sample_column: str = Field(default="orig.ident")
    annotation_column: str = Field(default="final_annotation", description="Metadata column used to select cells and passed to SetDatExpr as group.by.")
    condition_column: str = Field(default="condition")
    group_by: list[str] | None = Field(default=None, description="One or more metadata columns passed to MetacellsByGroups as group.by.")
    ident_group: NonBlankString | None = Field(default=None, description="MetacellsByGroups ident.group; must be one of group_by.")
    reduction: str = Field(default="integrated.cca")
    umap_reduction: str = Field(default="umap.cca")
    assay: str = Field(default="RNA")
    slot: SeuratSlot = Field(default="data")
    gene_select: GeneSelect = Field(default="fraction")
    fraction: float = Field(default=0.05, ge=0, le=1)
    metacell_k: int = Field(default=20, ge=1)
    max_shared: int = Field(default=10, ge=1)
    min_cells: int = Field(default=100, ge=1, description="Minimum cells required in each group.by combination to construct metacells.")
    target_metacells: int = Field(default=1000, ge=1, description="Maximum target number of metacells to construct per grouping.")
    network_type: NetworkType = Field(default="signed")
    tom_type: TomType = Field(default="signed")
    cor_type: CorType = Field(default="pearson", description="Correlation method passed to ConstructNetwork as corType.")
    soft_power: int | None = Field(default=None, ge=1, le=30, description="Soft power for construct_hdwgcna_network. If the user gave none, leave it out: the tool returns the automatic suggestion from select_hdwgcna_soft_power for the user to confirm.")
    r2_threshold: float = Field(default=0.8, ge=0, le=1)
    min_module_size: int = Field(default=30, ge=1)
    merge_cut_height: float = Field(default=0.25, ge=0, le=1)
    n_hubs: int = Field(default=10, ge=1)
    n_other: int = Field(default=5, ge=1)
    edge_prop: float = Field(default=0.75, ge=0, le=1)
    module_umap_edge_prop: float = Field(default=0.05, ge=0, le=1)
    module_umap_label_hubs: int = Field(default=5, ge=1)
    module_score_n_genes: int = Field(default=25, ge=1)
    module_score_method: ModuleScoreMethod = Field(default="UCell")
    enrichr_dbs: list[str] | None = Field(default=None)
    enrichr_max_genes: int = Field(default=100, ge=1)
    enrichr_n_terms: int = Field(default=10, ge=1)
    confirmed: bool = Field(
        default=False,
        description="Set true only after the user has reviewed and confirmed the resolved analysis parameters.",
    )

    @model_validator(mode="after")
    def validate_metacell_grouping(self) -> "HDWGCNABaseRequest":
        groups = self.group_by if self.group_by is not None else list(dict.fromkeys([self.annotation_column, self.sample_column, self.condition_column]))
        ident = self.ident_group or self.annotation_column
        if not groups or len(groups) != len(set(groups)) or any(not group.strip() for group in groups):
            raise ValueError("group_by must contain distinct, nonempty metadata columns")
        if ident not in groups:
            raise ValueError("ident_group must be one of the group_by metadata columns")
        if self.annotation_column not in groups:
            raise ValueError("group_by must include annotation_column so SetDatExpr can find the selected cell group in metacells")
        return self


class HDWGCNAEnvironmentRequest(HDWGCNABaseRequest):
    pass


class HDWGCNAPrepareDataRequest(HDWGCNABaseRequest):
    input_rds_path: NonBlankString = Field(
        description="Path to the input Seurat .rds file."
    )


class HDWGCNAStateStepRequest(HDWGCNABaseRequest):
    state_rds_path: NonBlankString | None = Field(default=None)


def _tool_description(
    *,
    purpose: str,
    use_when: str,
    do_not_use_when: str,
    required_inputs: str,
    path_assumptions: str,
    output: str,
    common_next_step: str,
) -> str:
    return (
        f"Purpose: {purpose} "
        f"Use when: {use_when} "
        f"Do not use when: {do_not_use_when} "
        f"Required inputs: {required_inputs} "
        f"Path assumptions: {path_assumptions} "
        f"Output: {output} "
        f"Common next step: {common_next_step}"
    )


def _hdwgcna_step_description(purpose: str, use_when: str, next_step: str, *, needs_state: bool = True) -> str:
    required_inputs = "output_dir and group_name"
    if needs_state:
        required_inputs += ", plus state_rds_path from the previous step"
    return _tool_description(
        purpose=purpose,
        use_when=use_when,
        do_not_use_when="The user wants metadata inspection or a different hdWGCNA stage.",
        required_inputs=f"{required_inputs}.",
        path_assumptions="Paths must be visible to the MCP server runtime.",
        output="Structured hdWGCNA status, generated script/result paths, state_rds_path, and artifacts.",
        common_next_step=next_step,
    )


TOOL_DESCRIPTIONS: dict[str, str] = {
    'generate_hdwgcna_report': _tool_description(
        purpose="Generate an HTML report from an existing hdWGCNA output directory.",
        use_when="An App or step-by-step analysis has saved results. The report can summarize a partial run.",
        do_not_use_when="hdWGCNA analysis has not run yet or the hdWGCNA output directory is unavailable.",
        required_inputs="hdwgcna_output_dir. Optional narration_markdown can add interpretation supported by the saved evidence.",
        path_assumptions="hdwgcna_output_dir points to an existing hdWGCNA output directory and report_output_path is writable when provided.",
        output="Rendered HTML report path, R Markdown path, command details, report artifacts, and step summaries.",
        common_next_step="Review the generated HTML report plus linked hdWGCNA PDF plots and tables.",
    ),
    'inspect_seurat_metadata': _tool_description(
        purpose="Inspect a Seurat RDS object's metadata columns, preview rows, unique values, assays, reductions, identities, and attributes.",
        use_when="Required metadata fields such as sample_column, sample_ids, annotation_column, condition_column, or group_name are unknown.",
        do_not_use_when="The user already provided exact metadata values and wants analysis execution.",
        required_inputs="seurat_rds_path.",
        path_assumptions="seurat_rds_path is a container-visible absolute path from the MCP server runtime.",
        output="Metadata column names, preview rows, unique values, object attributes, and output file paths.",
        common_next_step="Use the discovered metadata values to configure the relevant hdWGCNA step.",
    ),
    'initialize_hdwgcna_environment': _hdwgcna_step_description(
        "Initialize hdWGCNA output directories and threading settings.",
        "Starting a modular hdWGCNA workflow and preparing the output area.",
        "Call prepare_hdwgcna_data.",
        needs_state=False,
    ),
    'prepare_hdwgcna_data': _tool_description(
        purpose="Load a Seurat RDS object and create the initial hdWGCNA state.",
        use_when="Beginning hdWGCNA from an input Seurat object.",
        do_not_use_when="The user already has a prepared hdWGCNA state or object.",
        required_inputs="input_rds_path, output_dir, and group_name.",
        path_assumptions="input_rds_path and output_dir are container-visible paths from the MCP server runtime.",
        output="Prepared hdWGCNA state_rds_path plus script/result paths.",
        common_next_step="Call create_hdwgcna_metacells.",
    ),
    'create_hdwgcna_metacells': _hdwgcna_step_description(
        "Run SetupForWGCNA and metacell construction.",
        "hdWGCNA data preparation is complete and metacells are needed.",
        "Call test_hdwgcna_soft_powers.",
    ),
    'test_hdwgcna_soft_powers': _hdwgcna_step_description(
        "Set expression data and test candidate WGCNA soft powers.",
        "Metacells exist and the user needs soft-power diagnostics.",
        "Call select_hdwgcna_soft_power.",
    ),
    'select_hdwgcna_soft_power': _hdwgcna_step_description(
        "Select an hdWGCNA soft power from tested power results.",
        "TestSoftPowers has completed and a power should be chosen using r2_threshold.",
        "Use the soft_power that the user gave. If the user gave none, show the suggested power and its R² to the user and ask before calling construct_hdwgcna_network.",
    ),
    'construct_hdwgcna_network': _hdwgcna_step_description(
        "Construct an hdWGCNA co-expression network after soft-power testing and selection.",
        "The object has completed preparation, metacells, TestSoftPowers, and soft-power selection.",
        "Call calculate_hdwgcna_module_connectivity.",
    ),
    'calculate_hdwgcna_module_connectivity': _hdwgcna_step_description(
        "Compute module eigengenes and intramodular connectivity.",
        "A network has been constructed and module connectivity metrics are needed.",
        "Call export_hdwgcna_modules.",
    ),
    'export_hdwgcna_modules': _hdwgcna_step_description(
        "Export hdWGCNA module assignments.",
        "Module assignments need to be written as tables after connectivity calculation.",
        "Call export_hdwgcna_hub_genes.",
    ),
    'export_hdwgcna_hub_genes': _hdwgcna_step_description(
        "Export top hdWGCNA hub genes by module.",
        "Module assignments exist and hub gene tables are needed.",
        "Call plot_hdwgcna_kmes.",
    ),
    'plot_hdwgcna_kmes': _hdwgcna_step_description(
        "Plot kME score distributions by module.",
        "Hub/module connectivity results exist and kME visualization is requested.",
        "Call plot_hdwgcna_module_activity_umap.",
    ),
    'plot_hdwgcna_module_activity_umap': _hdwgcna_step_description(
        "Plot module eigengene activity on a UMAP reduction.",
        "Module activity needs visualization across cells.",
        "Call plot_hdwgcna_module_correlogram.",
    ),
    'plot_hdwgcna_module_correlogram': _hdwgcna_step_description(
        "Generate an hdWGCNA module correlogram.",
        "Module eigengene correlation visualization is needed.",
        "Call compute_hdwgcna_module_scores.",
    ),
    'compute_hdwgcna_module_scores': _hdwgcna_step_description(
        "Compute and visualize single-cell module scores.",
        "The user needs per-cell module scores after module detection.",
        "Call run_hdwgcna_enrichment_analysis.",
    ),
    'run_hdwgcna_enrichment_analysis': _hdwgcna_step_description(
        "Run Enrichr enrichment analysis for hdWGCNA modules.",
        "Module gene sets exist and pathway/function enrichment is requested.",
        "Call plot_hdwgcna_hub_gene_network or save_hdwgcna_results.",
    ),
    'plot_hdwgcna_hub_gene_network': _hdwgcna_step_description(
        "Plot the hdWGCNA hub gene co-expression network.",
        "Hub gene network visualization is requested.",
        "Call plot_hdwgcna_gene_network_umap.",
    ),
    'plot_hdwgcna_gene_network_umap': _hdwgcna_step_description(
        "Run and plot hdWGCNA gene co-expression network UMAP.",
        "The user needs module gene-network UMAP visualization.",
        "Call save_hdwgcna_results.",
    ),
    'save_hdwgcna_results': _hdwgcna_step_description(
        "Save the final hdWGCNA Seurat object and export final tables.",
        "The modular workflow is complete and final outputs should be persisted.",
        "Review final tables and plots.",
    ),
}
