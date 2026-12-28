from __future__ import annotations

import json
import re
import subprocess
from collections.abc import Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable

from hdwgcna_mcp_app import __version__
from hdwgcna_mcp_app.runners.history import keep_previous, remove_leftovers


ProcessRunner = Callable[[Sequence[str], Path], object]


HDWGCNA_STEPS = [
    "setup_environment",
    "prepare_data",
    "setup_metacells",
    "test_soft_powers",
    "select_soft_power",
    "construct_network",
    "module_connectivity",
    "export_modules",
    "export_hub_genes",
    "plot_kmes",
    "plot_module_activity_umap",
    "plot_module_correlogram",
    "compute_module_scores",
    "plot_hub_gene_network",
    "plot_gene_network_umap",
    "enrichment_analysis",
    "save_results",
]


STEP_STATE_FILENAMES = {
    "setup_environment": None,
    "prepare_data": "02_prepare_data.rds",
    "setup_metacells": "02_prepare_data.rds",
    "test_soft_powers": "03_network.rds",
    "select_soft_power": None,
    "construct_network": "03_network.rds",
    "module_connectivity": "04_module_analysis.rds",
    "export_modules": None,
    "export_hub_genes": None,
    "plot_kmes": None,
    "plot_module_activity_umap": None,
    "plot_module_correlogram": None,
    "compute_module_scores": "04_module_analysis.rds",
    "enrichment_analysis": "analyzed_hdwgcna_seurat.rds",
    "plot_hub_gene_network": None,
    "plot_gene_network_umap": "04_module_analysis.rds",
    "save_results": None,
}


# Each analysis page updates one object. Downstream uses the final output
# directly rather than retaining another copy under state/.
ATOMIC_SAVE_RDS_R = r"""atomic_save_rds <- function(object, path) {
  temporary <- tempfile(pattern = ".hdwgcna-state-", tmpdir = dirname(path))
  on.exit(unlink(temporary), add = TRUE)
  saveRDS(object, temporary)
  if (!file.rename(temporary, path)) stop("Could not replace Seurat checkpoint: ", path)
}"""


@dataclass(frozen=True)
class HDWGCNAStepRequest:
    output_dir: Path
    group_name: str
    input_rds_path: Path | None = None
    state_rds_path: Path | None = None
    n_threads: int = 10
    wgcna_name: str = "WGCNA"
    plots_dir: str = "plots"
    sample_column: str = "orig.ident"
    annotation_column: str = "final_annotation"
    condition_column: str = "condition"
    group_by: list[str] = field(default_factory=lambda: ["final_annotation", "orig.ident", "condition"])
    ident_group: str | None = None
    reduction: str = "integrated.cca"
    umap_reduction: str = "umap.cca"
    assay: str = "RNA"
    slot: str = "data"
    gene_select: str = "fraction"
    fraction: float = 0.05
    metacell_k: int = 20
    max_shared: int = 10
    min_cells: int = 100
    target_metacells: int = 1000
    network_type: str = "signed"
    tom_type: str = "signed"
    cor_type: str = "pearson"
    soft_power: int | None = None
    r2_threshold: float = 0.8
    min_module_size: int = 30
    merge_cut_height: float = 0.25
    n_hubs: int = 10
    n_other: int = 5
    edge_prop: float = 0.75
    module_umap_edge_prop: float = 0.05
    module_umap_label_hubs: int = 5
    module_score_n_genes: int = 25
    module_score_method: str = "UCell"
    enrichr_dbs: list[str] = field(default_factory=lambda: ["GO_Biological_Process_2021", "GO_Cellular_Component_2021", "GO_Molecular_Function_2021", "WikiPathways_2019_Mouse", "KEGG_2019_Mouse"])
    enrichr_max_genes: int = 100
    enrichr_n_terms: int = 10

    def __post_init__(self) -> None:
        object.__setattr__(self, "output_dir", Path(self.output_dir).expanduser().resolve())
        if self.input_rds_path is not None:
            object.__setattr__(self, "input_rds_path", Path(self.input_rds_path).expanduser().resolve())
        if self.state_rds_path is not None:
            object.__setattr__(self, "state_rds_path", Path(self.state_rds_path).expanduser().resolve())
        if self.n_threads < 1:
            raise ValueError("n_threads must be at least 1")
        if self.soft_power is not None and self.soft_power < 1:
            raise ValueError("soft_power must be at least 1")
        if self.metacell_k < 1:
            raise ValueError("metacell_k must be at least 1")
        if self.max_shared < 1:
            raise ValueError("max_shared must be at least 1")
        if self.min_cells < 1:
            raise ValueError("min_cells must be at least 1")
        if self.target_metacells < 1:
            raise ValueError("target_metacells must be at least 1")
        if not self.group_name.strip():
            raise ValueError("group_name must not be empty")
        if self.cor_type not in {"pearson", "bicor"}:
            raise ValueError("cor_type must be 'pearson' or 'bicor'")


@dataclass(frozen=True)
class HDWGCNAStepResult:
    step: str
    output_dir: Path
    script_path: Path
    result_json_path: Path
    command: list[str]
    state_rds_path: Path | None = None
    artifacts: list[dict[str, Any]] = field(default_factory=list)
    summary: dict[str, Any] = field(default_factory=dict)

    def to_mcp_response(self) -> dict[str, Any]:
        response: dict[str, Any] = {
            "step": self.step,
            "output_dir": str(self.output_dir),
            "script_path": str(self.script_path),
            "result_json_path": str(self.result_json_path),
            "command": self.command,
            "artifacts": self.artifacts,
            "summary": self.summary,
        }
        if self.state_rds_path is not None:
            response["state_rds_path"] = str(self.state_rds_path)
        return response


class HDWGCNARunner:
    def __init__(self, process_runner: ProcessRunner | None = None) -> None:
        self._process_runner = process_runner or _run_process

    def run_step(self, step: str, request: HDWGCNAStepRequest) -> HDWGCNAStepResult:
        if step not in HDWGCNA_STEPS:
            raise ValueError(f"Unknown hdWGCNA step: {step}")
        if step == "construct_network" and request.soft_power is None:
            raise ValueError("soft_power is required to construct the network")
        if step == "prepare_data" and request.input_rds_path is not None and not request.input_rds_path.exists():
            raise FileNotFoundError(f"Input Seurat RDS file does not exist: {request.input_rds_path}")
        if step != "prepare_data" and request.state_rds_path is not None and not request.state_rds_path.exists():
            raise FileNotFoundError(f"hdWGCNA state RDS file does not exist: {request.state_rds_path}")

        scripts_dir = request.output_dir / "scripts"
        results_dir = request.output_dir / "results"
        for directory in (
            scripts_dir,
            results_dir,
            request.output_dir / "state",
            request.output_dir / request.plots_dir,
            request.output_dir / "tables",
            request.output_dir / "enrichr_plots",
        ):
            directory.mkdir(parents=True, exist_ok=True)

        script_path = scripts_dir / f"{step}.R"
        result_json_path = results_dir / f"{step}_result.json"
        kept = keep_previous(request.output_dir, step)
        result_json_path.unlink(missing_ok=True)
        script_path.write_text(render_hdwgcna_script(step, request, result_json_path), encoding="utf-8")

        command = ["Rscript", str(script_path)]
        try:
            process = self._process_runner(command, request.output_dir)
        except subprocess.CalledProcessError as exc:
            details = "\n".join(part for part in (exc.stdout, exc.stderr) if part)
            (results_dir / f"{step}.log").write_text(details, encoding="utf-8")
            message = (exc.stderr or exc.stdout or str(exc)).strip()[-2000:]
            raise RuntimeError(f"hdWGCNA {step} failed (R exit {exc.returncode}): {message}") from exc
        if isinstance(process, subprocess.CompletedProcess):
            details = "\n".join(part for part in (process.stdout, process.stderr) if part)
            (results_dir / f"{step}.log").write_text(details, encoding="utf-8")

        if not result_json_path.exists():
            raise RuntimeError(f"hdWGCNA step completed without result JSON: {result_json_path}")

        payload = json.loads(result_json_path.read_text(encoding="utf-8"))
        state_rds_path = payload.get("state_rds_path")
        remove_leftovers(request.output_dir, kept, payload.get("artifacts") or [], request.state_rds_path)
        return HDWGCNAStepResult(
            step=step,
            output_dir=request.output_dir,
            script_path=script_path,
            result_json_path=result_json_path,
            command=command,
            state_rds_path=Path(state_rds_path) if state_rds_path else request.state_rds_path,
            artifacts=payload.get("artifacts", []),
            summary=payload.get("summary", {}),
        )


def render_hdwgcna_script(step: str, request: HDWGCNAStepRequest, result_json_path: Path) -> str:
    if step not in HDWGCNA_STEPS:
        raise ValueError(f"Unknown hdWGCNA step: {step}")

    body = render_hdwgcna_step_body(step, request)
    return "\n".join(
        [
            "suppressPackageStartupMessages({",
            "  library(hdWGCNA, attach.required = FALSE)",
            "  library(WGCNA)",
            "  library(Seurat)",
            "  library(tidyverse)",
            "  library(cowplot)",
            "  library(patchwork)",
            "  library(igraph)",
            "  library(enrichR)" if step == "enrichment_analysis" else "",
            "  library(jsonlite)",
            "})",
            "",
            f"app_version <- {_r_string(__version__)}",
            f"random_seed <- {RANDOM_SEED}",
            "set.seed(random_seed)",
            "",
            f"step_name <- {_r_string(step)}",
            f"output_dir <- {_r_string(str(request.output_dir))}",
            f"input_rds_path <- {_r_string(str(request.input_rds_path)) if request.input_rds_path is not None else 'NULL'}",
            f"state_rds_path <- {_r_string(str(request.state_rds_path)) if request.state_rds_path is not None else 'NULL'}",
            f"plots_dir <- file.path(output_dir, {_r_string(request.plots_dir)})",
            "tables_dir <- file.path(output_dir, \"tables\")",
            "state_dir <- file.path(output_dir, \"state\")",
            "enrichr_dir <- file.path(output_dir, \"enrichr_plots\")",
            f"result_json_path <- {_r_string(str(result_json_path))}",
            f"n_threads <- {request.n_threads}",
            f"wgcna_name <- {_r_string(request.wgcna_name)}",
            f"sample_column <- {_r_string(request.sample_column)}",
            f"annotation_column <- {_r_string(request.annotation_column)}",
            f"condition_column <- {_r_string(request.condition_column)}",
            f"group_name <- {_r_string(request.group_name)}",
            f"group_by <- c({_r_vector(request.group_by)})",
            f"ident_group <- {_r_string(request.ident_group or request.annotation_column)}",
            f"reduction <- {_r_string(request.reduction)}",
            f"umap_reduction <- {_r_string(request.umap_reduction)}",
            f"assay_name <- {_r_string(request.assay)}",
            f"slot_name <- {_r_string(request.slot)}",
            f"gene_select <- {_r_string(request.gene_select)}",
            f"fraction <- {request.fraction}",
            f"metacell_k <- {request.metacell_k}",
            f"max_shared <- {request.max_shared}",
            f"min_cells <- {request.min_cells}",
            f"target_metacells <- {request.target_metacells}",
            f"network_type <- {_r_string(request.network_type)}",
            f"tom_type <- {_r_string(request.tom_type)}",
            f"cor_type <- {_r_string(request.cor_type)}",
            f"soft_power <- {request.soft_power if request.soft_power is not None else 'NULL'}",
            f"r2_threshold <- {request.r2_threshold}",
            f"min_module_size <- {request.min_module_size}",
            f"merge_cut_height <- {request.merge_cut_height}",
            f"n_hubs <- {request.n_hubs}",
            f"n_other <- {request.n_other}",
            f"edge_prop <- {request.edge_prop}",
            f"module_umap_edge_prop <- {request.module_umap_edge_prop}",
            f"module_umap_label_hubs <- {request.module_umap_label_hubs}",
            f"module_score_n_genes <- {request.module_score_n_genes}",
            f"module_score_method <- {_r_string(request.module_score_method)}",
            f"enrichr_dbs <- c({_r_vector(request.enrichr_dbs)})",
            f"enrichr_max_genes <- {request.enrichr_max_genes}",
            f"enrichr_n_terms <- {request.enrichr_n_terms}",
            "dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)",
            "dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)",
            "dir.create(state_dir, recursive = TRUE, showWarnings = FALSE)",
            "dir.create(enrichr_dir, recursive = TRUE, showWarnings = FALSE)",
            "artifacts <- list()",
            "summary <- list()",
            "add_artifact <- function(path, type) {",
            "  artifacts[[length(artifacts) + 1]] <<- list(",
            "    path = normalizePath(path, winslash = \"/\", mustWork = FALSE),",
            "    type = type,",
            "    step = step_name",
            "  )",
            "}",
            "",
            ATOMIC_SAVE_RDS_R,
            body,
            "",
            SOFTWARE_VERSIONS_R,
            "payload <- list(",
            "  step = step_name,",
            "  state_rds_path = state_rds_path,",
            "  artifacts = artifacts,",
            "  summary = summary,",
            "  software = software",
            ")",
            "write_json(payload, result_json_path, auto_unbox = TRUE, pretty = TRUE, null = \"null\")",
            "",
        ]
    )


# One seed for every script, so that plots with random layouts or sampled edges can be reproduced.
RANDOM_SEED = 1

# R and package versions that produced a result; stored with that result.
SOFTWARE_VERSIONS_R = """loaded_packages <- sort(loadedNamespaces())
software <- list(
  hdwgcna_mcp_app = app_version,
  r = R.version.string,
  platform = R.version$platform,
  random_seed = random_seed,
  packages = setNames(lapply(loaded_packages, function(p) as.character(utils::packageVersion(p))), loaded_packages)
)"""


METACELL_COUNTS_R = r"""metacell_metadata <- metacell_obj@meta.data
if (!ident_group %in% colnames(metacell_metadata)) stop("Metacell identity column is missing from metacell metadata.")
count_labels <- as.character(metacell_metadata[[ident_group]])
count_labels[is.na(count_labels) | trimws(count_labels) == ""] <- "Unassigned"
metacell_counts <- as.data.frame(table(count_labels), stringsAsFactors = FALSE)
colnames(metacell_counts) <- c("cell_group", "metacells")
metacell_counts <- metacell_counts[order(-metacell_counts$metacells, metacell_counts$cell_group), , drop = FALSE]
metacell_counts$cell_group <- factor(metacell_counts$cell_group, levels = metacell_counts$cell_group)
count_plot <- ggplot(metacell_counts, aes(x = cell_group, y = metacells, fill = cell_group)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = metacells), vjust = -0.4, fontface = "bold", size = 4) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  scale_fill_manual(values = setNames(grDevices::hcl.colors(nrow(metacell_counts), "Spectral"), levels(metacell_counts$cell_group))) +
  labs(title = "Metacell distribution across cell groups", x = ident_group, y = "Number of metacells") +
  theme_minimal(base_size = 13) +
  theme(legend.position = "none", panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
        axis.text.x = element_text(angle = 30, hjust = 1), plot.title = element_text(face = "bold"))
metacell_counts_plot_path <- file.path(plots_dir, "metacell_counts.png")
ggsave(metacell_counts_plot_path, plot = count_plot, width = max(8, min(20, nrow(metacell_counts) * 0.8)), height = 5, dpi = 300)
add_artifact(metacell_counts_plot_path, "metacell_counts_png")
metacell_counts_path <- file.path(tables_dir, "metacell_counts.csv")
write.csv(metacell_counts, metacell_counts_path, row.names = FALSE)
add_artifact(metacell_counts_path, "metacell_counts_csv")"""


TOM_PATH_REPAIR_R = """net <- GetNetworkData(seurat_obj, wgcna_name = wgcna_name)
if (!is.null(net$TOMFiles) && length(net$TOMFiles) > 0) {
  current_tom <- net$TOMFiles[[1]]
  expected_tom <- file.path(output_dir, "TOM", basename(current_tom))
  if (!file.exists(current_tom) && file.exists(expected_tom)) {
    net$TOMFiles[[1]] <- normalizePath(expected_tom, winslash = "/")
    seurat_obj <- SetNetworkData(seurat_obj, net, wgcna_name = wgcna_name)
  }
}"""


def render_hdwgcna_step_body(step: str, request: HDWGCNAStepRequest) -> str:
    state_filename = STEP_STATE_FILENAMES[step]
    state_directory = "output_dir" if state_filename == "analyzed_hdwgcna_seurat.rds" else "state_dir"
    next_state_line = (
        f"state_rds_path <- file.path({state_directory}, {_r_string(state_filename)})\natomic_save_rds(seurat_obj, state_rds_path)\nadd_artifact(state_rds_path, \"hdwgcna_state_rds\")"
        if state_filename is not None
        else ""
    )
    repair_tom_path = TOM_PATH_REPAIR_R

    if step == "setup_environment":
        return """enableWGCNAThreads(nThreads = n_threads)
summary <- list(n_threads = n_threads)"""
    if step == "prepare_data":
        return f"""seurat_obj <- readRDS(input_rds_path)
metadata_columns <- colnames(seurat_obj@meta.data)
summary <- list(
  metadata_columns = metadata_columns,
  annotation_counts = as.list(table(seurat_obj@meta.data[[annotation_column]])),
  condition_counts = as.list(table(seurat_obj@meta.data[[condition_column]]))
)
{next_state_line}"""
    if step == "setup_metacells":
        return f"""seurat_obj <- readRDS(state_rds_path)
n_cells_read <- ncol(seurat_obj)
if (!annotation_column %in% colnames(seurat_obj@meta.data)) stop("Cell annotation column is missing from Seurat metadata.")
cells_use <- rownames(seurat_obj@meta.data)[which(as.character(seurat_obj@meta.data[[annotation_column]]) == group_name)]
if (length(cells_use) == 0) stop("No cells match the selected cell group.")
seurat_obj <- SetupForWGCNA(seurat_obj, gene_select = gene_select, fraction = fraction, wgcna_name = wgcna_name)
seurat_obj <- MetacellsByGroups(
  seurat_obj = seurat_obj,
  group.by = group_by,
  cells.use = cells_use,
  k = metacell_k,
  max_shared = max_shared,
  min_cells = min_cells,
  target_metacells = target_metacells,
  reduction = reduction,
  ident.group = ident_group
)
seurat_obj <- NormalizeMetacells(seurat_obj)
metacell_obj <- GetMetacellObject(seurat_obj, wgcna_name = wgcna_name)
n_metacells_created <- ncol(metacell_obj)
metacell_plot_mode <- "UMAP"
p_metacells <- tryCatch({{
  features_for_plot <- VariableFeatures(seurat_obj)
  if (n_metacells_created < 6 || length(features_for_plot) < 3) stop("Too few metacells or variable genes for UMAP")
  plot_obj <- metacell_obj
  features_for_plot <- intersect(features_for_plot, rownames(plot_obj))
  if (length(features_for_plot) < 3) stop("Too few shared variable genes for UMAP")
  VariableFeatures(plot_obj) <- features_for_plot
  plot_dims <- min(15, n_metacells_created - 2, length(features_for_plot) - 1)
  plot_obj <- ScaleData(plot_obj, features = features_for_plot, verbose = FALSE)
  plot_obj <- RunPCA(plot_obj, features = features_for_plot, npcs = plot_dims, verbose = FALSE)
  plot_obj <- RunUMAP(plot_obj, reduction = "pca", dims = seq_len(plot_dims), n.neighbors = min(15, n_metacells_created - 1), verbose = FALSE)
  p_sample <- DimPlot(plot_obj, reduction = "umap", group.by = sample_column) + ggtitle("By sample")
  p_condition <- DimPlot(plot_obj, reduction = "umap", group.by = condition_column) + ggtitle("By condition")
  p_sample + p_condition
}}, error = function(e) {{
  metacell_plot_mode <<- "sample_condition_counts"
  plot_meta <- metacell_obj@meta.data
  plot_meta$sample_label <- if (sample_column %in% colnames(plot_meta)) as.character(plot_meta[[sample_column]]) else "All samples"
  plot_meta$condition_label <- if (condition_column %in% colnames(plot_meta)) as.character(plot_meta[[condition_column]]) else "All conditions"
  ggplot(plot_meta, aes(x = sample_label, fill = condition_label)) +
    geom_bar(position = "dodge") +
    labs(x = "Sample", y = "Metacells", fill = "Condition") +
    theme_minimal() + theme(axis.text.x = element_text(angle = 30, hjust = 1))
}})
metacell_plot_path <- file.path(plots_dir, "metacell_distribution.png")
ggsave(metacell_plot_path, plot = p_metacells, width = 10, height = 5, dpi = 300)
add_artifact(metacell_plot_path, "metacell_distribution_png")
{METACELL_COUNTS_R}
summary <- list(
  wgcna_name = wgcna_name,
  group_by = group_by,
  ident_group = ident_group,
  group_name = group_name,
  annotation_column = annotation_column,
  sample_column = sample_column,
  condition_column = condition_column,
  metacell_k = metacell_k,
  max_shared = max_shared,
  min_cells = min_cells,
  target_metacells = target_metacells,
  reduction = reduction,
  n_input_cells = n_cells_read,
  n_cells_read = n_cells_read,
  n_cells_selected = length(cells_use),
  n_metacells = n_metacells_created,
  n_metacells_created = n_metacells_created,
  metacell_plot_mode = metacell_plot_mode,
  metacell_group_column = ident_group,
  n_metacell_groups = nrow(metacell_counts),
  metacells_by_group = as.list(setNames(metacell_counts$metacells, as.character(metacell_counts$cell_group)))
)
{next_state_line}"""
    if step == "test_soft_powers":
        return f"""seurat_obj <- readRDS(state_rds_path)
seurat_obj <- SetDatExpr(seurat_obj, group_name = group_name, group.by = annotation_column, assay = assay_name, slot = slot_name)
seurat_obj <- TestSoftPowers(seurat_obj, networkType = network_type)
plot_list <- PlotSoftPowers(seurat_obj)
p_softpower <- wrap_plots(plot_list, ncol = 2)
soft_power_path <- file.path(plots_dir, "soft_power.png")
ggsave(soft_power_path, plot = p_softpower, width = 10, height = 5, dpi = 300)
add_artifact(soft_power_path, "soft_power_png")
power_table <- GetPowerTable(seurat_obj)
soft_power_table_path <- file.path(tables_dir, "soft_power_table.csv")
write.csv(power_table, soft_power_table_path, row.names = FALSE)
add_artifact(soft_power_table_path, "soft_power_table_csv")
summary <- list(network_type = network_type, tested_powers = power_table$Power)
{next_state_line}"""
    if step == "select_soft_power":
        return """seurat_obj <- readRDS(state_rds_path)
select_soft_power <- function(seurat_obj, r2_threshold = 0.8) {
  power_table <- GetPowerTable(seurat_obj)
  suitable_powers <- power_table %>%
    filter(SFT.R.sq >= r2_threshold) %>%
    arrange(Power)

  if (nrow(suitable_powers) == 0) {
    warning(
      "No soft power meets the R^2 threshold. Consider lowering the threshold.",
      " Choosing the power with the highest R^2 value instead."
    )
    best_idx <- which.max(power_table$SFT.R.sq)
    selected_power <- power_table$Power[best_idx]
    selected_r2 <- power_table$SFT.R.sq[best_idx]
    selected_mean_connectivity <- power_table$mean.k.[best_idx]
  } else {
    selected_power <- suitable_powers$Power[1]
    selected_r2 <- suitable_powers$SFT.R.sq[1]
    selected_mean_connectivity <- suitable_powers$mean.k.[1]
  }

  message(
    "Selected soft power: ", selected_power,
    " with R^2: ", selected_r2,
    " and mean connectivity: ", selected_mean_connectivity
  )
  list(
    selected_soft_power = selected_power,
    selected_r2 = selected_r2,
    selected_mean_connectivity = selected_mean_connectivity
  )
}

selected <- select_soft_power(seurat_obj, r2_threshold = r2_threshold)
summary <- selected
summary$r2_threshold <- r2_threshold"""
    if step == "construct_network":
        return f"""seurat_obj <- readRDS(state_rds_path)
seurat_obj <- ConstructNetwork(
  seurat_obj,
  soft_power = soft_power,
  tom_outdir = file.path(output_dir, "TOM"),
  tom_name = "network",
  overwrite_tom = TRUE,
  networkType = network_type,
  TOMType = tom_type,
  corType = cor_type,
  minModuleSize = min_module_size,
  mergeCutHeight = merge_cut_height
)
{repair_tom_path}
net <- GetNetworkData(seurat_obj, wgcna_name = wgcna_name)
for (tom_file in net$TOMFiles) {{
  if (file.exists(tom_file)) add_artifact(tom_file, "tom_rda")
}}
dendrogram_path <- file.path(plots_dir, "dendrogram.png")
png(dendrogram_path, width = 3000, height = 1500, res = 300)
PlotDendrogram(seurat_obj, main = paste(group_name, "hdWGCNA Dendrogram"))
dev.off()
add_artifact(dendrogram_path, "dendrogram_png")
network_modules <- GetModules(seurat_obj, wgcna_name = wgcna_name)
network_power_table <- GetPowerTable(seurat_obj)
used_power <- network_power_table[network_power_table$Power == soft_power, , drop = FALSE]
summary <- list(soft_power = soft_power, cor_type = cor_type,
  n_modules = length(setdiff(unique(as.character(network_modules$module)), "grey")),
  n_network_genes = nrow(network_modules),
  used_power_r2 = if (nrow(used_power)) used_power$SFT.R.sq[[1]] else NULL,
  used_power_mean_connectivity = if (nrow(used_power)) used_power$mean.k.[[1]] else NULL)
{next_state_line}"""
    if step == "module_connectivity":
        return f"""seurat_obj <- readRDS(state_rds_path)
seurat_obj <- ScaleData(seurat_obj, features = VariableFeatures(seurat_obj))
seurat_obj <- ModuleEigengenes(seurat_obj, group.by.vars = sample_column)
seurat_obj <- ModuleConnectivity(seurat_obj, group.by = annotation_column, group_name = group_name)
summary <- list(group_name = group_name)
{next_state_line}"""
    if step == "export_modules":
        return """seurat_obj <- readRDS(state_rds_path)
modules <- GetModules(seurat_obj, wgcna_name = wgcna_name)
modules_path <- file.path(tables_dir, "modules.csv")
write.csv(modules, modules_path, row.names = FALSE)
add_artifact(modules_path, "modules_csv")
summary <- list(n_modules_rows = nrow(modules))"""
    if step == "export_hub_genes":
        return """seurat_obj <- readRDS(state_rds_path)
hub_df <- GetHubGenes(seurat_obj, n_hubs = n_hubs)
hub_path <- file.path(tables_dir, "hub_genes.csv")
write.csv(hub_df, hub_path, row.names = FALSE)
add_artifact(hub_path, "hub_genes_csv")
summary <- list(n_hub_gene_rows = nrow(hub_df), n_hubs = n_hubs)"""
    if step == "plot_kmes":
        return """seurat_obj <- readRDS(state_rds_path)
p_kme <- PlotKMEs(seurat_obj, ncol = 5)
kme_path <- file.path(plots_dir, "kme_distributions.png")
ggsave(kme_path, plot = p_kme, width = 14, height = 8, dpi = 300)
add_artifact(kme_path, "kme_distributions_png")
summary <- list(plot = "kme_distributions")"""
    if step == "plot_module_activity_umap":
        return """seurat_obj <- readRDS(state_rds_path)
plot_list_hme <- ModuleFeaturePlot(seurat_obj, features = "hMEs", order = TRUE, reduction = umap_reduction)
stopifnot(length(plot_list_hme) > 0)
p_hme <- wrap_plots(plot_list_hme, ncol = 4)
hme_path <- file.path(plots_dir, "module_eigengene_umap.png")
ggsave(hme_path, plot = p_hme, width = 16, height = 12, dpi = 300)
add_artifact(hme_path, "module_eigengene_umap_png")
summary <- list(reduction = umap_reduction)"""
    if step == "plot_module_correlogram":
        return """seurat_obj <- readRDS(state_rds_path)
correlogram_path <- file.path(plots_dir, "module_correlogram.png")
png(correlogram_path, width = 2400, height = 2100, res = 300)
ModuleCorrelogram(seurat_obj)
dev.off()
add_artifact(correlogram_path, "module_correlogram_png")
summary <- list(plot = "module_correlogram")"""
    if step == "compute_module_scores":
        return f"""seurat_obj <- readRDS(state_rds_path)
seurat_obj <- ModuleExprScore(seurat_obj, n_genes = module_score_n_genes, method = module_score_method)
plot_list_scores <- ModuleFeaturePlot(
  seurat_obj,
  features = "scores",
  order = TRUE,
  ucell = module_score_method == "UCell",
  reduction = umap_reduction
)
p_scores <- wrap_plots(plot_list_scores, ncol = 4)
scores_path <- file.path(plots_dir, "module_scores_umap.png")
ggsave(scores_path, plot = p_scores, width = 16, height = 12, dpi = 300)
add_artifact(scores_path, "module_scores_umap_png")
summary <- list(method = module_score_method, n_genes = module_score_n_genes)
{next_state_line}"""
    if step == "enrichment_analysis":
        return f"""seurat_obj <- readRDS(state_rds_path)
seurat_obj <- RunEnrichr(seurat_obj, dbs = enrichr_dbs, max_genes = enrichr_max_genes, wgcna_name = wgcna_name)
enrich_df <- GetEnrichrTable(seurat_obj, wgcna_name = wgcna_name)
enrichment_path <- file.path(tables_dir, "enrichment.csv")
write.csv(enrich_df, enrichment_path, row.names = FALSE)
add_artifact(enrichment_path, "enrichment_csv")
EnrichrBarPlot(
  seurat_obj,
  outdir = enrichr_dir,
  n_terms = enrichr_n_terms,
  plot_size = c(5, 7),
  logscale = TRUE
)
for (path in list.files(enrichr_dir, full.names = TRUE)) {{
  add_artifact(path, "enrichr_plot")
}}
summary <- list(analysis_scope = "all modules", databases = enrichr_dbs, n_enrichment_rows = nrow(enrich_df))
{next_state_line}"""
    if step == "plot_hub_gene_network":
        return f"""seurat_obj <- readRDS(state_rds_path)
{repair_tom_path}
options(future.globals.maxSize = 64 * 1024^3)
hub_network_path <- file.path(plots_dir, "hub_gene_network.png")
png(hub_network_path, width = 3000, height = 3000, res = 300)
HubGeneNetworkPlot(seurat_obj, n_hubs = min(3, n_hubs), n_other = n_other, edge_prop = edge_prop, mods = "all")
dev.off()
add_artifact(hub_network_path, "hub_gene_network_png")
summary <- list(n_hubs = min(3, n_hubs), n_other = n_other, edge_prop = edge_prop)"""
    if step == "plot_gene_network_umap":
        return f"""seurat_obj <- readRDS(state_rds_path)
{repair_tom_path}
options(future.globals.maxSize = 64 * 1024^3)
future::plan(future::sequential)
seurat_obj <- RunModuleUMAP(seurat_obj, n_hubs = n_hubs, n_neighbors = 15, min_dist = 0.1)
gene_network_umap_path <- file.path(plots_dir, "gene_network_umap.png")
png(gene_network_umap_path, width = 3000, height = 2700, res = 300)
ModuleUMAPPlot(
  seurat_obj,
  edge_prop = module_umap_edge_prop,
  label_hubs = module_umap_label_hubs,
  keep_grey_edges = FALSE
)
dev.off()
add_artifact(gene_network_umap_path, "gene_network_umap_png")
summary <- list(n_hubs = n_hubs)
{next_state_line}"""
    if step == "save_results":
        return """seurat_obj <- readRDS(state_rds_path)
final_rds_path <- file.path(output_dir, "analyzed_hdwgcna_seurat.rds")
atomic_save_rds(seurat_obj, final_rds_path)
add_artifact(final_rds_path, "seurat_hdwgcna_rds")
modules <- tryCatch(GetModules(seurat_obj, wgcna_name = wgcna_name), error = function(e) NULL)
if (!is.null(modules)) {
  modules_path <- file.path(tables_dir, "modules.csv")
  write.csv(modules, modules_path, row.names = FALSE)
  add_artifact(modules_path, "modules_csv")
}
hub_df <- tryCatch(GetHubGenes(seurat_obj, n_hubs = n_hubs), error = function(e) NULL)
if (!is.null(hub_df)) {
  hub_path <- file.path(tables_dir, "hub_genes.csv")
  write.csv(hub_df, hub_path, row.names = FALSE)
  add_artifact(hub_path, "hub_genes_csv")
}
state_rds_path <- final_rds_path
summary <- list(final_rds_path = final_rds_path)"""

    raise ValueError(f"Unknown hdWGCNA step: {step}")


def read_script_settings(path: Path, fields: set[str]) -> dict[str, Any]:
    """Read literal settings from a generated R script without executing it."""
    values: dict[str, Any] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        match = re.fullmatch(r"([a-z_][a-z_0-9]*) <- (.+)", line)
        if not match or match.group(1) not in fields:
            continue
        key, literal = match.groups()
        if literal.startswith('"'):
            try:
                values[key] = json.loads(literal)
            except json.JSONDecodeError:
                continue
        elif re.fullmatch(r"-?\d+(?:\.\d+)?", literal):
            values[key] = float(literal) if "." in literal else int(literal)
        elif key in {"enrichr_dbs", "group_by"} and literal.startswith("c(") and literal.endswith(")"):
            try:
                parsed = json.loads("[" + literal[2:-1] + "]")
                if isinstance(parsed, list) and all(isinstance(item, str) for item in parsed):
                    values[key] = parsed
            except json.JSONDecodeError:
                continue
    return values


def _run_process(command: Sequence[str], cwd: Path) -> subprocess.CompletedProcess[str]:
    return subprocess.run(list(command), cwd=cwd, check=True, text=True, capture_output=True)


def _r_string(value: str) -> str:
    return json.dumps(value)


def _r_vector(values: Sequence[str]) -> str:
    return ", ".join(_r_string(value) for value in values)
