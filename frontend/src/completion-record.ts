export type StepReport = { step: string; summary: Record<string, unknown>; outputs?: string[] };
export type CompletionRecord = { title: string; steps: string; settings: string; results: string; outputs: string[] };

const toolNames: Record<string, string> = {
  setup_environment: "initialize_hdwgcna_environment", prepare_data: "prepare_hdwgcna_data",
  setup_metacells: "create_hdwgcna_metacells", test_soft_powers: "test_hdwgcna_soft_powers",
  select_soft_power: "select_hdwgcna_soft_power", construct_network: "construct_hdwgcna_network",
  module_connectivity: "calculate_hdwgcna_module_connectivity", export_modules: "export_hdwgcna_modules",
  export_hub_genes: "export_hdwgcna_hub_genes", plot_kmes: "plot_hdwgcna_kmes",
  plot_module_activity_umap: "plot_hdwgcna_module_activity_umap", plot_module_correlogram: "plot_hdwgcna_module_correlogram",
  compute_module_scores: "compute_hdwgcna_module_scores", enrichment_analysis: "run_hdwgcna_enrichment_analysis",
  plot_hub_gene_network: "plot_hdwgcna_hub_gene_network", plot_gene_network_umap: "plot_hdwgcna_gene_network_umap",
  save_results: "save_hdwgcna_results", module_network: "generate_hdwgcna_module_network",
};
const text = (value: unknown): string => Array.isArray(value) ? value.join(", ") : String(value ?? "Not reported");
const labels: Record<string, string> = {
  n_cells_selected: "Selected cells", n_metacells_created: "Metacells created", n_metacells: "Metacells created",
  n_input_cells: "Input cells", n_cells_read: "Input cells", selected_soft_power: "Selected soft power",
  selected_r2: "Scale-free fit R²", selected_mean_connectivity: "Mean connectivity",
  n_modules_rows: "Module table rows", n_hub_gene_rows: "Hub gene table rows",
  n_enrichment_rows: "Enrichment result rows",
};
const label = (key: string): string => labels[key] ?? key.replaceAll("_", " ");
const stepLabels: Record<string, string> = {
  module_network: "Generate static module network",
  setup_environment: "Initialize analysis environment", prepare_data: "Prepare Seurat data",
  setup_metacells: "Build and normalize metacells",
  compute_module_scores: "Compute module expression scores",
  test_soft_powers: "Test soft powers", select_soft_power: "Recommend a soft power", construct_network: "Construct co-expression network",
};
const settingLabels: Record<string, string> = {
  selected_module: "Selected module", n_inner: "Inner genes", n_outer: "Outer genes",
  group_name: "Cell group", annotation_column: "Cell annotation column", group_by: "Metacell grouping columns",
  ident_group: "Metacell identity column", metacell_k: "Metacell k", max_shared: "Maximum shared cells",
  min_cells: "Minimum cells per group", target_metacells: "Target metacells per group",
  assay: "Assay", reduction: "Reduction", gene_select: "Gene selection", fraction: "Expression fraction",
  sample_column: "Sample column", condition_column: "Condition column",
  module_score_method: "Scoring method", module_score_n_genes: "Genes per module score",
};
const settingsByPage: Record<string, string[]> = {
  prepare: ["group_name", "annotation_column", "group_by", "ident_group", "metacell_k", "max_shared", "min_cells", "target_metacells", "sample_column", "condition_column", "assay", "reduction", "gene_select", "fraction"],
  network: ["power_selection", "network_type", "tom_type", "cor_type", "r2_threshold", "soft_power", "min_module_size", "merge_cut_height"],
  modules: ["group_name", "sample_column", "n_hubs", "umap_reduction", "module_score_method", "module_score_n_genes", "n_other", "edge_prop", "module_umap_edge_prop", "module_umap_label_hubs"],
  downstream: [ "enrichr_dbs", "enrichr_max_genes", "enrichr_n_terms", "selected_module", "n_inner", "n_outer"],
};
const checks: Record<string, string> = {
  prepare: "Review the metacell plot.", network: "Review the soft-power diagnostics and dendrogram.",
  modules: "Review the global hME activity, module scores, connectivity, correlation and network overviews.",
  downstream: "Enrichment was run for all modules and saved in full. Review the selected module network, hub genes, filtered enrichment results and saved Seurat file.",
};

const outputPurpose = (name: string): string => {
  if (name === "explore_dataset.R" || name.endsWith(".R")) return "R script";
  if (name === "dataset_exploration.json") return "Seurat metadata inspection";
  if (name.endsWith("_result.json")) return "Step summary and output paths";
  if (name.endsWith(".log")) return "Execution log";
  if (name === "analyzed_hdwgcna_seurat.rds") return "Final analyzed Seurat object";
  if (name.endsWith(".rds")) return "Seurat object checkpoint";
  if (name.endsWith(".rda")) return "Topological overlap matrix";
  const purposes: Record<string, string> = {
    "metacell_counts.csv": "Metacell counts by cell group", "soft_power_table.csv": "Tested powers, scale-free fit and connectivity",
    "modules.csv": "Module assignments", "hub_genes.csv": "Hub genes",
    "enrichment.csv": "Enrichment results",
  };
  return purposes[name] ?? (name.endsWith(".png") || name.endsWith(".pdf") ? "Result plot" : "Analysis output");
};

export function outputGroups(paths: string[]): string[] {
  const groups = new Map<string, string[]>();
  for (const path of new Set(paths)) {
    const split = path.lastIndexOf("/");
    const folder = split >= 0 ? path.slice(0, split) || "/" : ".";
    const name = path.slice(split + 1);
    const entries = groups.get(folder) ?? [];
    entries.push(`${name} (${outputPurpose(name)})`);
    groups.set(folder, entries);
  }
  return [...groups].map(([folder, entries]) => `${folder}/ → ${entries.join(", ")}`);
}

export function inspectionRecord(data: Record<string, unknown>, input: string, output: string): CompletionRecord {
  const dims = data.dimensions as { cells?: number; features?: number } | undefined;
  const fields = Array.isArray(data.metadata_colnames) ? data.metadata_colnames : data.metadata_colnames ? [data.metadata_colnames] : [];
  return {
    title: "Inspect data completed",
    steps: "Inspect Seurat metadata (inspect_seurat_metadata)",
    outputs: outputGroups([`${output.replace(/\/$/, "")}/dataset_inspection/explore_dataset.R`, `${output.replace(/\/$/, "")}/dataset_inspection/dataset_exploration.json`]),
    settings: `Seurat file = ${input}; output folder = ${output}`,
    results: `${text(dims?.cells)} cells; ${text(dims?.features)} features; ${fields.length} metadata columns; assays = ${text(data.assays)}; reductions = ${text(data.reductions)}. Review the metadata columns before choosing cells.`,
  };
}

export function analysisRecord(page: string, title: string, reports: StepReport[], settings: Record<string, unknown>, files: string[], output: string): CompletionRecord {
  const steps = reports.map(({ step }) => `${stepLabels[step] ?? label(step)} (${toolNames[step] ?? step})`).join("; ");
  const metrics = reports.flatMap(({ summary }) => Object.entries(summary)
    .filter(([key, value]) => (key.startsWith("n_") || key.startsWith("selected_") || key === "final_rds_path") && value !== undefined
      && !(key === "n_cells_read" && summary.n_input_cells !== undefined)
      && !(key === "n_metacells" && summary.n_metacells_created !== undefined))
    .map(([key, value]) => `${label(key)} = ${text(value)}`));
  let results = `${metrics.length ? metrics.join("; ") + ". " : "Steps completed. "}${checks[page] ?? "Review the saved results."}`;
  if (page === "prepare") {
    const summary = reports.find(report => report.step === "setup_metacells")?.summary ?? {};
    results = `Input cells = ${text(summary.n_input_cells ?? summary.n_cells_read)}; Selected cells = ${text(summary.n_cells_selected)}; Metacells created = ${text(summary.n_metacells_created ?? summary.n_metacells)}. Review the metacell plot${summary.metacell_plot_mode ? ` (${text(summary.metacell_plot_mode)})` : ""} before continuing to network selection.`;
  }
  if (page === "network") {
    const tested = reports.find(report => report.step === "test_soft_powers")?.summary ?? {};
    const recommendation = reports.find(report => report.step === "select_soft_power")?.summary ?? {};
    const network = reports.find(report => report.step === "construct_network")?.summary ?? {};
    const power = network.soft_power ?? settings.soft_power;
    const matchesRecommendation = power === recommendation.selected_soft_power;
    results = `Tested powers = ${text(tested.tested_powers)}; Power used for network = ${text(power)}; Scale-free fit R² = ${text(network.used_power_r2 ?? (matchesRecommendation ? recommendation.selected_r2 : undefined))}; Mean connectivity = ${text(network.used_power_mean_connectivity ?? (matchesRecommendation ? recommendation.selected_mean_connectivity : undefined))}; Modules (excluding grey) = ${text(network.n_modules)}; Network genes = ${text(network.n_network_genes)}. Review the soft-power diagnostics and dendrogram before exploring modules.`;
  }
  return {
    title: `${title} completed`, steps,
    settings: (settingsByPage[page] ?? []).filter(key => settings[key] !== undefined && !(key === "fraction" && settings.gene_select !== "fraction")).map(key => `${settingLabels[key] ?? label(key)} = ${text(settings[key])}`).join("; "),
    outputs: outputGroups([...files, ...reports.flatMap(report => report.outputs ?? [])]),
    results,
  };
}

export function recordMarkdown(record: CompletionRecord): string {
  return `**${record.title}**\nSteps: ${record.steps}\nSettings: ${record.settings}\nResults and checks: ${record.results}\nOutputs:\n${record.outputs.length ? record.outputs.map(group => `- ${group}`).join("\n") : "- No additional output files reported."}`;
}
