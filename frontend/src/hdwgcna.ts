import { genePage, type ModuleGene } from "./module-genes";
import { pathwayOptionKey, pathwayOptionLabel, selectDotplotRows, renderDotplot, isPlottable, manualPathwayEligible, type EnrichmentRow, type ModuleInfo } from "./enrichment-dotplot";
import { App } from "@modelcontextprotocol/ext-apps";
import { analysisRecord, inspectionRecord, recordMarkdown, type CompletionRecord, type StepReport } from "./completion-record";

type OpenResult = {
  analysis_type?: string;
  step_order?: string[];
  input_rds_path?: string | null;
  output_dir?: string | null;
};

type InspectionResult = {
  status?: string;
  dimensions?: { cells?: number; features?: number };
  metadata_colnames?: string[] | string;
  metadata_column_classes?: Record<string, string>;
  unique_values?: Record<string, string[] | string>;
  assays?: string[] | string;
  reductions?: string[] | string;
};

type InspectionView = {
  validate: () => boolean;
  show: (state: "empty" | "loading" | "error" | "result", message?: string) => void;
  loadPreparationChoices: (data: InspectionResult) => void;
  applyMetacellChoices: (groups: string[], ident: string) => void;
  renderPlot: (kind: PlotView, dataUri?: string) => void;
  stageMessage: (stage: StageName, message: string, problem?: boolean) => void;
  setBusy: (active: boolean, title?: string, detail?: string) => void;
  runStage?: (stage: StageName) => Promise<boolean>;
  stageComplete?: (stage: StageName) => boolean;
  completePage?: (page: string) => void;
  resumeToPage: (page: string) => void;
  selectedEnrichrDatabases: () => string[];
  setEnrichrDatabases: (names: string[], status?: string) => void;
  applyEnrichrSelection: (names: string[]) => void;
};

type StageName = "prepare" | "test_power" | "build_network" | "modules" | "downstream";
type PlotKey = "metacell" | "metacell_counts" | "soft_power" | "dendrogram" | "kme" | "module_activity" | "correlogram" | "module_scores" | "hub_network" | "gene_umap";
type PlotView = "metacell-plot" | "metacell-counts-plot" | "soft-power-plot" | "dendrogram-plot" | "kme-plot" | "module-activity-plot" | "correlogram-plot" | "module-scores-plot" | "enrichment-plot" | "hub-network" | "gene-umap";
type StepResult = Record<string, unknown> & { status?: string; state_rds_path?: string; summary?: Record<string, unknown> };
type SavedStage = { state_rds_path: string; artifacts?: Array<{ path: string; type?: string }> };
type SavedRun = {
  module_exploration?: {selected_module?: string; n_inner?: number; n_outer?: number};
  module_exploration_ready?: boolean;
  status?: string;
  reason?: string;
  inspection?: InspectionResult;
  settings?: Record<string, unknown>;
  stages?: Partial<Record<StageName, SavedStage>>;
  step_reports?: StepReport[];
  partial_stage?: StageName | null;
  partial?: SavedStage & { completed_steps: string[] } | null;
};
const stageOrder: StageName[] = ["prepare", "test_power", "build_network", "modules", "downstream"];
const stageTitles: Record<StageName, string> = {
  prepare: "Prepare data", test_power: "Soft-power test", build_network: "Construct network",
  modules: "Modules overview", downstream: "Explore module",
};

const stageSteps: Record<StageName, string[]> = {
  prepare: ["setup_environment", "prepare_data", "setup_metacells"],
  test_power: ["test_soft_powers"],
  build_network: ["select_soft_power", "construct_network"],
  modules: ["module_connectivity", "export_modules", "export_hub_genes", "plot_kmes", "plot_module_activity_umap", "plot_module_correlogram", "compute_module_scores", "plot_hub_gene_network", "plot_gene_network_umap"],
  downstream: ["enrichment_analysis", "save_results"],
};
const stageInput: Record<StageName, StageName | null> = { prepare: null, test_power: "prepare", build_network: "test_power", modules: "build_network", downstream: "modules" };
const plotForStage: Partial<Record<StageName, Array<{ key: PlotKey; view: PlotView }>>> = {
  prepare: [{ key: "metacell", view: "metacell-plot" }, { key: "metacell_counts", view: "metacell-counts-plot" }],
  test_power: [{ key: "soft_power", view: "soft-power-plot" }],
  build_network: [{ key: "dendrogram", view: "dendrogram-plot" }],
  modules: [{ key: "kme", view: "kme-plot" }, { key: "module_activity", view: "module-activity-plot" }, { key: "correlogram", view: "correlogram-plot" }, { key: "module_scores", view: "module-scores-plot" }, { key: "hub_network", view: "hub-network" }, { key: "gene_umap", view: "gene-umap" }],
  downstream: [],
};
const statePaths = new Map<StageName, string>();
const completedStages = new Set<StageName>();
const stageReports = new Map<StageName, StepReport[]>();
let activeWgcnaName = "WGCNA";
const stageSettings = new Map<StageName, Record<string, unknown>>();
let inspectedRecord: CompletionRecord | null = null;
const sentRecords = new Set<string>();
const pendingRecords = new Set<string>();
const stageArtifacts = new Map<StageName, Array<{ path: string; type?: string }>>();
const partialStages = new Map<StageName, SavedStage & { completed_steps: string[] }>();
let analysisGeneration = 0;
let activeStage: StageName | null = null;

function field(id: string): string { return (document.getElementById(id) as HTMLInputElement | HTMLSelectElement).value; }
function numberField(id: string): number { return Number(field(id)); }
function metacellGroupBy(): string[] { return Array.from(document.querySelectorAll<HTMLInputElement>("#metacell-group-by-options input:checked")).map((input) => input.value); }
function currentSettings(stage: StageName): Record<string, unknown> {
  const settings: Record<string, unknown> = {
    wgcna_name: activeWgcnaName, group_name: field("cell-group"), annotation_column: field("annotation-column"), sample_column: field("sample-column"), condition_column: field("condition-column"),
    group_by: metacellGroupBy(), ident_group: field("metacell-ident-group"),
    assay: field("assay"), reduction: field("reduction"), umap_reduction: field("module-umap-reduction") || "umap",
    metacell_k: numberField("metacell-k"), max_shared: numberField("max-shared"), min_cells: numberField("min-cells"), target_metacells: numberField("target-metacells"),
    gene_select: field("gene-select"), fraction: numberField("fraction"), network_type: field("network-type"), tom_type: field("tom-type"), cor_type: field("cor-type"),
    soft_power: numberField("soft-power"), r2_threshold: numberField("r2-threshold"), min_module_size: numberField("min-module-size"), merge_cut_height: numberField("merge-cut-height"),
    n_hubs: numberField("n-hubs"), n_other: numberField("n-other"), edge_prop: numberField("edge-prop"), module_umap_edge_prop: numberField("umap-edge-prop"), module_umap_label_hubs: numberField("umap-label-hubs"),
    module_score_method: field("score-method"), module_score_n_genes: numberField("score-genes"), enrichr_dbs: window.hdwgcnaView?.selectedEnrichrDatabases() ?? [], enrichr_max_genes: numberField("enrichr-max-genes"), enrichr_n_terms: numberField("enrichr-n-terms"),
  };
  return settings;
}

declare global {
  interface Window { hdwgcnaView?: InspectionView; }
}

const inputPath = document.querySelector<HTMLInputElement>("#rds");
const outputPath = document.querySelector<HTMLInputElement>("#output");

function parseResult(value: unknown): Record<string, unknown> | null {
  if (!value || typeof value !== "object") return null;
  const result = value as {
    structuredContent?: unknown;
    content?: Array<{ type?: string; text?: string }>;
  };
  if (result.structuredContent && typeof result.structuredContent === "object") {
    return result.structuredContent as Record<string, unknown>;
  }
  const text = result.content?.find((item) => item.type === "text")?.text;
  if (!text) return null;
  try {
    const parsed: unknown = JSON.parse(text);
    return parsed && typeof parsed === "object" ? (parsed as Record<string, unknown>) : null;
  } catch {
    return null;
  }
}

function prefillFromToolResult(value: unknown): void {
  const data = parseResult(value) as OpenResult | null;
  if (data?.analysis_type !== "hdwgcna") return;
  if (inputPath && !inputPath.dataset.userEdited && data.input_rds_path) {
    inputPath.value = data.input_rds_path;
  }
  if (outputPath && !outputPath.dataset.userEdited && data.output_dir) {
    outputPath.value = data.output_dir;
  }
}

function renderInspection(data: InspectionResult): void {
  inspectedRecord = inspectionRecord(data as Record<string, unknown>, inputPath?.value.trim() ?? "", outputPath?.value.trim() ?? "");
  const dimensions = data.dimensions ?? {};
  const fields = Array.isArray(data.metadata_colnames)
    ? data.metadata_colnames
    : data.metadata_colnames ? [data.metadata_colnames] : [];
  const count = (value: number | undefined): string =>
    typeof value === "number" ? value.toLocaleString("en-US") : "—";

  document.querySelector<HTMLElement>("#cell-count")!.textContent = count(dimensions.cells);
  document.querySelector<HTMLElement>("#gene-count")!.textContent = count(dimensions.features);
  document.querySelector<HTMLElement>("#field-count")!.textContent = count(fields.length);
  document.querySelector<HTMLElement>("#field-heading")!.textContent = "Metadata fields";
  const badge = document.querySelector<HTMLElement>("#result-badge")!;
  badge.textContent = "LOADED OBJECT";
  badge.classList.add("live");
  const chips = document.querySelector<HTMLElement>("#metadata-fields")!;
  chips.replaceChildren(...fields.map((name) => {
    const chip = document.createElement("span");
    chip.className = "chip";
    chip.textContent = name;
    return chip;
  }));
  window.hdwgcnaView?.loadPreparationChoices(data);
  window.hdwgcnaView?.show("result");
}

function applySavedSettings(settings: Record<string, unknown>, hasNetwork: boolean): void {
  if (typeof settings.wgcna_name === "string") activeWgcnaName = settings.wgcna_name;
  const set = (id: string, value: unknown): void => {
    if (value === undefined || value === null) return;
    const control = document.getElementById(id) as HTMLInputElement | HTMLSelectElement | null;
    if (!control) return;
    const text = String(value);
    if (control instanceof HTMLSelectElement && !Array.from(control.options).some((option) => option.value === text)) return;
    control.value = text;
  };
  set("annotation-column", settings.annotation_column);
  document.getElementById("annotation-column")?.dispatchEvent(new Event("change"));
  set("cell-group", settings.group_name);
  set("sample-column", settings.sample_column);
  set("condition-column", settings.condition_column);
  document.getElementById("condition-column")?.dispatchEvent(new Event("input"));
  window.hdwgcnaView?.applyMetacellChoices(
    Array.isArray(settings.group_by) ? settings.group_by.map(String) : [field("annotation-column"), field("sample-column"), field("condition-column")],
    typeof settings.ident_group === "string" ? settings.ident_group : field("annotation-column"),
  );
  const controls: Record<string, string> = {
    assay_name: "assay", reduction: "reduction", umap_reduction: "module-umap-reduction",
    metacell_k: "metacell-k", max_shared: "max-shared", min_cells: "min-cells", target_metacells: "target-metacells",
    gene_select: "gene-select", fraction: "fraction", network_type: "network-type", tom_type: "tom-type", cor_type: "cor-type",
    soft_power: "soft-power", r2_threshold: "r2-threshold", min_module_size: "min-module-size", merge_cut_height: "merge-cut-height",
    n_hubs: "n-hubs", n_other: "n-other", edge_prop: "edge-prop", module_umap_edge_prop: "umap-edge-prop",
    module_umap_label_hubs: "umap-label-hubs", module_score_method: "score-method", module_score_n_genes: "score-genes",
    enrichr_max_genes: "enrichr-max-genes", enrichr_n_terms: "enrichr-n-terms",
  };
  for (const [name, id] of Object.entries(controls)) set(id, settings[name]);
  if (Array.isArray(settings.enrichr_dbs)) window.hdwgcnaView?.applyEnrichrSelection(settings.enrichr_dbs.map(String));
  document.getElementById("gene-select")?.dispatchEvent(new Event("input"));
  if (hasNetwork && settings.soft_power !== undefined) {
    set("power-mode", "manual");
    document.getElementById("power-mode")?.dispatchEvent(new Event("input"));
  }
}

for (const field of [inputPath, outputPath]) {
  field?.addEventListener("input", () => {
    field.dataset.userEdited = "true";
    inspectionGeneration += 1;
  });
}

let inspectionGeneration = 0;

const app = new App({ name: "hdWGCNA App", version: "1.0.0" }, { availableDisplayModes: ["inline", "pip", "fullscreen"] });
app.ontoolresult = prefillFromToolResult;
const keepVisibleButton = document.querySelector<HTMLButtonElement>("#keep-visible");
const expandAppButton = document.querySelector<HTMLButtonElement>("#expand-app");

function updateFloatingSummary(): void {
  const stage = document.querySelector<HTMLElement>("#pip-stage");
  const status = document.querySelector<HTMLElement>("#pip-status");
  if (stage) stage.textContent = activeStage ? stageTitles[activeStage] : document.querySelector<HTMLElement>("#breadcrumb")?.textContent ?? "hdWGCNA analysis";
  if (status) status.textContent = activeStage ? "Analysis running…" : completedStages.size ? "Results saved. Open the full App to continue." : "Ready to continue";
}

function syncDisplayMode(mode?: string): void {
  document.documentElement.dataset.displayMode = mode ?? "inline";
  const supportsPip = app.getHostContext()?.availableDisplayModes?.includes("pip") ?? false;
  if (keepVisibleButton) {
    keepVisibleButton.hidden = !supportsPip || mode === "pip";
    keepVisibleButton.disabled = !supportsPip;
  }
  updateFloatingSummary();
}

app.onhostcontextchanged = (context) => syncDisplayMode(context.displayMode ?? app.getHostContext()?.displayMode);
window.addEventListener("hdwgcna:page", updateFloatingSummary);
window.addEventListener("hdwgcna:stage-state", updateFloatingSummary);

// Hosts register MCP tools under their own namespace. Codex exposes the bare
// server tool name, while goose prefixes them with the extension name
// (hdwgcnaapp__). The App SDK offers no tools/list from the UI side, so resolve
// the working name once by probing, then reuse it for every later call.
type ServerToolParams = Parameters<App["callServerTool"]>[0];
type ServerToolOptions = Parameters<App["callServerTool"]>[1];
type ServerToolResult = Awaited<ReturnType<App["callServerTool"]>>;

const toolPrefixCandidates = ["", "hdwgcnaapp__", "hdwgcna_mcp_app__", "mcp__hdwgcnaapp__"];
let resolvedToolPrefix: string | null = null;

const isToolLookupError = (error: unknown): boolean => {
  const detail = error instanceof Error ? error.message : String(error);
  return /not found|unknown tool|no such tool|invalid params|-32602|-32002/i.test(detail);
};

const bridge = {
  callServerTool: async (params: ServerToolParams, options?: ServerToolOptions): Promise<ServerToolResult> => {
    const prefixes = resolvedToolPrefix === null
      ? toolPrefixCandidates
      : [resolvedToolPrefix, ...toolPrefixCandidates.filter((prefix) => prefix !== resolvedToolPrefix)];
    let lastError: unknown = null;
    for (const prefix of prefixes) {
      try {
        const result = await app.callServerTool({ ...params, name: `${prefix}${params.name}` }, options);
        if (resolvedToolPrefix === null) {
          resolvedToolPrefix = prefix;
          console.info(`hdWGCNA App: MCP tool namespace resolved to "${prefix || "(bare)"}".`);
        }
        return result;
      } catch (error) {
        lastError = error;
        if (!isToolLookupError(error)) throw error;
      }
    }
    const tried = prefixes.map((prefix) => `${prefix}${params.name}`).join(", ");
    const reason = lastError instanceof Error ? lastError.message : String(lastError);
    throw new Error(`${reason} (tool "${params.name}" unreachable; host names tried: ${tried})`);
  },
};
if (window.parent !== window) {
  const preview = document.querySelector<HTMLButtonElement>("#preview");
  if (preview) preview.textContent = "Inspect data";

  const connected = app.connect();
  void connected.then(() => {
    syncDisplayMode(app.getHostContext()?.displayMode);
  });
  keepVisibleButton?.addEventListener("click", async () => {
    await connected;
    if (!app.getHostContext()?.availableDisplayModes?.includes("pip")) return;
    try {
      const result = await app.requestDisplayMode({ mode: "pip" });
      syncDisplayMode(result.mode);
    } catch (error) {
      console.warn("hdWGCNA App: floating display was not available", error);
    }
  });
  expandAppButton?.addEventListener("click", async () => {
    await connected;
    const modes = app.getHostContext()?.availableDisplayModes ?? [];
    const mode = modes.includes("fullscreen") ? "fullscreen" : "inline";
    try {
      const result = await app.requestDisplayMode({ mode });
      syncDisplayMode(result.mode);
    } catch (error) {
      console.warn("hdWGCNA App: full display was not available", error);
    }
  });
  void connected.then(async () => {
    try {
      const result = await bridge.callServerTool({ name: "list_hdwgcna_enrichr_databases", arguments: {} }, { timeout: 20_000 });
      const data = parseResult(result);
      if (data?.status === "available" && Array.isArray(data.databases)) {
        window.hdwgcnaView?.setEnrichrDatabases(data.databases.filter((name): name is string => typeof name === "string"));
      } else {
        window.hdwgcnaView?.setEnrichrDatabases([], "Enrichr list unavailable. Previously selected databases remain available.");
      }
    } catch {
      window.hdwgcnaView?.setEnrichrDatabases([], "Enrichr list unavailable. Previously selected databases remain available.");
    }
  });
  const readPlot = async (key: PlotKey, view: PlotView): Promise<void> => {
    if (!outputPath) return;
    const result = await bridge.callServerTool({ name: "read_hdwgcna_app_plot", arguments: { request: { output_dir: outputPath.value.trim(), plot_kind: key } } });
    const data = parseResult(result);
    if (!result.isError && data?.status === "available" && typeof data.data_uri === "string") window.hdwgcnaView?.renderPlot(view, data.data_uri);
  };
  const enrichmentSelect = document.querySelector<HTMLSelectElement>("#enrichment-plot-select");
  const enrichmentDatabaseSelect = document.querySelector<HTMLSelectElement>("#enrichment-database-select");
  const dotplotMode = document.querySelector<HTMLSelectElement>("#enrichment-dotplot-mode");
  const dotplotSelection = document.querySelector<HTMLElement>("#enrichment-dotplot-selection");
  const dotplotPathways = document.querySelector<HTMLElement>("#enrichment-dotplot-pathways");
  const dotplotSearch = document.querySelector<HTMLInputElement>("#enrichment-dotplot-search");
  const dotplotSearchStatus = document.querySelector<HTMLElement>("#enrichment-dotplot-search-status");
  const dotplotSelected = document.querySelector<HTMLElement>("#enrichment-dotplot-selected");
  const selectedDotplotPathways = new Set<string>();
  let dotplotOptions: EnrichmentRow[] = [];
  const refreshSelectedPathways = (): void => {
    dotplotSelected?.replaceChildren(...dotplotOptions.filter(row => selectedDotplotPathways.has(pathwayOptionKey(row))).map(row => {
      const button = document.createElement("button");
      const key = pathwayOptionKey(row);
      button.type = "button";
      button.textContent = `${pathwayOptionLabel(row)} ×`;
      button.setAttribute("aria-label", `Remove ${pathwayOptionLabel(row)}`);
      button.addEventListener("click", () => {
        selectedDotplotPathways.delete(key);
        for (const input of Array.from(dotplotPathways?.querySelectorAll<HTMLInputElement>("input") ?? [])) if (input.value === key) input.checked = false;
        refreshSelectedPathways(); updateDotplot();
      });
      return button;
    }));
  };
  const refreshDotplotOptions = (): void => {
    const query = (dotplotSearch?.value ?? "").trim().toLocaleLowerCase();
    const terms = query.split(/\s+/).filter(Boolean);
    const matches = dotplotOptions.filter(row => terms.every(term => pathwayOptionLabel(row).toLocaleLowerCase().includes(term)));
    const scrollTop = dotplotPathways?.scrollTop ?? 0;
    dotplotPathways?.replaceChildren(...matches.map(row => {
      const label = document.createElement("label"); label.className = "grouping-option";
      const box = document.createElement("input"); box.type = "checkbox";
      box.value = pathwayOptionKey(row); box.checked = selectedDotplotPathways.has(box.value);
      box.addEventListener("change", () => {
        if (box.checked) selectedDotplotPathways.add(box.value);
        else selectedDotplotPathways.delete(box.value);
        // Keep the list DOM, focus and scroll position intact during selection.
        refreshSelectedPathways(); updateDotplot();
      });
      label.append(box, document.createTextNode(pathwayOptionLabel(row)));
      return label;
    }));
    if (dotplotPathways) dotplotPathways.scrollTop = scrollTop;
    if (dotplotSearch) dotplotSearch.disabled = !dotplotOptions.length;
    if (dotplotSearchStatus) dotplotSearchStatus.textContent = !dotplotOptions.length ? "No pathways meet the adjusted P-value threshold."
      : !matches.length ? "No pathways match your search." : `${matches.length} pathways found.`;
    refreshSelectedPathways();
  };
  dotplotSearch?.addEventListener("input", refreshDotplotOptions);
  const dotplotChart = document.querySelector<HTMLElement>("#enrichment-dotplot-chart");
  const dotplotMessage = document.querySelector<HTMLElement>("#enrichment-dotplot-message");
  let dotplotRows: EnrichmentRow[] = [];
  let dotplotModules: ModuleInfo[] = [];
  let dotplotEmptyMessage = "No saved enrichment results are available.";
  let enrichmentLoadGeneration = 0;
  const updateDotplot = (): void => {
    if (!dotplotChart || !dotplotMessage) return;
    const manual = dotplotMode?.value === "manual";
    if (dotplotSelection) dotplotSelection.hidden = !manual;
    dotplotChart.replaceChildren();
    const selected = [...selectedDotplotPathways];
    const rows = selectDotplotRows(manual ? dotplotRows.filter(manualPathwayEligible) : dotplotRows, manual ? "manual" : "top5", selected);
    dotplotMessage.textContent = manual && !dotplotOptions.length ? "No pathways meet the adjusted P-value threshold."
      : !dotplotRows.length ? dotplotEmptyMessage
      : manual && !selected.length ? "Select at least one pathway to display the dot plot."
      : !rows.length ? "No enrichment results are available for the selected pathways." : "";
    dotplotMessage.hidden = rows.length > 0;
    if (rows.length) renderDotplot(dotplotChart, rows, dotplotModules);
  };
  const applyDotplotData = (data: unknown): void => {
    const payload = data as { rows?: EnrichmentRow[]; modules?: ModuleInfo[]; message?: string } | undefined;
    dotplotRows = Array.isArray(payload?.rows) ? payload.rows.filter(row => row &&
      typeof row.module === "string" && typeof row.pathway === "string" && typeof row.database === "string" && isPlottable(row)) : [];
    dotplotModules = Array.isArray(payload?.modules) ? payload.modules.filter(module => module &&
      typeof module.name === "string" && typeof module.color === "string") : [];
    for (const name of new Set(dotplotRows.map(row => row.module))) {
      if (!dotplotModules.some(module => module.name === name)) dotplotModules.push({name, color: name});
    }
    const encoding = document.querySelector<HTMLElement>("#enrichment-dotplot-encoding");
    if (encoding) encoding.textContent = dotplotRows[0]?.source === "clusterProfiler"
      ? "Point size: GeneRatio. Color: adjusted P value."
      : "Point size: log(Combined.Score). Color: -log(adjusted P), capped at 10.";
    dotplotEmptyMessage = payload?.message || "No saved enrichment results are available.";
    dotplotOptions = [...new Map(dotplotRows.filter(manualPathwayEligible).map(row => [pathwayOptionKey(row), row])).values()].sort((a, b) => pathwayOptionLabel(a).localeCompare(pathwayOptionLabel(b)));
    const keys = new Set(dotplotOptions.map(pathwayOptionKey));
    for (const key of selectedDotplotPathways) if (!keys.has(key)) selectedDotplotPathways.delete(key);
    if (!dotplotOptions.length && dotplotSearch) dotplotSearch.value = "";
    refreshDotplotOptions();
    updateDotplot();
  };
  dotplotMode?.addEventListener("change", updateDotplot);
  let enrichmentGeneration = 0;
  let enrichmentSettingsStale = false;
  const markEnrichmentSettings = (stale: boolean): void => {
    enrichmentSettingsStale = stale;
  };
  const clearEnrichmentPlots = (): void => {
    enrichmentGeneration += 1;
    enrichmentLoadGeneration += 1;
    applyDotplotData(undefined);
    if (enrichmentSelect) {
      enrichmentSelect.replaceChildren(new Option("Awaiting enrichment analysis", ""));
      enrichmentSelect.disabled = true;
    }
    if (enrichmentDatabaseSelect) {
      enrichmentDatabaseSelect.replaceChildren(new Option("Awaiting enrichment analysis", ""));
      enrichmentDatabaseSelect.disabled = true;
    }
    window.hdwgcnaView?.renderPlot("enrichment-plot");
  };
  const readEnrichmentPlot = async (filename: string, database: string): Promise<void> => {
    if (!outputPath || !filename) return;
    const generation = ++enrichmentGeneration;
    window.hdwgcnaView?.renderPlot("enrichment-plot");
    const result = await bridge.callServerTool({ name: "read_hdwgcna_app_enrichment_plot", arguments: { request: { output_dir: outputPath.value.trim(), filename, database: database || null } } }, { timeout: 40_000 });
    const data = parseResult(result);
    if (generation === enrichmentGeneration && !result.isError && data?.status === "available" && typeof data.data_uri === "string") {
      window.hdwgcnaView?.renderPlot("enrichment-plot", data.data_uri);
    }
  };
  const showSelectedEnrichmentPlot = (): void => {
    if (enrichmentSelect) void readEnrichmentPlot(enrichmentSelect.value, enrichmentDatabaseSelect?.value ?? "");
  };
  enrichmentSelect?.addEventListener("change", showSelectedEnrichmentPlot);
  enrichmentDatabaseSelect?.addEventListener("change", showSelectedEnrichmentPlot);
  const loadEnrichmentPlots = async (): Promise<void> => {
    if (!outputPath || !enrichmentSelect || !moduleSelector?.value || enrichmentSettingsStale) return;
    const generation = ++enrichmentLoadGeneration;
    const result = await bridge.callServerTool({ name: "list_hdwgcna_app_enrichment_plots", arguments: { request: { output_dir: outputPath.value.trim(), include_dotplot_data: true, selected_module: moduleSelector.value } } });
    if (generation !== enrichmentLoadGeneration) return;
    const data = parseResult(result);
    if (result.isError) { applyDotplotData({ message: "Could not read saved enrichment results." }); return; }
    applyDotplotData(data?.dotplot);
    if (!Array.isArray(data?.plots)) return;
    const names = data.plots.filter((name): name is string => typeof name === "string");
    if (!names.length) { window.hdwgcnaView?.renderPlot("enrichment-plot"); return; }
    const previousModule = enrichmentSelect.value;
    const previousDatabase = enrichmentDatabaseSelect?.value;
    enrichmentSelect.replaceChildren(...names.map((name) => new Option(name.replace(/\.pdf$/i, ""), name)));
    if (previousModule && names.includes(previousModule)) enrichmentSelect.value = previousModule;
    enrichmentSelect.disabled = false;
    if (enrichmentDatabaseSelect) {
      const databases = Array.isArray(data.databases) ? data.databases.filter((name): name is string => typeof name === "string") : [];
      enrichmentDatabaseSelect.replaceChildren(...(databases.length ? databases.map((name) => new Option(name, name)) : [new Option("Available plot", "")]));
      if (previousDatabase && databases.includes(previousDatabase)) enrichmentDatabaseSelect.value = previousDatabase;
      enrichmentDatabaseSelect.disabled = databases.length === 0;
    }
    await readEnrichmentPlot(enrichmentSelect.value, enrichmentDatabaseSelect?.value ?? "");
  };
  const moduleSelector = document.querySelector<HTMLSelectElement>("#explore-module-select");
  const moduleInner = document.querySelector<HTMLInputElement>("#module-network-inner");
  const moduleOuter = document.querySelector<HTMLInputElement>("#module-network-outer");
  const moduleStatus = document.querySelector<HTMLElement>("#module-exploration-status");
  const moduleNetworkStatus = document.querySelector<HTMLElement>("#single-module-network-status");
  const moduleImage = document.querySelector<HTMLImageElement>("#single-module-network-image");
  let moduleGeneration = 0;
  let moduleReady = false;
  let moduleHubsLoaded = false;
  let moduleReport: StepReport | null = null;
  let moduleFiles: string[] = [];
  const notifyModuleState = (): void => { window.dispatchEvent(new CustomEvent("hdwgcna:stage-state")); };
  const resetModuleNetwork = (): void => {
    moduleReady = false; moduleReport = null; moduleFiles = [];
    if (moduleImage) { moduleImage.hidden = true; moduleImage.removeAttribute("src"); }
    notifyModuleState();
  };
  const moduleRequest = (): Record<string, unknown> => ({output_dir: outputPath?.value.trim(), selected_module: moduleSelector?.value,
    n_inner: Number(moduleInner?.value ?? 10), n_outer: Number(moduleOuter?.value ?? 15)});
  const displayModuleNetwork = (network: Record<string, unknown>): void => {
    const ready = network.status === "completed" && typeof network.data_uri === "string";
    moduleReady = ready && moduleHubsLoaded;
    if (moduleImage && ready) { moduleImage.src = network.data_uri as string; moduleImage.alt=`Static Module Network Plot: ${moduleSelector?.value}`; moduleImage.hidden = false; }
    if (moduleNetworkStatus) moduleNetworkStatus.textContent = ready ? `Module: ${moduleSelector?.value}. Static network plot ready.` : "No saved network plot for these settings. Select Generate plot to create it.";
    if (ready) {
      const parameters = network.parameters as Record<string, unknown> | undefined;
      if (typeof parameters?.wgcna_name === "string") activeWgcnaName = parameters.wgcna_name;
      moduleReport = {step:"module_network",summary:{selected_module:moduleSelector?.value,n_inner:parameters?.n_inner,n_outer:parameters?.n_outer},
        outputs:[network.script_path,network.log_path,network.record_path].filter((value):value is string=>typeof value === "string")};
      moduleFiles = [network.pdf_path,network.png_path,document.getElementById("module-hubs-source")?.dataset.path,document.getElementById("module-genes-source")?.dataset.path].filter((value):value is string=>typeof value === "string");
    }
    notifyModuleState();
  };
  const geneSearch = document.querySelector<HTMLInputElement>("#module-genes-search");
  const geneSize = document.querySelector<HTMLSelectElement>("#module-genes-size");
  const genePrevious = document.querySelector<HTMLButtonElement>("#module-genes-prev");
  const geneNext = document.querySelector<HTMLButtonElement>("#module-genes-next");
  let allModuleGenes: ModuleGene[] = [], genePageIndex = 0, geneDescending = true;
  const renderGenePage = (): void => {
    const size = Number(geneSize?.value ?? 10);
    const result = genePage(allModuleGenes, geneSearch?.value ?? "", geneDescending, genePageIndex, size);
    genePageIndex = result.page;
    const body = document.getElementById("module-genes-rows");
    body?.replaceChildren(...result.rows.map(gene => {
      const row = document.createElement("tr");
      for (const value of [gene.gene, gene.kme === null ? "—" : gene.kme.toFixed(4)]) {
        const cell = document.createElement("td"); cell.textContent = value; row.append(cell);
      }
      return row;
    }));
    const count = document.getElementById("module-genes-count");
    if (count) count.textContent = result.total ? `Showing ${result.page * size + 1}–${Math.min((result.page + 1) * size, result.total)} of ${result.total.toLocaleString()} genes` : "No matching genes.";
    if (genePrevious) genePrevious.disabled = result.page === 0;
    if (geneNext) geneNext.disabled = (result.page + 1) * size >= result.total;
  };
  const loadModuleGenes = (data?: Record<string, unknown>): void => {
    allModuleGenes = Array.isArray(data?.module_genes) ? data.module_genes.filter((row): row is ModuleGene => !!row && typeof row.gene === "string")
      .map(row => ({gene:row.gene,kme:typeof row.kme === "number" && Number.isFinite(row.kme) ? row.kme : null})) : [];
    genePageIndex = 0; geneDescending = true;
    if (geneSearch) geneSearch.value = "";
    const summary = document.getElementById("module-genes-summary");
    if (summary) summary.textContent = data ? `${data.selected_module} · ${allModuleGenes.length.toLocaleString()} genes` : "Loading module genes…";
    const source = document.getElementById("module-genes-source");
    if (source) { source.textContent = data ? `Source: ${data.modules_path}. kME column: ${data.module_gene_kme_column ?? "Not available"}` : ""; source.dataset.path = String(data?.modules_path ?? ""); }
    const sort = document.getElementById("module-genes-sort"); if (sort) sort.textContent = "kME ↓";
    document.getElementById("module-genes-kme-heading")?.setAttribute("aria-sort", "descending");
    renderGenePage();
    if (data && !Array.isArray(data.module_genes) && summary) summary.textContent = "Module gene table unavailable. Restart the MCP server to load the updated module reader.";
  };
  geneSearch?.addEventListener("input", () => {genePageIndex = 0; renderGenePage();});
  geneSize?.addEventListener("change", () => {genePageIndex = 0; renderGenePage();});
  genePrevious?.addEventListener("click", () => {genePageIndex--; renderGenePage();});
  geneNext?.addEventListener("click", () => {genePageIndex++; renderGenePage();});
  document.getElementById("module-genes-sort")?.addEventListener("click", () => {
    geneDescending = !geneDescending; genePageIndex = 0;
    document.getElementById("module-genes-kme-heading")?.setAttribute("aria-sort",geneDescending ? "descending" : "ascending");
    document.getElementById("module-genes-sort")!.textContent = geneDescending ? "kME ↓" : "kME ↑";
    renderGenePage();
  });
  const renderHubTable = (data: Record<string, unknown>): void => {
    const columns = Array.isArray(data.hub_columns) ? data.hub_columns.filter((key):key is string=>typeof key === "string") : [];
    const hubs = Array.isArray(data.hub_genes) ? data.hub_genes as Array<Record<string,unknown>> : [];
    moduleHubsLoaded = columns.length > 0;
    const table = document.querySelector<HTMLTableElement>("#module-hubs-table");
    const header = document.createElement("tr");
    for (const column of columns) { const cell = document.createElement("th"); cell.textContent = column; header.append(cell); }
    table?.tHead?.replaceChildren(header);
    table?.tBodies[0]?.replaceChildren(...hubs.map(hub => {
      const row = document.createElement("tr");
      for (const column of columns) { const cell=document.createElement("td"); cell.textContent=String(hub[column] ?? ""); row.append(cell); }
      return row;
    }));
    const source=document.getElementById("module-hubs-source");
    if (source) { source.textContent=`Module: ${data.selected_module}. Source: ${data.hub_genes_path}`; source.dataset.path=String(data.hub_genes_path ?? ""); }
    const message=document.getElementById("module-hubs-message");
    if (message) message.textContent=!columns.length ? "Hub gene table unavailable. Generate module results in Modules overview first." : !hubs.length ? "No hub genes were found for this module in the saved CSV." : "";
  };
  const exploreModule = async (restore = false, generate = false, remember = false): Promise<void> => {
    if (!outputPath || !moduleSelector || !completedStages.has("modules")) return;
    if (generate) window.hdwgcnaView?.setBusy(true, "Generating Module Network Plot", "Preparing the selected module network. The plot will appear when it is ready.");
    const generation = ++moduleGeneration;
    resetModuleNetwork(); moduleHubsLoaded=false;
    loadModuleGenes();
    clearEnrichmentPlots();
    document.querySelector("#module-hubs-table tbody")?.replaceChildren();
    document.querySelector("#module-hubs-table thead")?.replaceChildren();
    const hubSource=document.getElementById("module-hubs-source");
    if(hubSource) {hubSource.textContent="Loading hub genes…";delete hubSource.dataset.path;}
    const hubMessage=document.getElementById("module-hubs-message");if(hubMessage)hubMessage.textContent="";
    if (moduleNetworkStatus) moduleNetworkStatus.textContent="Loading selected-module results…";
    const request = restore ? {output_dir:outputPath.value.trim()} : moduleRequest();
    try {
      await connected;
      const result=await bridge.callServerTool({name:remember ? "save_hdwgcna_module_selection" : "read_hdwgcna_module",arguments:{request}});
      if (generation !== moduleGeneration) return;
      const data=parseResult(result);
      if (result.isError || data?.status !== "available") throw new Error(String(data?.message ?? "Could not load module tables."));
      const modules=Array.isArray(data.modules) ? data.modules as Array<{name:string}> : [];
      moduleSelector.replaceChildren(...modules.map(module=>new Option(module.name,module.name)));
      moduleSelector.value=String(data.selected_module); moduleSelector.disabled=false;
      if (restore) { if(moduleInner) moduleInner.value=String(data.n_inner); if(moduleOuter) moduleOuter.value=String(data.n_outer); }
      renderHubTable(data);
      loadModuleGenes(data);
      if (moduleStatus) moduleStatus.textContent=`Selected module: ${moduleSelector.value}. Unassigned grey genes are excluded.`;
      await loadEnrichmentPlots();
      if (generation !== moduleGeneration) return;
      if (!generate) {
        displayModuleNetwork((data.network ?? {}) as Record<string, unknown>);
        return;
      }
      if (moduleNetworkStatus) moduleNetworkStatus.textContent="Preparing the static Module Network Plot…";
      const generated=await bridge.callServerTool({name:"generate_hdwgcna_module_network",arguments:{request:moduleRequest()}});
      let job=parseResult(generated);
      if(generated.isError || !job) throw new Error(String(job?.error ?? "Could not generate the module network."));
      while(job.status === "queued" || job.status === "running") {
        if(generation !== moduleGeneration) return;
        await new Promise<void>(resolve=>window.setTimeout(resolve,3000));
        const status=await bridge.callServerTool({name:"get_hdwgcna_app_step_status",arguments:{request:{output_dir:outputPath.value.trim(),job_id:job.job_id}}});
        const checked=parseResult(status);
        if(status.isError || !checked) throw new Error("Could not read module network job status.");
        job=checked.status === "completed" ? checked.result as Record<string,unknown> : checked;
      }
      if(generation !== moduleGeneration) return;
      if(job.status !== "completed") throw new Error(String(job.error ?? "Module network generation failed."));
      const fetched=await bridge.callServerTool({name:"read_hdwgcna_module",arguments:{request:moduleRequest()}});
      if(generation !== moduleGeneration) return;
      const loaded=parseResult(fetched);
      if(fetched.isError || !loaded?.network) throw new Error("Could not read the generated module network.");
      displayModuleNetwork(loaded.network as Record<string,unknown>);
    } catch(error) {
      if(generation !== moduleGeneration) return;
      if(moduleNetworkStatus) moduleNetworkStatus.textContent=error instanceof Error ? error.message : "Module results could not be loaded.";
    } finally {
      if (generate) window.hdwgcnaView?.setBusy(false);
    }
  };
  moduleSelector?.addEventListener("change",()=>{ void exploreModule(false, false, true); });
  document.getElementById("update-module-network")?.addEventListener("click",()=>{ void exploreModule(false, true); });
  for(const input of [moduleInner,moduleOuter]) input?.addEventListener("input",()=>{
    moduleGeneration+=1; resetModuleNetwork();
    if(moduleNetworkStatus) moduleNetworkStatus.textContent="Settings changed. Select Generate plot to create the network plot.";
  });
  window.addEventListener("hdwgcna:page",event=>{
    if((event as CustomEvent<{page:string}>).detail.page === "downstream") void exploreModule(!moduleSelector?.value);
  });
  const runAnalysisStage = async (stage: StageName): Promise<boolean> => {
    if (!inputPath || !outputPath || !window.hdwgcnaView || activeStage) return false;
    if (stage === "downstream") {
      if (!moduleSelector?.value || !moduleHubsLoaded) { window.hdwgcnaView.stageMessage(stage,"Choose a module and load its saved module data before running enrichment.",true); return false; }
      if (completedStages.has("downstream")) { await loadEnrichmentPlots(); window.dispatchEvent(new CustomEvent("hdwgcna:stage-state")); return true; }
    }
    const previous = stageInput[stage];
    if (previous && !completedStages.has(previous)) {
      window.hdwgcnaView.stageMessage(stage, "Complete the preceding analysis step first.", true);
      return false;
    }
    const resume = partialStages.get(stage);
    window.dispatchEvent(new CustomEvent("hdwgcna:invalidate", { detail: { stage } }));
    activeStage = stage;
    updateFloatingSummary();
    const generation = analysisGeneration;
    let currentState = resume?.state_rds_path ?? (previous ? statePaths.get(previous) : undefined);
    const settings = currentSettings(stage);
    const artifacts: Array<{ path: string; type?: string }> = [...(resume?.artifacts ?? [])];
    const reports: StepReport[] = [...(resume ? stageReports.get(stage) ?? [] : [])];
    const remainingSteps = stageSteps[stage].slice(resume?.completed_steps.length ?? 0);
    let currentJobId: string | null = null;
    let failedJobId: string | null = null;
    try {
      window.hdwgcnaView.setBusy(true, "Starting analysis", "Preparing the selected analysis step.");
      await connected;
      for (const [stepIndex, step] of remainingSteps.entries()) {
        const stepLabel = step.replaceAll("_", " ");
        window.hdwgcnaView.setBusy(true, `Running ${stepLabel}`, `Step ${(resume?.completed_steps.length ?? 0) + stepIndex + 1} of ${stageSteps[stage].length}. The page will update when this step finishes.`);
        const started = await bridge.callServerTool({
          name: "start_hdwgcna_app_step",
          arguments: { request: {
            step, output_dir: outputPath.value.trim(),
            input_rds_path: step === "prepare_data" ? inputPath.value.trim() : undefined,
            state_rds_path: step === "setup_environment" || step === "prepare_data" ? undefined : currentState,
            settings,
          } },
        }, { timeout: 20_000 });
        const launch = parseResult(started);
        if (started.isError || typeof launch?.job_id !== "string" || launch.status === "failed") {
          throw new Error(typeof launch?.error === "string" ? launch.error : `Could not start ${stepLabel}.`);
        }
        currentJobId = launch.job_id;
        let data: StepResult | null = null;
        for (;;) {
          if (generation !== analysisGeneration) throw new Error("Settings changed while analysis was running. Check the output folder before starting another run.");
          await new Promise<void>((resolve) => window.setTimeout(resolve, 3_000));
          const checked = await bridge.callServerTool({
            name: "get_hdwgcna_app_step_status",
            arguments: { request: { output_dir: outputPath.value.trim(), job_id: currentJobId } },
          }, { timeout: 20_000 });
          const status = parseResult(checked);
          if (checked.isError || !status) throw new Error(`Could not check ${stepLabel} status. The job may still be running.`);
          if (status.status === "failed") {
            failedJobId = currentJobId;
            currentJobId = null;
            throw new Error(typeof status.error === "string" ? status.error : `${stepLabel} failed.`);
          }
          if (status.status === "completed") { data = status.result as StepResult | null; break; }
          if (status.status !== "queued" && status.status !== "running") throw new Error(`Unexpected ${stepLabel} status: ${String(status.status)}`);
        }
        const completedJobId = currentJobId;
        currentJobId = null;
        if (data?.status !== "completed") {
          const errorText = data?.required_edits;
          const detail = Array.isArray(errorText) && errorText.length ? errorText.join(" ") : `The ${stepLabel} step did not return a completed result.`;
          throw new Error(detail);
        }
        if (typeof data.state_rds_path === "string") currentState = data.state_rds_path;
        const outputs = [data.script_path, data.result_json_path].filter((path): path is string => typeof path === "string");
        if (completedJobId) {
          const jobBase = `${outputPath.value.trim().replace(/\/$/, "")}/app_jobs/${completedJobId}`;
          outputs.push(`${jobBase}.request.json`, `${jobBase}.json`, `${jobBase}.log`);
        }
        if (typeof data.result_json_path === "string") outputs.push(data.result_json_path.replace(/_result\.json$/, ".log"));
        reports.push({ step, summary: data.summary && typeof data.summary === "object" ? data.summary : {}, outputs });
        if (Array.isArray(data.artifacts)) for (const item of data.artifacts) {
          if (item && typeof item === "object" && typeof item.path === "string") artifacts.push({ path: item.path, type: typeof item.type === "string" ? item.type : undefined });
        }
        if (step === "enrichment_analysis") {
          markEnrichmentSettings(false);
          try { await loadEnrichmentPlots(); } catch { /* Enrichment results remain saved even if their preview cannot load. */ }
        }
        if (step === "select_soft_power" && field("power-mode") === "automatic") {
          const selected = data.summary?.selected_soft_power;
          const chosen = Number(selected);
          if (!Number.isInteger(chosen) || chosen < 1 || chosen > 30) throw new Error("Soft-power selection returned no valid power. Review the diagnostic plot and enter a power manually.");
          settings.soft_power = chosen;
          (document.getElementById("soft-power") as HTMLInputElement).value = String(chosen);
        }
      }
      if (!currentState) throw new Error("Analysis finished without a usable state file.");
      statePaths.set(stage, currentState);
      completedStages.add(stage);
      stageArtifacts.set(stage, artifacts);
      stageReports.set(stage, reports);
      stageSettings.set(stage, { ...structuredClone(settings), ...(stage === "build_network" ? { power_selection: field("power-mode") } : {}) });
      window.hdwgcnaView.stageMessage(stage, `${stageTitles[stage]} completed.`);
      for (const plot of plotForStage[stage] ?? []) {
        try { await readPlot(plot.key, plot.view); }
        catch { /* The analysis result remains valid if a plot preview cannot load. */ }
      }
      if (stage === "downstream") {
        try { await loadEnrichmentPlots(); } catch { /* Result files remain available in the output folder. */ }
      }
      window.dispatchEvent(new CustomEvent("hdwgcna:stage-state", { detail: { stage, completed: true } }));
      return true;
    } catch (error) {
      const detail = error instanceof Error ? error.message : "Unknown analysis error";
      const jobHint = failedJobId ? ` Job ID: ${failedJobId}. The analysis has stopped.` : currentJobId ? ` Job ID: ${currentJobId}. The background analysis may still be running.` : "";
      window.hdwgcnaView.stageMessage(stage, (detail + jobHint).slice(0, 1500), true);
      return false;
    } finally {
      window.hdwgcnaView.setBusy(false);
      activeStage = null;
      updateFloatingSummary();
    }
  };
  const completePage = async (page: string): Promise<void> => {
    if (!outputPath || !inputPath) return;
    const pageStage: Record<string, StageName> = { prepare: "prepare", network: "build_network", modules: "modules", downstream: "downstream" };
    const stage = pageStage[page];
    let record: CompletionRecord | null = null;
    if (page === "start") record = inspectedRecord;
    else if (stage && completedStages.has(stage)) {
      const stages: StageName[] = page === "network" ? ["test_power", "build_network"] : [stage];
      const reports = [...(page === "downstream" && moduleReport ? [moduleReport] : []), ...stages.flatMap(item => stageReports.get(item) ?? [])];
      if (!reports.length) return;
      record = analysisRecord(page, page === "network" ? "Select network" : stageTitles[stage], reports,
        {...stageSettings.get(stage), ...(page === "downstream" ? {selected_module:moduleSelector?.value,n_inner:Number(moduleInner?.value),n_outer:Number(moduleOuter?.value)} : {})},
        [...stages.flatMap(item => (stageArtifacts.get(item) ?? []).map(file => file.path)), ...(page === "downstream" ? moduleFiles : [])], outputPath.value.trim());
    }
    if (!record) return;
    const message = recordMarkdown(record);
    const key = JSON.stringify([page, message]);
    if (sentRecords.has(key) || pendingRecords.has(key) || !app.getHostCapabilities()?.message) return;
    pendingRecords.add(key);
    try {
      const delivered = await app.sendMessage({ role: "user", content: [{ type: "text", text:
        `${message}\n\n[hdWGCNA App completion record] Repeat the completion record above in English using the same title and four fields, including every output folder and file. Do not add unreported numbers or biological interpretations. Keep using this open App; do not open another App or run analysis.` }],
      }, { timeout: 8_000 });
      if (!delivered.isError) sentRecords.add(key);
    } catch (error) { console.warn("hdWGCNA App: chat completion record was not delivered", error); }
    finally { pendingRecords.delete(key); }
  };
  if (window.hdwgcnaView) {
    window.hdwgcnaView.runStage = runAnalysisStage;
    window.hdwgcnaView.completePage = (page: string) => { void completePage(page); };
    window.hdwgcnaView.stageComplete = (stage: StageName) => completedStages.has(stage) && (stage !== "downstream" || moduleReady);
  }
  window.addEventListener("hdwgcna:invalidate", (event) => {
    const stage = (event as CustomEvent<{ stage: StageName }>).detail.stage;
    const index = stageOrder.indexOf(stage);
    if (index < 0) return;
    analysisGeneration += 1;
    if(index <= stageOrder.indexOf("modules")) {
      moduleGeneration+=1; resetModuleNetwork();
      if(moduleSelector) { moduleSelector.replaceChildren(new Option("Load module results first","")); moduleSelector.disabled=true; }
    }
    for (const invalidated of stageOrder.slice(index)) {
      completedStages.delete(invalidated);
      statePaths.delete(invalidated);
      stageArtifacts.delete(invalidated);
      if (!(invalidated === stage && partialStages.has(stage))) stageReports.delete(invalidated);
      stageSettings.delete(invalidated);
      partialStages.delete(invalidated);
      window.hdwgcnaView?.stageMessage(invalidated, "");
      for (const plot of plotForStage[invalidated] ?? []) window.hdwgcnaView?.renderPlot(plot.view);
      if (invalidated === "downstream") { markEnrichmentSettings(true); clearEnrichmentPlots(); }
    }
    window.dispatchEvent(new CustomEvent("hdwgcna:stage-state", { detail: { stage, completed: false } }));
  });
  window.addEventListener("hdwgcna:page", (event) => {
    if ((event as CustomEvent<{ page: string }>).detail.page !== "review") return;
    const details = document.getElementById("artifacts-details") as HTMLDetailsElement | null;
    const list = document.getElementById("artifact-list");
    if (!details || !list) return;
    const files = [...new Map(stageOrder.flatMap((stage) => stageArtifacts.get(stage) ?? []).map(file => [file.path, file])).values()];
    details.hidden = files.length === 0;
    list.replaceChildren(...files.map((file) => {
      const row = document.createElement("div"); row.className = "output-row";
      const title = document.createElement("b"); title.textContent = file.path.split("/").pop() || file.path;
      const location = document.createElement("span"); location.textContent = file.path; location.style.overflowWrap = "anywhere";
      row.append(title, location); return row;
    }));
  });
  preview?.addEventListener("click", async () => {
    if (!inputPath || !outputPath || !window.hdwgcnaView?.validate()) return;
    const currentGeneration = ++inspectionGeneration;
    window.hdwgcnaView.show("loading");
    try {
      window.hdwgcnaView.setBusy(true, "Inspecting Seurat data", "Reading the object and its metadata.");
      await connected;
      const outputFolder = outputPath.value.trim().replace(/\/$/, "");
      const result = await bridge.callServerTool({
        name: "inspect_seurat_metadata",
        arguments: { request: {
          seurat_rds_path: inputPath.value.trim(),
          output_dir: `${outputFolder}/dataset_inspection`,
        } },
      });
      if (currentGeneration !== inspectionGeneration) return;
      const data = parseResult(result) as InspectionResult | null;
      if (result.isError || data?.status !== "completed") {
        const detail = result.content?.find((item) => item.type === "text")?.text;
        window.hdwgcnaView?.show("error", detail ? `Inspection failed: ${detail.slice(0, 500)}` : "Inspection failed. Check the file path and MCP server logs, then try again.");
        return;
      }
      renderInspection(data);
    } catch (error) {
      if (currentGeneration !== inspectionGeneration) return;
      const detail = error instanceof Error ? error.message : "Unknown error";
      window.hdwgcnaView?.show("error", `Inspection failed: ${detail.slice(0, 240)}`);
    } finally {
      window.hdwgcnaView?.setBusy(false);
    }
  });
  document.querySelector("#resume-saved")?.addEventListener("click", async () => {
    if (!inputPath || !outputPath || !window.hdwgcnaView?.validate() || activeStage) return;
    const currentGeneration = ++inspectionGeneration;
    const view = window.hdwgcnaView;
    view.setBusy(true, "Loading saved analysis", "Checking completed steps and their results.");
    try {
      await connected;
      const result = await bridge.callServerTool({
        name: "load_hdwgcna_app_saved_run",
        arguments: { request: { input_rds_path: inputPath.value.trim(), output_dir: outputPath.value.trim() } },
      }, { timeout: 20_000 });
      if (currentGeneration !== inspectionGeneration) return;
      const saved = parseResult(result) as SavedRun | null;
      if (result.isError || saved?.status !== "available" || !saved.inspection || !saved.stages) {
        view.show("error", saved?.reason ?? "Could not load the saved analysis. Check the paths and restart the MCP server if this feature was just added.");
        return;
      }
      if (!("partial_stage" in saved) || !("module_exploration_ready" in saved) || (saved as Record<string, unknown>).workflow_sections !== 6) {
        view.show("error", "The MCP server is still using the earlier resume feature. Restart the hdWGCNA MCP server, reopen the App, and try again.");
        return;
      }
      renderInspection(saved.inspection);
      applySavedSettings(saved.settings ?? {}, !!saved.stages.build_network);
      // Restoring controls fires the same dependent-control events as user edits.
      // The saved settings already match the results; clear invalidation after restoration.
      markEnrichmentSettings(false);
      if (saved.module_exploration?.selected_module && moduleSelector) {
        moduleSelector.replaceChildren(new Option(saved.module_exploration.selected_module,saved.module_exploration.selected_module));
        moduleSelector.disabled=false;
        if(moduleInner)moduleInner.value=String(saved.module_exploration.n_inner ?? 10);
        if(moduleOuter)moduleOuter.value=String(saved.module_exploration.n_outer ?? 15);
      }
      for (const stage of stageOrder) {
        stageReports.set(stage, (saved.step_reports ?? []).filter(report => stageSteps[stage].includes(report.step)));
        stageSettings.set(stage, structuredClone(currentSettings(stage)));
      }
      for (const stage of stageOrder) {
        const item = saved.stages[stage];
        if (!item || typeof item.state_rds_path !== "string") break;
        completedStages.add(stage);
        statePaths.set(stage, item.state_rds_path);
        stageArtifacts.set(stage, item.artifacts ?? []);
        for (const plot of plotForStage[stage] ?? []) {
          try { await readPlot(plot.key, plot.view); }
          catch { /* The saved result can be used even without an image preview. */ }
        }
        if (stage === "downstream") {
          try { await loadEnrichmentPlots(); } catch { /* Saved PDFs are still available in the output folder. */ }
        }
      }
      if (saved.partial_stage && saved.partial && typeof saved.partial.state_rds_path === "string") {
        partialStages.set(saved.partial_stage, saved.partial);
        for (const plot of plotForStage[saved.partial_stage] ?? []) {
          try { await readPlot(plot.key, plot.view); }
          catch { /* A completed checkpoint remains usable without its plot preview. */ }
        }
        if (saved.partial_stage === "downstream" && saved.partial.completed_steps.includes("enrichment_analysis")) {
          try { await loadEnrichmentPlots(); } catch { /* Saved PDFs are still available in the output folder. */ }
        }
      }
      // Read the selected module, hubs and cached graphs before enabling completion.
      // This also restores enrichment even when the resumed page is Review.
      if (completedStages.has("modules")) await exploreModule(!moduleSelector?.value);
      window.dispatchEvent(new CustomEvent("hdwgcna:stage-state"));
      const page = completedStages.has("downstream") && saved.module_exploration_ready ? "review"
        : saved.partial_stage === "downstream" || completedStages.has("modules") ? "downstream"
        : saved.partial_stage === "modules" || completedStages.has("build_network") ? "modules" : "network";
      if (page === "review") {
        const subtitle = document.querySelector<HTMLElement>("#review-subtitle");
        if (subtitle) subtitle.textContent = "Analysis finished. Review the selected settings and generated files in the output folder.";
        window.dispatchEvent(new Event("hdwgcna:render-review"));
      }
      view.resumeToPage(page);
      if (saved.partial_stage === "modules") view.stageMessage("modules", "Saved module results loaded. Continue with the remaining module analysis steps.");
      else if (saved.partial_stage === "downstream") view.stageMessage("downstream", "Saved enrichment results loaded. Explore a module or run the remaining enrichment/save steps.");
      else view.stageMessage("build_network", "Saved results loaded. Continue from the first unfinished step.");
    } catch (error) {
      if (currentGeneration !== inspectionGeneration) return;
      view.show("error", `Could not load saved analysis: ${error instanceof Error ? error.message : "Unknown error"}`);
    } finally {
      view.setBusy(false);
    }
  });
  document.querySelector("#reset")?.addEventListener("click", () => { inspectionGeneration += 1; });
}
