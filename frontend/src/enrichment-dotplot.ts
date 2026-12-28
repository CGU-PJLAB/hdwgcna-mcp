import palettes from "./dotplot-colors";

export type EnrichmentRow = {
  module: string; pathway: string; database: string; padj: number;
  source: "enrichr" | "clusterProfiler"; combinedScore: number | null; geneRatio: number | null;
};
export type ModuleInfo = { name: string; color: string };
export type DotplotMode = "top5" | "manual";
const whitespace = (text: string): string => text.replace(/\s+/g, " ").trim();
const pathwayName = (row: EnrichmentRow): string => {
  const name = whitespace(row.pathway), database = whitespace(row.database);
  if (!database || !name.startsWith(database)) return name;
  const suffix = name.slice(database.length).trimStart();
  return suffix.startsWith(":") ? suffix.slice(1).trim() : name;
};
// Selection retains the original term/identifier and database independently of axis labels.
export const pathwayOptionKey = (row: EnrichmentRow): string => JSON.stringify([row.database, whitespace(row.pathway)]);
export const pathwayOptionLabel = (row: EnrichmentRow): string => `${whitespace(row.pathway)}${row.database ? ` [${whitespace(row.database)}]` : ""}`;
export const pathwayLabel = (row: EnrichmentRow): string => whitespace(pathwayName(row)
  .replace(/\b(?:GO|HP|MP|DOID|KEGG|REACTOME|WIKIPATHWAYS):\s*(?:[A-Z]+[-:]?)?\d+\b/gi, "")
  .replace(/\b(?:R-[A-Z]{3}-\d+|WP\d+|(?:hsa|mmu|rno|dre|dme|cel|sce|ath|map|ko)\d{5})\b/gi, "")
  .replace(/\(\s*\)|\[\s*\]/g, ""));
export const pathwayKey = pathwayLabel;
export const sizeValue = (row: EnrichmentRow): number => row.source === "enrichr"
  ? row.combinedScore !== null && row.combinedScore > 0 ? Math.log(row.combinedScore) : NaN
  : row.geneRatio !== null && row.geneRatio > 0 && row.geneRatio <= 1 ? row.geneRatio : NaN;
export const colorValue = (row: EnrichmentRow): number => row.source === "enrichr"
  ? Math.min(10, -Math.log(Math.max(row.padj, Number.MIN_VALUE))) : row.padj;
export const isPlottable = (row: EnrichmentRow): boolean =>
  !!row.module && !!pathwayLabel(row) && ["enrichr", "clusterProfiler"].includes(row.source)
  && Number.isFinite(row.padj) && row.padj >= 0 && row.padj <= 1 && Number.isFinite(sizeValue(row));

export const manualPathwayEligible = (row: EnrichmentRow): boolean => isPlottable(row) && row.padj < 0.05;

export function selectDotplotRows(rows: EnrichmentRow[], mode: DotplotMode, selected: string[] = []): EnrichmentRow[] {
  const unique = new Map<string, EnrichmentRow>();
  const selection = new Set(selected);
  for (const row of rows) {
    if (!isPlottable(row) || mode === "manual" && !selection.has(pathwayOptionKey(row))) continue;
    // Database is intentionally excluded: one point per displayed module/pathway.
    const key = JSON.stringify([row.module, pathwayKey(row)]);
    const previous = unique.get(key);
    if (!previous || row.padj < previous.padj) unique.set(key, row);
  }
  const ordered = [...unique.values()].sort((a, b) => a.padj - b.padj || pathwayLabel(a).localeCompare(pathwayLabel(b)));
  if (mode === "manual") return ordered;
  const counts = new Map<string, number>();
  return ordered.filter(row => {
    const n = counts.get(row.module) ?? 0;
    counts.set(row.module, n + 1);
    return n < 5;
  });
}

const svgElement = <K extends keyof SVGElementTagNameMap>(tag: K, attrs: Record<string, string | number> = {}, text?: string): SVGElementTagNameMap[K] => {
  const element = document.createElementNS("http://www.w3.org/2000/svg", tag);
  for (const [key, value] of Object.entries(attrs)) element.setAttribute(key, String(value));
  if (text !== undefined) element.textContent = text;
  return element;
};
export const wrapPathway = (label: string, length = 35): string[] => {
  const lines: string[] = []; let line = "";
  for (const word of whitespace(label).split(" ")) {
    if (line && line.length + word.length + 1 > length) { lines.push(line); line = ""; }
    let rest = word;
    while (rest.length > length) { lines.push(rest.slice(0, length)); rest = rest.slice(length); }
    line += `${line ? " " : ""}${rest}`;
  }
  if (line) lines.push(line);
  return lines;
};
const numberLabel = (value: number): string => value === 0 ? "0" : Math.abs(value) < 0.001 ? value.toExponential(1) : Number(value.toPrecision(3)).toString();
// Only legend breaks are rounded; geometry and tooltips retain raw values.
export function legendTicks(min: number, max: number, target = 4): number[] {
  if (!Number.isFinite(min) || !Number.isFinite(max) || max < min) return [];
  if (min === max) return [min];
  const raw = (max - min) / target;
  const magnitude = 10 ** Math.floor(Math.log10(raw));
  const step = [1, 2, 2.5, 5, 10].map(value => value * magnitude).find(value => value >= raw)!;
  const ticks: number[] = [];
  for (let index = Math.ceil(min / step); index <= Math.floor(max / step); index++) ticks.push(Number((index * step).toPrecision(12)));
  return ticks;
}
const moduleColor = (color: string): string => (palettes.module_colors as Record<string, string>)[color.toLowerCase()]
  ?? (/^#[\da-f]{6}([\da-f]{2})?$/i.test(color) ? color : "#808080");

export function renderDotplot(target: HTMLElement, input: EnrichmentRow[], moduleInfo: ModuleInfo[]): void {
  target.replaceChildren();
  const rows = selectDotplotRows(input, "manual", input.map(pathwayOptionKey));
  if (!rows.length) { target.textContent = "No plottable enrichment results are available."; return; }
  const sources = new Set(rows.map(row => row.source));
  if (sources.size !== 1) { target.textContent = "Enrichment results must use one scoring source per plot."; return; }
  const enrichr = rows[0].source === "enrichr";
  const present = new Set(rows.map(row => row.module));
  const modules = [...new Map(moduleInfo.map(m => [m.name, m])).values()];
  for (const name of present) if (!modules.some(m => m.name === name)) modules.push({name, color: name});
  const pathways = [...new Map(rows.map(row => [pathwayKey(row), row])).values()];
  const left = 300, top = 30, legendGap = 26, legendWidth = 155;
  const chartWidth = Math.max(280, modules.length * 42), step = chartWidth / modules.length;
  const legendX = left + chartWidth + legendGap, width = legendX + legendWidth + 20;
  const positions = new Map<string, { y: number; lines: string[] }>();
  let cursor = top;
  for (const row of pathways) {
    const lines = wrapPathway(pathwayLabel(row));
    const height = Math.max(38, lines.length * 17 + 12);
    positions.set(pathwayKey(row), {y: cursor + height / 2, lines}); cursor += height;
  }
  const stripY = cursor + 8, stripHeight = 18;
  const height = Math.max(stripY + 125, top + 325);
  const svg = svgElement("svg", {viewBox: `0 0 ${width} ${height}`, width, height, role: "img", "aria-label": `Enrichment dot plot: module by pathway; size is ${enrichr ? "log(Combined.Score)" : "GeneRatio"}; color is ${enrichr ? "-log(adjusted P), capped at 10" : "adjusted P"}`});
  svg.style.width = "100%"; svg.style.height = "auto"; svg.style.minWidth = `${width}px`;
  svg.append(svgElement("title", {}, "Enrichment across modules"));
  svg.append(svgElement("rect", {x: 0, y: 0, width, height, fill: "#fff"}));
  const sizeValues = rows.map(sizeValue), colorValues = rows.map(colorValue);
  const minSize = Math.min(...sizeValues), maxSize = Math.max(...sizeValues);
  const minColor = Math.min(...colorValues), maxColor = enrichr ? 10 : Math.max(...colorValues);
  // Like a continuous area scale, rescale finite data before applying the size range.
  const radius = (value: number) => maxSize === minSize ? 5.75 : 2.5 + 6.5 * Math.sqrt((value - minSize) / (maxSize - minSize));
  const palette = enrichr ? palettes.magma : palettes.viridis;
  const color = (value: number) => palette[Math.round((maxColor === minColor ? 0.5 : Math.max(0, Math.min(1, (value - minColor) / (maxColor - minColor)))) * 255)];
  for (let i = 0; i < modules.length; i++) {
    const x = left + (i + 0.5) * step;
    svg.append(svgElement("line", {x1: x, x2: x, y1: top, y2: cursor, stroke: "#e6e6e6"}));
  }
  for (const {y, lines} of positions.values()) {
    svg.append(svgElement("line", {x1: left, x2: left + chartWidth, y1: y, y2: y, stroke: "#e6e6e6"}));
    const label = svgElement("text", {x: left - 12, y: y - (lines.length - 1) * 8.5 + 4, "text-anchor": "end", "font-size": 12, "font-weight": 700, fill: "#000", "data-role": "pathway-label"});
    lines.forEach((line, i) => label.append(svgElement("tspan", {x: left - 12, dy: i ? 17 : 0}, line))); svg.append(label);
  }
  svg.append(svgElement("rect", {x: left, y: top, width: chartWidth, height: cursor - top, fill: "none", stroke: "#000", "stroke-width": 1}));
  for (const row of rows) {
    const dot = svgElement("circle", {cx: left + (modules.findIndex(m => m.name === row.module) + 0.5) * step, cy: positions.get(pathwayKey(row))!.y, r: radius(sizeValue(row)), fill: color(colorValue(row)), "data-role": "enrichment-point"});
    dot.append(svgElement("title", {}, `${row.module}\n${pathwayLabel(row)}\n${enrichr ? "log(Combined.Score)" : "GeneRatio"}: ${sizeValue(row)}\nAdjusted P value: ${row.padj}${enrichr ? `\n-log(adjusted P), capped at 10: ${colorValue(row)}` : ""}`)); svg.append(dot);
  }
  modules.forEach((module, i) => {
    const x = left + i * step, cx = x + step / 2;
    const tile = svgElement("rect", {x, y: stripY, width: step, height: stripHeight, fill: moduleColor(module.color), "data-role": "module-color", "data-module": module.name});
    tile.append(svgElement("title", {}, module.name)); svg.append(tile);
    svg.append(svgElement("text", {x: cx, y: stripY + stripHeight + 16, "text-anchor": "end", transform: `rotate(-45 ${cx} ${stripY + stripHeight + 16})`, "font-size": 12, fill: "#000", "data-role": "module-label"}, module.name));
  });
  svg.append(svgElement("text", {x: left + chartWidth / 2, y: stripY + 115, "text-anchor": "middle", "font-size": 13, fill: "#000"}, "Module"));
  // Independent right-hand legends; the module strip intentionally has no legend.
  const colorTitle = enrichr ? "-log(adjusted P)" : "Adjusted P value";
  svg.append(svgElement("text", {x: legendX, y: top + 8, "font-size": 12, "font-weight": 700, fill: "#000"}, colorTitle));
  const legendY = top + 20, legendHeight = 120;
  for (let i = 0; i < 256; i++) svg.append(svgElement("rect", {x: legendX, y: legendY + i * legendHeight / 256, width: 16, height: legendHeight / 256 + 0.1, fill: color(maxColor - i * (maxColor - minColor) / 255)}));
  // Enrichr uses clean reference ticks on the existing capped color scale,
  // never the selected observations or their min/mid/max as labels.
  const colorBreaks = enrichr ? [2, 4, 6, 8, 10].filter(value => value >= minColor && value <= maxColor) : legendTicks(minColor, maxColor, 5);
  colorBreaks.forEach(value => svg.append(svgElement("text", {x: legendX + 24, y: legendY + (maxColor === minColor ? 0.5 : (maxColor - value) / (maxColor - minColor)) * legendHeight + 4, "font-size": 11, fill: "#000", "data-role": "color-legend-tick"}, numberLabel(value))));
  const sizeY = legendY + legendHeight + 34;
  svg.append(svgElement("text", {x: legendX, y: sizeY, "font-size": 12, "font-weight": 700, fill: "#000"}, enrichr ? "log(Combined.Score)" : "GeneRatio"));
  const breaks = legendTicks(minSize, maxSize, 3);
  breaks.forEach((value, i) => {
    const y = sizeY + 24 + i * 28;
    svg.append(svgElement("circle", {cx: legendX + 12, cy: y, r: radius(value), fill: "#555"}));
    svg.append(svgElement("text", {x: legendX + 30, y: y + 4, "font-size": 11, fill: "#000"}, numberLabel(value)));
  });
  target.append(svg);
}
