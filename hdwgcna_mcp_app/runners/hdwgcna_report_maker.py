from __future__ import annotations

import csv
import json
import os
import re
import subprocess
from html import escape
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from urllib.parse import quote
from typing import Any


from hdwgcna_mcp_app.runners.history import outdated_steps
from hdwgcna_mcp_app.module_exploration import ModuleRequest, network_result, saved_selection
from hdwgcna_mcp_app.runners.hdwgcna import HDWGCNA_STEPS, read_script_settings


ProcessRunner = Callable[[Sequence[str], Path], object]


@dataclass(frozen=True)
class HDWGCNAReportRequest:
    hdwgcna_output_dir: Path
    report_output_path: Path | None = None
    narration_markdown: str | None = None

    def __post_init__(self) -> None:
        output_dir = Path(self.hdwgcna_output_dir).expanduser().resolve()
        object.__setattr__(self, "hdwgcna_output_dir", output_dir)
        if self.report_output_path is not None:
            object.__setattr__(
                self,
                "report_output_path",
                Path(self.report_output_path).expanduser().resolve(),
            )


@dataclass(frozen=True)
class HDWGCNAReportResult:
    report_html_path: Path
    report_rmd_path: Path
    command: list[str]
    artifacts: list[dict[str, Any]] = field(default_factory=list)
    step_summaries: list[dict[str, Any]] = field(default_factory=list)

    def to_mcp_response(self) -> dict[str, Any]:
        return {
            "report_html_path": str(self.report_html_path),
            "report_rmd_path": str(self.report_rmd_path),
            "command": self.command,
            "artifacts": self.artifacts,
            "step_summaries": self.step_summaries,
        }


class HDWGCNAReportRunner:
    def __init__(self, process_runner: ProcessRunner | None = None) -> None:
        self._process_runner = process_runner or _run_process

    def run(self, request: HDWGCNAReportRequest) -> HDWGCNAReportResult:
        if not request.hdwgcna_output_dir.exists():
            raise FileNotFoundError(
                f"hdWGCNA output directory does not exist: {request.hdwgcna_output_dir}"
            )

        report_html_path = (
            request.report_output_path
            or request.hdwgcna_output_dir / "hdwgcna_report.html"
        )
        report_rmd_path = request.hdwgcna_output_dir / "hdwgcna_report.Rmd"
        report_script_path = request.hdwgcna_output_dir / "hdwgcna_report.R"
        output_dir = request.hdwgcna_output_dir
        outdated = outdated_steps(output_dir)
        all_records = _completed_results(output_dir)
        records = [record for record in all_records if record[0] not in outdated]
        old_files = {Path(item["path"]).resolve() for step, _, payload in all_records if step in outdated
                     for item in payload.get("artifacts") or [] if isinstance(item, dict) and isinstance(item.get("path"), str)}
        selection = _selected_module_network(output_dir)
        current_files = {Path(item["path"]).resolve() for _, _, payload in records
                         for item in payload.get("artifacts") or [] if isinstance(item, dict) and isinstance(item.get("path"), str)}
        artifacts = [item for item in _discover_artifacts(output_dir, records, selection)
                     if Path(item["path"]) not in old_files - current_files]
        step_summaries = _load_step_summaries(output_dir, records, selection)
        if not artifacts and not step_summaries:
            raise ValueError("No hdWGCNA results were found in the selected output directory.")

        report_rmd = render_hdwgcna_report_rmd(
            title="hdWGCNA Report",
            narration_markdown=request.narration_markdown or "",
            step_summaries=step_summaries,
            artifacts=[
                {**artifact, "report_href": quote(os.path.relpath(artifact["path"], report_html_path.parent))}
                for artifact in artifacts
            ],
            outdated=outdated,
        )
        report_rmd_path.write_text(report_rmd, encoding="utf-8")
        report_script_path.write_text(
            render_hdwgcna_report_script(
                report_rmd_path=report_rmd_path,
                report_html_path=report_html_path,
                report_rmd=report_rmd,
            ),
            encoding="utf-8",
        )

        command = ["Rscript", str(report_script_path)]
        self._process_runner(command, request.hdwgcna_output_dir)

        if not report_html_path.exists():
            raise RuntimeError(
                f"hdWGCNA report render completed without HTML output: {report_html_path}"
            )

        return HDWGCNAReportResult(
            report_html_path=report_html_path,
            report_rmd_path=report_rmd_path,
            command=command,
            artifacts=artifacts,
            step_summaries=step_summaries,
        )


def render_hdwgcna_report_script(
    *, report_rmd_path: Path, report_html_path: Path, report_rmd: str
) -> str:
    del report_rmd  # The runner writes the Rmd directly; avoid embedding a huge one-line string in R.
    return "\n".join(
        [
            "suppressPackageStartupMessages({",
            "  library(rmarkdown)",
            "  library(knitr)",
            "  library(data.table)",
            "  library(DT)",
            "  library(htmltools)",
            "})",
            "",
            f"rmd_file <- {json.dumps(str(report_rmd_path))}",
            f"html_file <- {json.dumps(str(report_html_path))}",
            "dir.create(dirname(rmd_file), showWarnings = FALSE, recursive = TRUE)",
            "dir.create(dirname(html_file), showWarnings = FALSE, recursive = TRUE)",
            "if (!file.exists(rmd_file)) {",
            "  stop('R Markdown source does not exist: ', rmd_file, call. = FALSE)",
            "}",
            "",
            "if (rmarkdown::pandoc_available('1.12.3')) {",
            "  rmarkdown::render(",
            "    input = rmd_file,",
            "    output_file = basename(html_file),",
            "    output_dir = dirname(html_file),",
            "    quiet = TRUE",
            "  )",
            "  cat('hdWGCNA report rendered successfully.\\n')",
            "  cat('HTML report:', html_file, '\\n')",
            "} else {",
            "  stop(",
            "    'Pandoc >= 1.12.3 was not found; HTML rendering requires Pandoc. ',",
            "    'The R Markdown source remains at: ', rmd_file,",
            "    call. = FALSE",
            "  )",
            "}",
            "",
            "cat('R Markdown source:', rmd_file, '\\n')",
            "",
        ]
    )


def render_hdwgcna_report_rmd(
    *,
    title: str,
    narration_markdown: str,
    step_summaries: list[dict[str, Any]],
    artifacts: list[dict[str, Any]],
    outdated: list[str] | None = None,
) -> str:
    results = _render_saved_results(step_summaries, artifacts)
    sections = [
        _render_outdated(outdated or []),
        _render_executive_summary(
            narration_markdown=narration_markdown,
            step_summaries=step_summaries,
            artifacts=artifacts,
        ),
        results,
        "## Step Results {#step-results}\n\n" + _render_step_summaries(step_summaries) if step_summaries else "",
        _render_package_versions(),
        _render_all_artifacts(artifacts) if artifacts else "",
    ]
    return "\n".join(
        [
            "---",
            f"title: {json.dumps(title)}",
            'subtitle: "Interactive hdWGCNA module discovery, enrichment, and network interpretation report."',
            'author: "hdwgcna_mcp_app workflow"',
            "output:",
            "  html_document:",
            "    toc: false",
            "    theme: flatly",
            "    highlight: tango",
            "    code_folding: hide",
            "    df_print: paged",
            "---",
            "",
            "```{r setup, echo=FALSE, message=FALSE, warning=FALSE}",
            "suppressPackageStartupMessages({",
            "  library(knitr)",
            "  library(data.table)",
            "  library(DT)",
            "  library(htmltools)",
            "})",
            "knitr::opts_chunk$set(echo = FALSE, message = FALSE, warning = FALSE)",
            "pretty_column_names <- function(nms) { tools::toTitleCase(gsub('_', ' ', nms)) }",
            "fmt_sci <- function(x, digits = 3) { out <- formatC(x, format = 'f', digits = digits); abs_x <- abs(x); use_scientific <- !is.na(x) & abs_x > 0 & (abs_x < 1e-3 | abs_x > 1e3); out[use_scientific] <- formatC(x[use_scientific], format = 'e', digits = digits); out[use_scientific] <- sub('0+e', 'e', out[use_scientific]); out[use_scientific] <- sub('\\\\.e', 'e', out[use_scientific]); out[is.na(x)] <- NA_character_; out }",
            "preview_table <- function(df, page_length = 10, digits = 3, escape = TRUE, filter = 'top') { if (is.null(df) || nrow(df) == 0) return(htmltools::HTML('<div class=\"missing-block\">Table not available.</div>')); shown <- as.data.frame(df, check.names = FALSE); numeric_cols <- vapply(shown, is.numeric, logical(1)); numeric_targets <- which(numeric_cols) - 1L; if (any(numeric_cols)) shown[numeric_cols] <- lapply(shown[numeric_cols], fmt_sci, digits = digits); names(shown) <- pretty_column_names(names(shown)); DT::datatable(shown, rownames = FALSE, escape = escape, filter = filter, class = 'qc-table stripe hover compact', options = list(pageLength = page_length, scrollX = TRUE, autoWidth = TRUE, columnDefs = if (length(numeric_targets)) list(list(className = 'dt-right', targets = numeric_targets)) else list())) }",
            "```",
            "",
            _render_report_css(),
            _render_report_js(),
            "",
            f"<!-- # {title} -->",
            _render_hero_and_nav(
                title, _executive_summary_values(step_summaries, artifacts),
                bool(results), bool(step_summaries), bool(artifacts),
            ),
            "",
            *(section for section in sections if section),
            "",
        ]
    )


def _render_report_css() -> str:
    return "\n".join(
        [
            "<style>",
            ":root { --bg: #f7f9fb; --card: #ffffff; --text: #243043; --muted: #65748b; --accent: #2563eb; --accent-light: #eaf1ff; --line: #d8e0ea; --note-bg: #ecfdf5; --note-border: #a7f3d0; --note-text: #064e3b; }",
            "body { background: var(--bg); color: var(--text); font-family: 'Lato', 'Helvetica Neue', Helvetica, Arial, sans-serif; line-height: 1.6; }",
            ".main-container { max-width: 1080px !important; padding: 32px 20px 60px !important; }",
            ".title, .subtitle, .author, .date { display: none; }",
            ".hero { background: linear-gradient(135deg, #eaf1ff, #ffffff); border: 1px solid var(--line); border-radius: 20px; padding: 34px; margin-bottom: 24px; box-shadow: 0 8px 24px rgba(31, 41, 55, 0.06); }",
            ".hero h1 { margin: 0 0 8px; font-size: 2rem; line-height: 1.25; font-weight: 760; }",
            ".subtitle-text { color: var(--muted); font-size: 1.03rem; margin: 0 0 18px; max-width: 820px; }",
            ".hero-meta { display: grid; grid-template-columns: repeat(auto-fit, minmax(150px, 1fr)); gap: 10px; margin-top: 18px; }",
            ".hero-meta-item { border: 1px solid #d7e4f5; background: rgba(255,255,255,0.72); border-radius: 12px; padding: 10px 12px; }",
            ".hero-meta-label { color: var(--muted); font-size: 11px; font-weight: 780; text-transform: uppercase; letter-spacing: 0.05em; }",
            ".hero-meta-value { color: var(--text); font-size: 15px; font-weight: 760; margin-top: 2px; white-space: nowrap; overflow: hidden; text-overflow: ellipsis; }",
            ".hero, .report-nav, .card, .section.level1, .section.level2 { box-sizing: border-box; max-width: 1080px; margin-left: auto; margin-right: auto; }",
            ".card, .section.level1, .section.level2 { background: var(--card); border: 1px solid var(--line); border-radius: 16px; padding: 24px; margin-top: 20px; margin-bottom: 20px; box-shadow: 0 6px 18px rgba(31, 41, 55, 0.04); overflow-x: auto; }",
            "h1, h2, h3 { letter-spacing: 0; }",
            ".section.level1 > h1, .section.level2 > h2 { margin: 0 0 22px; font-size: 1.9rem; line-height: 1.25; border-left: 7px solid var(--accent); padding: 9px 0 9px 14px; font-weight: 780; color: #1f2937; background: linear-gradient(90deg, var(--accent-light), rgba(234,241,255,0)); border-radius: 0 12px 12px 0; }",
            ".section.level3 > h3, .card h2 { margin: 0 0 16px; font-size: 1.25rem; border-left: 6px solid var(--accent); padding-left: 12px; font-weight: 740; }",
            ".workflow-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(175px, 1fr)); gap: 14px; margin-top: 18px; }",
            ".workflow-step { border: 1px solid #d7e4f5; background: linear-gradient(180deg, #ffffff 0%, #f8fbff 100%); border-radius: 14px; padding: 16px; min-height: 128px; }",
            ".step-icon { display: inline-flex; align-items: center; justify-content: center; width: 34px; height: 34px; border-radius: 10px; background: var(--accent-light); color: #174ea6; font-weight: 820; margin-bottom: 10px; }",
            ".step-title { font-weight: 780; color: #1f2937; margin-bottom: 6px; }",
            ".step-copy { color: var(--muted); font-size: 13px; line-height: 1.45; margin: 0; }",
            ".report-lede { position: relative; display: block; padding: 20px 24px 20px 26px; border: 1px solid #d6e4f5; border-left: 7px solid var(--accent); border-radius: 16px; background: linear-gradient(135deg, #f8fbff 0%, #ffffff 72%); color: var(--text); margin: 18px 0 26px; box-shadow: 0 8px 22px rgba(31, 41, 55, 0.055); overflow: hidden; }",
            ".report-lede::after { content: ''; position: absolute; right: -48px; top: -54px; width: 140px; height: 140px; border-radius: 50%; background: rgba(37, 99, 235, 0.07); pointer-events: none; }",
            ".lede-kicker { display: inline-flex; align-items: center; gap: 8px; width: fit-content; color: #1d4ed8; margin-bottom: 8px; font-size: 13px; font-weight: 820; letter-spacing: 0.035em; text-transform: uppercase; white-space: nowrap; }",
            ".lede-kicker::before { content: ''; width: 12px; height: 12px; border: 3px solid #2563eb; border-radius: 50%; box-shadow: inset 0 0 0 2px #ffffff; background: #93c5fd; }",
            ".lede-copy { color: #334155; font-size: 15px; line-height: 1.7; max-width: 900px; margin: 0; }",
            ".metric-grid, .dashboard-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(190px, 1fr)); gap: 16px; margin: 20px 0 28px 0; }",
            ".dashboard-card, .metric-card, .hdwgcna-card { min-height: 116px; border: 1px solid var(--line); background: linear-gradient(180deg, #ffffff 0%, #f8fafc 100%); border-radius: 12px; padding: 16px; display: flex; flex-direction: column; justify-content: space-between; }",
            ".dashboard-label, .metric-label, .hdwgcna-card h3 { color: var(--muted); font-size: 12px; text-transform: uppercase; letter-spacing: 0.05em; font-weight: 760; margin: 0; }",
            ".dashboard-value, .metric-value, .hdwgcna-value { color: var(--text); font-size: 28px; line-height: 1.1; font-weight: 780; margin: 8px 0; }",
            ".hdwgcna-primary { grid-column: 1 / -1; min-height: unset; display: block; }",
            ".hdwgcna-note, .dashboard-note, .metric-note { color: var(--muted); font-size: 12.5px; line-height: 1.35; }",
            ".hdwgcna-card-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(190px, 1fr)); gap: 16px; margin: 20px 0 28px; }",
            ".hdwgcna-bubble, .callout, .decision-note { border: 1px solid var(--note-border); background: var(--note-bg); color: var(--note-text); padding: 14px 16px; border-radius: 14px; margin: 16px 0; }",
            ".hdwgcna-bubble h3 { margin: 0 0 8px; font-size: 1rem; font-weight: 800; }",
            ".report-nav { position: sticky; top: 10px; z-index: 20; display: grid; grid-template-columns: repeat(auto-fit, minmax(180px, 1fr)); gap: 8px; background: rgba(255,255,255,0.94); border: 1px solid var(--line); border-radius: 14px; padding: 10px; margin-top: 18px; margin-bottom: 24px; box-shadow: 0 10px 24px rgba(31, 41, 55, 0.07); backdrop-filter: blur(8px); }",
            ".report-nav a { display: flex; align-items: center; gap: 8px; min-height: 38px; color: #334155; text-decoration: none; font-size: 13px; font-weight: 700; line-height: 1.2; padding: 8px 10px; border-radius: 10px; border: 1px solid transparent; }",
            ".report-nav a::before { content: ''; width: 7px; height: 7px; flex: 0 0 7px; border-radius: 50%; background: var(--accent); opacity: 0.6; }",
            ".report-nav a:hover { background: var(--accent-light); border-color: #c9dcff; color: #174ea6; text-decoration: none; }",
            ".figure-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(320px, 1fr)); gap: 16px; align-items: start; margin: 14px 0 24px; }",
            ".report-figure { position: relative; margin: 0 0 18px; padding: 12px; border: 1px solid var(--line); background: #ffffff; border-radius: 14px; }",
            ".figure-lightbox { display: block; cursor: zoom-in; }",
            ".figure-download { position: absolute; top: 18px; right: 18px; z-index: 2; display: inline-flex; align-items: center; justify-content: center; min-height: 30px; padding: 5px 10px; border-radius: 8px; border: 1px solid var(--line); background: rgba(255,255,255,0.92); color: #174ea6; font-size: 12px; font-weight: 750; text-decoration: none; box-shadow: 0 4px 12px rgba(15, 23, 42, 0.12); }",
            ".figure-download:hover { background: var(--accent-light); border-color: #c9dcff; color: #174ea6; text-decoration: none; }",
            ".report-figure img, .hdwgcna-artifact-img { display: block; width: 100%; height: auto; max-width: 100%; border-radius: 8px; }",
            ".figure-caption { color: #475569; font-size: 13.5px; line-height: 1.55; margin-top: 12px; padding-top: 10px; border-top: 1px solid #eef2f7; }",
            ".figure-lightbox-overlay { position: fixed; inset: 0; z-index: 9999; display: none; align-items: center; justify-content: center; padding: 28px; background: rgba(15, 23, 42, 0.82); }",
            ".figure-lightbox-overlay.is-open { display: flex; }",
            ".figure-lightbox-panel { position: relative; max-width: min(94vw, 1500px); max-height: 92vh; }",
            ".figure-lightbox-panel img { display: block; max-width: 100%; max-height: 86vh; border-radius: 10px; background: #ffffff; box-shadow: 0 18px 50px rgba(0,0,0,0.35); }",
            ".figure-lightbox-actions { display: flex; justify-content: flex-end; gap: 8px; margin-bottom: 10px; }",
            ".figure-lightbox-actions a, .figure-lightbox-actions button { border: 1px solid rgba(255,255,255,0.35); background: rgba(255,255,255,0.96); color: #172033; border-radius: 8px; padding: 7px 11px; font-size: 13px; font-weight: 750; text-decoration: none; cursor: pointer; }",
            ".missing-block { border: 2px dashed #cbd5e1; background: #f8fafc; color: #64748b; padding: 18px; border-radius: 16px; }",
            ".table-wrap, .dataTables_wrapper { width: 100%; overflow-x: auto; border: 1px solid var(--line); border-radius: 14px; margin: 14px 0 22px; background: #ffffff; box-shadow: 0 2px 10px rgba(15, 23, 42, 0.035); padding: 8px; }",
            "table.qc-table, table, .table, table.dataTable { width: 100%; border-collapse: separate !important; border-spacing: 0 !important; margin: 0 !important; background: #ffffff; font-size: 14.5px; line-height: 1.48; color: var(--text); }",
            "table.qc-table thead th, table > thead > tr > th, table.dataTable thead th { background: #f1f5f9; color: #263445; font-weight: 780; border-bottom: 1px solid var(--line); padding: 13px 15px; white-space: normal; vertical-align: middle; text-align: left !important; }",
            "table.qc-table tbody td, table > tbody > tr > td, table.dataTable tbody td { border-top: 1px solid #eef2f7; padding: 12px 15px; vertical-align: top; white-space: normal; overflow-wrap: break-word; word-break: normal; text-align: left !important; }",
            "table.qc-table tbody tr:nth-child(even), table > tbody > tr:nth-child(even), table.dataTable tbody tr:nth-child(even) { background: #fbfdff; }",
            "table.dataTable tbody td.dt-right, table.dataTable thead th.dt-right { text-align: right !important; font-variant-numeric: tabular-nums; }",
            "#TOC, .tocify { display: none !important; }",
            "@media (max-width: 860px) { .workflow-grid, .dashboard-grid { grid-template-columns: 1fr; } .hero { padding: 24px; } .report-lede { padding: 17px 18px 17px 20px; margin: 14px 0 22px; } }",
            "</style>",
        ]
    )


def _render_report_js() -> str:
    return "\n".join(
        [
            "<script>",
            "document.addEventListener('DOMContentLoaded', function() {",
            '  var overlay = document.createElement(\'div\'); overlay.className = \'figure-lightbox-overlay\'; overlay.innerHTML = \'<div class="figure-lightbox-panel"><div class="figure-lightbox-actions"><a class="figure-lightbox-download" href="#" download>Download</a><button type="button" class="figure-lightbox-close">Close</button></div><img alt="Expanded report figure"/></div>\'; document.body.appendChild(overlay);',
            "  var overlayImg = overlay.querySelector('img'); var overlayDownload = overlay.querySelector('.figure-lightbox-download');",
            "  function figureFileName(link) { var source = link.getAttribute('data-source-path') || link.getAttribute('href') || 'report_figure.png'; return source.split('/').pop().split('?')[0].split('#')[0] || 'report_figure.png'; }",
            "  function embeddedFigureSrc(link) { var img = link.querySelector('img'); return img ? img.getAttribute('src') : link.getAttribute('data-embedded-src'); }",
            "  function downloadEmbeddedFigure(src, filename) { if (!src) return; fetch(src).then(function(response) { return response.blob(); }).then(function(blob) { var url = URL.createObjectURL(blob); var a = document.createElement('a'); a.href = url; a.download = filename || 'report_figure.png'; document.body.appendChild(a); a.click(); a.remove(); setTimeout(function() { URL.revokeObjectURL(url); }, 1000); }).catch(function() { var a = document.createElement('a'); a.href = src; a.download = filename || 'report_figure.png'; document.body.appendChild(a); a.click(); a.remove(); }); }",
            "  document.querySelectorAll('.figure-download').forEach(function(link) { var figure = link.closest('.report-figure'); var imageLink = figure ? figure.querySelector('.figure-lightbox') : null; if (!imageLink) return; var embeddedSrc = embeddedFigureSrc(imageLink); link.href = '#'; link.setAttribute('data-embedded-src', embeddedSrc || ''); link.setAttribute('download', figureFileName(imageLink)); link.addEventListener('click', function(event) { event.preventDefault(); downloadEmbeddedFigure(link.getAttribute('data-embedded-src'), link.getAttribute('download')); }); });",
            "  function closeLightbox() { overlay.classList.remove('is-open'); overlayImg.removeAttribute('src'); }",
            "  overlay.querySelector('.figure-lightbox-close').addEventListener('click', closeLightbox); overlay.addEventListener('click', function(event) { if (event.target === overlay) closeLightbox(); }); document.addEventListener('keydown', function(event) { if (event.key === 'Escape') closeLightbox(); });",
            "  overlayDownload.addEventListener('click', function(event) { event.preventDefault(); downloadEmbeddedFigure(overlayDownload.getAttribute('data-embedded-src'), overlayDownload.getAttribute('download')); });",
            "  document.querySelectorAll('.figure-lightbox').forEach(function(link) { link.addEventListener('click', function(event) { event.preventDefault(); var embeddedSrc = embeddedFigureSrc(link); overlayImg.src = embeddedSrc; overlayDownload.href = '#'; overlayDownload.setAttribute('data-embedded-src', embeddedSrc || ''); overlayDownload.setAttribute('download', figureFileName(link)); overlay.classList.add('is-open'); }); });",
            "});",
            "</script>",
        ]
    )


def _render_hero_and_nav(
    title: str, values: dict[str, str], has_results: bool, has_steps: bool, has_artifacts: bool
) -> str:
    nav_items = [("#executive-summary", "Executive Summary")]
    if has_results:
        nav_items.append(("#analysis-results", "Analysis Results"))
    if has_steps:
        nav_items.append(("#step-results", "Step Results"))
    nav_items.append(("#package-versions", "Package Versions"))
    if has_artifacts:
        nav_items.append(("#artifacts-list", "Artifacts"))
    nav_links = "".join(f'<a href="{href}">{label}</a>' for href, label in nav_items)
    metrics = [
        _hero_meta_item(label, escape(values[key]))
        for label, key in (
            ("Analyzed Cell Type", "analyzed_cell_type"),
            ("Modules", "modules_detected"),
            ("Soft Power", "chosen_soft_power"),
        )
        if not values[key].startswith("Not detected")
    ]
    return "\n".join(
        [
            f'<section class="hero"><h1>{escape(title)}</h1>',
            '<div class="hero-meta">',
            *metrics,
            _hero_meta_item("Generated", "`r format(Sys.Date(), '%Y-%m-%d')`"),
            "</div></section>",
            f'<nav class="report-nav" aria-label="Report sections">{nav_links}</nav>',
        ]
    )


def _hero_meta_item(label: str, value: str) -> str:
    return f'<div class="hero-meta-item"><div class="hero-meta-label">{label}</div><div class="hero-meta-value">{value}</div></div>'


def _render_executive_summary(
    *,
    narration_markdown: str,
    step_summaries: list[dict[str, Any]],
    artifacts: list[dict[str, Any]],
) -> str:
    values = _executive_summary_values(step_summaries, artifacts)
    cards = [
        _executive_card(label, escape(values[key]))
        for label, key in (
            ("Analyzed Cell Type", "analyzed_cell_type"),
            ("Modules Detected", "modules_detected"),
            ("Metacells Created", "metacells_created"),
            ("Chosen Soft Power", "chosen_soft_power"),
        )
        if not values[key].startswith("Not detected")
    ]
    if artifacts:
        cards.append(_executive_card("Evidence Generated", values["evidence_generated"]))
    if narration_markdown.strip():
        cards.insert(0, "\n".join([
            '<div class="hdwgcna-card hdwgcna-primary">',
            "<h3>Primary Interpretation</h3>",
            "",
            _plain_text(narration_markdown),
            "",
            "</div>",
        ]))
    return "\n".join([
        "## Executive Summary {#executive-summary}",
        "",
        '<div class="hdwgcna-card-grid">',
        *cards,
        "</div>",
    ])


def _render_outdated(outdated: list[str]) -> str:
    if not outdated:
        return ""
    return "\n".join([
        "## Steps to Run Again {#steps-to-run-again}",
        "",
        "An earlier step was run again after these steps. Their old results are not shown in this report.",
        "",
        *(f"- {step.replace('_', ' ')}" for step in outdated),
    ])


def _plain_text(text: str) -> str:
    """Show the text as written. Encoded punctuation cannot form R chunks, inline R code, YAML or HTML."""
    def encode(line: str) -> str:
        return "".join(c if c.isalnum() or c in " .,:;%" else f"&#{ord(c)};" for c in line.strip())

    paragraphs = re.split(r"\n\s*\n", text.strip())
    return "\n".join("<p>" + "<br>".join(encode(line) for line in paragraph.splitlines()) + "</p>" for paragraph in paragraphs)


def _executive_card(title: str, value: str) -> str:
    return "\n".join(
        [
            '<div class="hdwgcna-card">',
            f"<h3>{title}</h3>",
            f'<div class="hdwgcna-value">{value}</div>',
            "</div>",
        ]
    )


def _section_lede(kicker: str, copy: str) -> str:
    return (
        '<div class="report-lede">'
        f'<div class="lede-kicker">{kicker}</div>'
        f'<div class="lede-copy">{copy}</div>'
        "</div>"
    )


def _render_saved_results(
    step_summaries: list[dict[str, Any]], artifacts: list[dict[str, Any]]
) -> str:
    steps = {item["step"] for item in step_summaries}
    types = {item["type"] for item in artifacts}

    def has_files(*artifact_types: str) -> bool:
        return not types.isdisjoint(artifact_types)

    sections = []
    if "inspect_seurat_metadata" in steps:
        data = _summary_for(step_summaries, "inspect_seurat_metadata")
        sections.append("### Input Data Inspection\n\n" + _field_table(
            "Seurat object",
            [
                ("Cells", data.get("cells")),
                ("Features", data.get("features")),
                ("Assays", data.get("assays")),
                ("Reductions", data.get("reductions")),
                ("Metadata columns", data.get("metadata_colnames")),
            ],
        ))

    if steps & {"prepare_data", "setup_metacells"} or has_files("metacell_distribution_png", "metacell_counts_png", "metacell_counts_csv"):
        context = _report_context(step_summaries, "prepare_data", "setup_metacells")
        sections.append(_render_initialization(context, step_summaries, artifacts))
    if steps & {"test_soft_powers", "select_soft_power"} or has_files("soft_power_png", "soft_power_table_csv"):
        context = _report_context(step_summaries, "test_soft_powers", "select_soft_power")
        sections.append(_render_soft_power(context, artifacts))
    if "construct_network" in steps or has_files("dendrogram_png"):
        context = _report_context(step_summaries, "construct_network")
        sections.append(_render_network_construction(context, artifacts))
    if steps & {"export_modules", "export_hub_genes", "plot_kmes"} or has_files("kme_distributions_png", "modules_csv", "hub_genes_csv"):
        sections.append(_render_kme(artifacts))
    if steps & {"plot_module_activity_umap", "plot_module_correlogram", "compute_module_scores"} or has_files("module_eigengene_umap_png", "module_correlogram_png", "module_scores_umap_png"):
        context = _report_context(step_summaries, "plot_module_activity_umap", "compute_module_scores")
        sections.append(_render_intermodular(context, artifacts))
    if steps & {"plot_hub_gene_network", "plot_gene_network_umap"} or has_files("hub_gene_network_png", "gene_network_umap_png"):
        sections.append(_render_network_visualization(
            _report_context(step_summaries, "plot_hub_gene_network"),
            _report_context(step_summaries, "plot_gene_network_umap"),
            artifacts,
        ))
    if "selected_module_network" in steps:
        selection = _summary_for(step_summaries, "selected_module_network")
        sections.append("\n\n".join([
            "### Selected Module Network",
            _field_table("Plot settings", [
                ("Module", selection.get("module")),
                ("Inner genes", selection.get("n_inner")),
                ("Outer genes", selection.get("n_outer")),
            ]),
            _render_image_artifact("Selected module network", artifacts, "selected_module_network_png"),
            _render_file_links("Network PDF", artifacts, {"selected_module_network_pdf"}),
        ]))
    if "enrichment_analysis" in steps or has_files("enrichment_csv", "enrichr_plot") or any(item.get("section") == "enrichr_plots" for item in artifacts):
        sections.append(_render_enrichment(_report_context(step_summaries, "enrichment_analysis"), artifacts))
    outputs = _render_final_outputs(artifacts)
    if outputs:
        sections.append("### Saved Outputs\n\n" + outputs)
    return "\n\n".join(["## Analysis Results {#analysis-results}", *sections]) if sections else ""


def _render_initialization(
    context: dict[str, Any], step_summaries: list[dict[str, Any]], artifacts: list[dict[str, Any]]
) -> str:
    prepare = _summary_for(step_summaries, "prepare_data")
    metacells = _summary_for(step_summaries, "setup_metacells")
    return "\n".join(
        [
            "### Metacell Preparation",
            "",
            _bubble(
                "Initialization",
                "Metacell preparation groups similar cells for co-expression analysis.",
            ),
            _field_table(
                "Input metadata",
                [
                    ("Input Seurat object", Path(context["input_rds_path"]).name if context["input_rds_path"] else None),
                    ("Analyzed cell type", context["group_name"]),
                    ("Annotation column", context["annotation_column"]),
                    ("Condition column", context["condition_column"]),
                    ("Sample column", context["sample_column"]),
                    (
                        "Available metadata columns",
                        _format_value(prepare.get("metadata_columns")),
                    ),
                ],
            ),
            _key_value_datatable(
                "Annotation counts",
                "annotation_counts",
                prepare.get("annotation_counts"),
            ),
            _key_value_datatable(
                "Condition counts", "condition_counts", prepare.get("condition_counts")
            ),
            _field_table(
                "Metacell construction",
                [
                    (
                        "hdWGCNA name",
                        _value(metacells, "wgcna_name", context["wgcna_name"]),
                    ),
                    (
                        "Grouping variables",
                        _format_value(metacells.get("group_by") or context["group_by"]),
                    ),
                    (
                        "Input cells",
                        _value(
                            metacells,
                            "n_input_cells",
                            _value(metacells, "n_cells_read"),
                        ),
                    ),
                    (
                        "Metacells created",
                        _value(
                            metacells,
                            "n_metacells_created",
                            _value(metacells, "n_metacells"),
                        ),
                    ),
                    ("Metacell k", context["metacell_k"]),
                    ("Max shared cells", context["max_shared"]),
                    ("Minimum cells per group", context["min_cells"]),
                    ("Target metacells", context["target_metacells"]),
                    ("Reduction", context["reduction"]),
                    ("Gene-selection fraction", context["fraction"]),
                    ("Cells selected", metacells.get("n_cells_selected")),
                    ("Metacell identity", metacells.get("ident_group") or context["ident_group"]),
                    (
                        "Gene selection",
                        context["gene_select"],
                    ),
                ],
            ),
            _render_image_artifact("Metacell distribution", artifacts, "metacell_distribution_png"),
            _render_image_artifact("Metacell counts by group", artifacts, "metacell_counts_png"),
            _render_csv_artifact("Metacell counts table", artifacts, {"metacell_counts_csv"}),
        ]
    )


def _render_soft_power(context: dict[str, Any], artifacts: list[dict[str, Any]]) -> str:
    return "\n".join(
        [
            "### Soft-Thresholding Power Selection",
            "",
            _bubble(
                "Soft-power diagnostics",
                "The diagnostics show scale-free fit and mean connectivity across tested powers.",
            ),
            _render_image_artifact(
                "Soft-thresholding power diagnostics", artifacts, "soft_power_png"
            ),
            _render_csv_artifact("Tested powers table", artifacts, {"soft_power_table_csv"}),
            _field_table(
                "Soft-power diagnostics and selection",
                [
                    ("R2 threshold", context["r2_threshold"]),
                    ("Recommended power", context["selected_soft_power"]),
                    ("Selected R2", context["selected_r2"]),
                    (
                        "Selected mean connectivity",
                        context["selected_mean_connectivity"],
                    ),
                    ("Network type", context["network_type"]),
                ],
            ),
            _interpretation(
                "The selected soft-thresholding power controls how strongly gene-gene correlations are emphasized when building the weighted network. A suitable value balances high scale-free topology fit with sufficient mean connectivity so that modules remain biologically interpretable rather than overly sparse."
            ),
        ]
    )


def _render_network_construction(
    context: dict[str, Any], artifacts: list[dict[str, Any]]
) -> str:
    return "\n".join(
        [
            "### Co-Expression Network Construction",
            "",
            _bubble(
                "Network construction",
                "The weighted co-expression network is built from the assigned expression matrix, then modules are detected and merged based on TOM-derived structure.",
            ),
            _field_table(
                "Network construction parameters",
                [
                    ("Power used", context["soft_power"]),
                    ("Fit at power used", context["used_power_r2"]),
                    ("Mean connectivity at power used", context["used_power_mean_connectivity"]),
                    ("Network genes", context["n_network_genes"]),
                    ("Network type", context["network_type"]),
                    ("TOM type", context["tom_type"]),
                    ("Correlation type", context["cor_type"]),
                    ("Minimum module size", context["min_module_size"]),
                    ("Merge cut height", context["merge_cut_height"]),
                ],
            ),
            _render_image_artifact("hdWGCNA dendrogram", artifacts, "dendrogram_png"),
            _interpretation(
                "The dendrogram groups genes by topological overlap, where branches represent sets of genes with similar co-expression neighborhoods. Colored modules correspond to detected gene programs; merged modules reflect programs with highly similar eigengene profiles."
            ),
        ]
    )


def _render_kme(artifacts: list[dict[str, Any]]) -> str:
    return "\n".join(
        [
            "### Module Membership and Hub Genes",
            "",
            _bubble(
                "kME and hub genes",
                "kME values rank genes by correlation with their module eigengene and identify candidate hub genes within each module.",
            ),
            _render_image_artifact(
                "kME distributions by module", artifacts, "kme_distributions_png"
            ),
            _render_module_summary_cards(artifacts),
            _render_csv_artifact(
                "Modules table",
                artifacts,
                {"modules_csv", "table_csv"},
                preferred_names={"monocyte_modules.csv", "modules.csv"},
            ),
            _render_csv_artifact(
                "Hub genes table",
                artifacts,
                {"hub_genes_csv", "table_csv"},
                preferred_names={"monocyte_hub_genes.csv", "hub_genes.csv"},
            ),
            _interpretation(
                "Genes with high kME are highly correlated with the module eigengene and are candidate hub genes. Hub genes may drive or mark the biological process represented by the module, but they should be interpreted with module enrichment, expression pattern, and biological prior knowledge."
            ),
        ]
    )


def _render_module_summary_cards(artifacts: list[dict[str, Any]]) -> str:
    modules_artifact = _find_artifact(
        artifacts,
        {"modules_csv", "table_csv"},
        preferred_names={"monocyte_modules.csv", "modules.csv"},
    )
    if modules_artifact is None:
        return ""
    summary = _module_table_summary(Path(str(modules_artifact.get("path", ""))))
    cards = [
        _executive_card("Total Module Rows", summary["total_rows"]),
        _executive_card("Non-Grey Modules", summary["non_grey_modules"]),
        _executive_card("Top Module By Gene Count", summary["top_module"]),
    ]
    return "\n".join(
        [
            "#### Module table summary",
            "",
            '<div class="hdwgcna-card-grid">',
            *cards,
            "</div>",
        ]
    )


def _module_table_summary(path: Path) -> dict[str, str]:
    fallback = {
        "total_rows": "Not detected",
        "non_grey_modules": "Not detected",
        "top_module": "Not detected",
    }
    if not path.exists():
        return fallback
    try:
        with path.open(newline="", encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle))
    except (OSError, csv.Error, UnicodeDecodeError):
        return fallback
    if not rows:
        return {**fallback, "total_rows": "0"}
    module_counts: dict[str, int] = {}
    for row in rows:
        module = (
            row.get("module")
            or row.get("Module")
            or row.get("color")
            or row.get("Color")
            or ""
        ).strip()
        if module:
            module_counts[module] = module_counts.get(module, 0) + 1
    non_grey = {
        module: count
        for module, count in module_counts.items()
        if module.lower() not in {"grey", "gray"}
    }
    if non_grey:
        top_module, top_count = max(non_grey.items(), key=lambda item: item[1])
        top_summary = f"{top_module} ({top_count} genes)"
    else:
        top_summary = "Not detected"
    return {
        "total_rows": str(len(rows)),
        "non_grey_modules": str(len(non_grey)),
        "top_module": top_summary,
    }


def _render_intermodular(
    context: dict[str, Any], artifacts: list[dict[str, Any]]
) -> str:
    return "\n".join(
        [
            "### Module Activity, Correlation and Scores",
            "",
            _bubble(
                "Module activity and relationships",
                "Module eigengenes and scores are visualized on UMAP and module correlations are summarized in a correlogram.",
            ),
            _render_image_artifact(
                "Module eigengene activity on UMAP",
                artifacts,
                "module_eigengene_umap_png",
            ),
            _render_image_artifact(
                "Module eigengene correlation heatmap",
                artifacts,
                "module_correlogram_png",
            ),
            _render_image_artifact(
                "Module expression scores on UMAP", artifacts, "module_scores_umap_png"
            ),
            _field_table(
                "Module score parameters",
                [
                    ("Scoring method", context["module_score_method"]),
                    ("Genes per module score", context["module_score_n_genes"]),
                    ("UMAP reduction", context["umap_reduction"]),
                ],
            ),
            _interpretation(
                "UMAP visualizations reveal where each module is active in the cellular embedding. The correlogram summarizes similarity among modules; strongly correlated modules may represent related pathways or cell states, while anti-correlated modules may reflect opposing biological programs."
            ),
        ]
    )


def _render_enrichment(context: dict[str, Any], artifacts: list[dict[str, Any]]) -> str:
    return "\n".join(
        [
            "### Functional Enrichment",
            "",
            _bubble(
                "Functional enrichment",
                "Module genes are queried against selected Enrichr databases to assign candidate pathway and biological-process labels.",
            ),
            _field_table(
                "Enrichment settings",
                [
                    ("Databases", context["enrichr_dbs"]),
                    ("Analyzed modules", context["analysis_scope"]),
                    ("Enrichment rows", context["n_enrichment_rows"]),
                    ("Max genes per module", context["enrichr_max_genes"]),
                    ("Terms plotted per module", context["enrichr_n_terms"]),
                ],
            ),
            _render_csv_artifact(
                "Enrichment results table",
                artifacts,
                {"enrichment_csv", "table_csv"},
                preferred_names={"monocyte_enrichment.csv", "enrichment.csv"},
            ),
            _render_enrichr_gallery(artifacts),
            _interpretation(
                "Functional enrichment links each co-expression module to known pathways, biological processes, or gene sets. Enriched terms should be interpreted as hypotheses about module function and prioritized when they are consistent with hub genes and module activity patterns."
            ),
        ]
    )


def _render_network_visualization(
    hub: dict[str, Any], umap: dict[str, Any], artifacts: list[dict[str, Any]]
) -> str:
    return "\n".join(
        [
            "### Network Visualizations",
            "",
            _bubble(
                "Co-expression network visualization",
                "Hub genes and module genes are displayed in network plots to summarize the inferred co-expression structure.",
            ),
            _render_image_artifact(
                "Hub gene co-expression network", artifacts, "hub_gene_network_png"
            ),
            _field_table(
                "Hub network parameters",
                [
                    ("Hubs shown per module", min(3, hub["n_hubs"]) if isinstance(hub["n_hubs"], int) else None),
                    ("Other genes", hub["n_other"]),
                    ("Edge proportion", hub["edge_prop"]),
                ],
            ),
            _render_image_artifact(
                "Module gene-network UMAP", artifacts, "gene_network_umap_png"
            ),
            _field_table(
                "Gene-network UMAP parameters",
                [
                    ("Hubs used to compute UMAP", umap["n_hubs"]),
                    ("Edge proportion", umap["module_umap_edge_prop"]),
                    ("Labeled hubs", umap["module_umap_label_hubs"]),
                ],
            ),
            _interpretation(
                "Network visualizations show how hub genes and module genes relate within the inferred co-expression structure. Dense connections among hubs support cohesive module organization, while the network UMAP gives a global view of relationships among module-associated genes."
            ),
        ]
    )


def _bubble(title: str, body: str) -> str:
    return f'<div class="hdwgcna-bubble"><h3>{title}</h3>{body}</div>'


def _interpretation(text: str) -> str:
    return _bubble("Interpretation", text)


def _field_table(
    title: str,
    rows: list[tuple[str, Any]],
    *,
    first_column: str = "Field",
    second_column: str = "Value",
    escape: bool = True,
) -> str:
    rows = [(label, value) for label, value in rows if value is not None and value != "" and value != [] and not str(value).startswith("Not detected")]
    if not rows:
        return ""
    chunk = _r_variable_name(f"{title}_field_table")
    table_rows = [
        "data.table::data.table("
        f"{_r_variable_name(first_column)} = {_r_string(str(field_name))}, "
        f"{_r_variable_name(second_column)} = {_r_string(_format_value(value))}"
        ")"
        for field_name, value in rows
    ]
    return "\n".join(
        [
            f"#### {title}",
            "",
            f"```{{r {chunk}, echo=FALSE, message=FALSE, warning=FALSE}}",
            f"{chunk} <- data.table::rbindlist(list(",
            ",\n".join(table_rows),
            "), fill = TRUE)",
            f"preview_table({chunk}, page_length = 10, filter = 'top', escape = {_r_bool(escape)})",
            "```",
        ]
    )


def _key_value_datatable(title: str, chunk_suffix: str, values: Any) -> str:
    if not isinstance(values, dict) or not values:
        return ""
    rows = [
        f"data.table::data.table(name = {_r_string(str(key))}, count = {_r_string(str(value))})"
        for key, value in values.items()
    ]
    chunk = _r_variable_name(chunk_suffix)
    return "\n".join(
        [
            f"#### {title}",
            "",
            f"```{{r {chunk}, echo=FALSE, message=FALSE, warning=FALSE}}",
            f"{chunk} <- data.table::rbindlist(list(",
            ",\n".join(rows),
            "), fill = TRUE)",
            f"preview_table({chunk}, page_length = 10, filter = 'top')",
            "```",
        ]
    )


def _render_image_artifact(
    title: str, artifacts: list[dict[str, Any]], artifact_type: str
) -> str:
    artifact = _find_artifact(artifacts, {artifact_type}) or _find_artifact_by_name(
        artifacts,
        _IMAGE_ARTIFACT_FILENAMES.get(artifact_type, set()),
    )
    if artifact is None:
        return ""
    path = _artifact_link_path(artifact)
    legacy_title = _title_from_stem(Path(path).stem)
    description = _plot_description(artifact_type, artifact, path)
    return "\n".join(
        [
            f"#### {title}",
            f"<!-- ### {legacy_title} -->",
            "",
            _render_report_figure(path, title, description, _artifact_href(artifact)),
        ]
    )


def _render_report_figure(path: str, title: str, caption: str, href: str) -> str:
    filename = escape(Path(path).name)
    url = quote(path)
    return "\n".join(
        [
            f"<!-- [{filename}]({path}) -->",
            '<figure class="report-figure">',
            f'<a class="figure-download" href="#" data-source-path="{url}" download="{filename}">Download</a>',
            f'<a class="figure-lightbox" href="#" data-source-path="{url}" aria-label="Open enlarged figure"><img src="{url}" alt="{escape(title)}" /></a>',
            f'<div class="figure-caption">{caption}<br><code>{escape(path)}</code> · <a href="{href}">{filename}</a></div>',
            "</figure>",
        ]
    )


def _render_csv_artifact(
    title: str,
    artifacts: list[dict[str, Any]],
    artifact_types: set[str],
    *,
    preferred_names: set[str] | None = None,
) -> str:
    artifact = _find_artifact(
        artifacts, artifact_types, preferred_names=preferred_names
    )
    if artifact is None:
        return ""
    return _render_csv_datatable(_artifact_link_path(artifact), title=title, href=_artifact_href(artifact))


def _render_enrichr_gallery(artifacts: list[dict[str, Any]]) -> str:
    enrichment = [item for item in artifacts if item.get("section") == "enrichr_plots"]
    previews = []
    for artifact in enrichment:
        path = _artifact_link_path(artifact)
        if Path(path).suffix.lower() == ".png":
            title = _title_from_stem(Path(path).stem)
            module = Path(path).stem.removeprefix("module_")
            previews.append(f"##### {title}\n\n" + _render_report_figure(
                path, title, f"Enrichr result plot for module {module}.", _artifact_href(artifact)
            ))
    links = _render_file_links("Enrichment bar plots (PDF)", enrichment, {"enrichr_plot"}, suffix=".pdf")
    if previews:
        previews.insert(0, "#### Enrichment bar plots")
    return "\n\n".join(part for part in [*previews, links] if part)


def _render_file_links(
    title: str, artifacts: list[dict[str, Any]], types: set[str], *, suffix: str | None = None
) -> str:
    links = [
        f'- <a href="{_artifact_href(item)}">{escape(Path(item["path"]).name)}</a>'
        for item in artifacts
        if item.get("type") in types and (suffix is None or Path(item["path"]).suffix.lower() == suffix)
    ]
    return "\n".join([f"#### {title}", "", *links]) if links else ""


def _render_final_outputs(artifacts: list[dict[str, Any]]) -> str:
    rows = []
    for artifact_type, label in (
        ("seurat_hdwgcna_rds", "Final Seurat hdWGCNA RDS"),
        ("modules_csv", "Modules CSV"),
        ("hub_genes_csv", "Hub genes CSV"),
    ):
        artifact = _find_artifact(artifacts, {artifact_type})
        if artifact is not None:
            path = _artifact_link_path(artifact)
            rows.append((label, f'<a href="{_artifact_href(artifact)}">{escape(path)}</a>'))
    if not rows:
        return ""
    return _field_table(
        "Output files",
        rows,
        first_column="Artifact",
        second_column="Relative Path",
        escape=False,
    )


def _render_step_summaries(step_summaries: list[dict[str, Any]]) -> str:
    if not step_summaries:
        return "No hdWGCNA step result JSON files were discovered."
    rows = []
    for item in step_summaries:
        step = item.get("step", "unknown_step")
        summary = json.dumps(item.get("summary", {}), sort_keys=True)
        settings = json.dumps(item.get("settings", {}), sort_keys=True)
        rows.append(
            "data.table::data.table("
            f"step = {_r_string(str(step))}, "
            f"summary = {_r_string(summary)}, "
            f"settings = {_r_string(settings)}"
            ")"
        )
    return "\n".join(
        [
            "```{r workflow-step-summaries, echo=FALSE, message=FALSE, warning=FALSE}",
            "step_summary_table <- data.table::rbindlist(list(",
            ",\n".join(rows),
            "), fill = TRUE)",
            "preview_table(step_summary_table, page_length = 10, filter = 'top')",
            "```",
        ]
    )


def _render_csv_datatable(path: str, *, title: str, href: str) -> str:
    name = _r_variable_name(f"{Path(path).stem}_csv")
    chunk = _r_variable_name(f"{title}_{Path(path).stem}_table")
    return "\n".join(
        [
            f"#### {title}",
            "",
            f"[{Path(path).name}]({href})",
            "",
            f"```{{r {chunk}, echo=FALSE, message=FALSE, warning=FALSE}}",
            f"{name} <- data.table::fread({_r_single_string(path)})",
            f"preview_table({name}, page_length = 10, filter = 'top')",
            "```",
        ]
    )


def _render_package_versions() -> str:
    return "\n".join(
        [
            "## Report Rendering Environment {#package-versions}",
            "",
            _section_lede(
                "Section Overview",
                "Versions are recorded from the environment rendering this report.",
            ),
            "",
            "```{r package-versions, echo=FALSE, message=FALSE, warning=FALSE}",
            "package_version <- function(pkg) { if (requireNamespace(pkg, quietly = TRUE)) as.character(utils::packageVersion(pkg)) else 'Not installed' }",
            "version_packages <- c('hdWGCNA', 'WGCNA', 'Seurat', 'SeuratObject', 'UCell', 'dplyr', 'ggplot2', 'rmarkdown')",
            "package_versions <- data.table::data.table(package = c('R', version_packages), version = c(as.character(getRversion()), vapply(version_packages, package_version, character(1))))",
            "preview_table(package_versions, page_length = 10, filter = 'top')",
            "```",
        ]
    )


def _render_all_artifacts(artifacts: list[dict[str, Any]]) -> str:
    if not artifacts:
        return "## Artifacts {#artifacts-list}\n\nNo artifacts were discovered."
    rows = []
    for artifact in artifacts:
        path = _artifact_link_path(artifact)
        rows.append(
            "data.table::data.table("
            f"step = {_r_string(str(artifact.get('step', '')))}, "
            f"artifact_type = {_r_string(str(artifact.get('type', 'artifact')))}, "
            f"relative_path = {_r_string(path)}, "
            f"display_action = {_r_string(_display_action(artifact))}"
            ")"
        )
    return "\n".join(
        [
            "## Artifacts {#artifacts-list}",
            "",
            "Artifacts are reported with paths relative to the hdWGCNA output directory.",
            "",
            "```{r artifacts-list, echo=FALSE, message=FALSE, warning=FALSE}",
            "artifact_table <- data.table::rbindlist(list(",
            ",\n".join(rows),
            "), fill = TRUE)",
            "preview_table(artifact_table, page_length = 25, filter = 'top')",
            "```",
        ]
    )


def _report_context(step_summaries: list[dict[str, Any]], *steps: str) -> dict[str, Any]:
    context = dict.fromkeys(_CONTEXT_KEYS)
    for step in steps:
        for item in step_summaries:
            if item.get("step") != step:
                continue
            summary = item.get("summary", {})
            settings = item.get("settings", {})
            for key, value in {**settings, **summary}.items():
                if key in context and value is not None and value != "":
                    context[key] = value
            if step == "enrichment_analysis":
                context["enrichr_dbs"] = summary.get("databases") or context["enrichr_dbs"]
            if step == "compute_module_scores":
                context["module_score_method"] = summary.get("method") or context["module_score_method"]
                context["module_score_n_genes"] = summary.get("n_genes") or context["module_score_n_genes"]
    return context


_CONTEXT_KEYS = {
    "input_rds_path",
    "group_name",
    "annotation_column",
    "condition_column",
    "sample_column",
    "group_by",
    "wgcna_name",
    "metacell_k",
    "max_shared",
    "min_cells",
    "target_metacells",
    "reduction",
    "gene_select",
    "fraction",
    "network_type",
    "tom_type",
    "cor_type",
    "soft_power",
    "r2_threshold",
    "min_module_size",
    "merge_cut_height",
    "selected_soft_power",
    "selected_r2",
    "selected_mean_connectivity",
    "module_score_method",
    "module_score_n_genes",
    "umap_reduction",
    "enrichr_dbs",
    "enrichr_max_genes",
    "enrichr_n_terms",
    "ident_group",
    "used_power_r2",
    "used_power_mean_connectivity",
    "n_network_genes",
    "analysis_scope",
    "n_enrichment_rows",
    "n_hubs",
    "n_other",
    "edge_prop",
    "module_umap_edge_prop",
    "module_umap_label_hubs",
}


def _executive_summary_values(
    step_summaries: list[dict[str, Any]], artifacts: list[dict[str, Any]]
) -> dict[str, str]:
    return {
        "analyzed_cell_type": _first_summary_value(
            step_summaries, ["group_name", "cell_type", "cell_group"]
        ),
        "modules_detected": _modules_detected(step_summaries, artifacts),
        "metacells_created": _first_summary_value(
            step_summaries,
            [
                "n_metacells_created",
                "n_metacells",
                "metacells_created",
                "metacell_count",
            ],
        ),
        "chosen_soft_power": _format_value(
            _report_context(step_summaries, "construct_network")["soft_power"]
            or _first_summary_value(step_summaries, ["selected_soft_power", "soft_power", "chosen_power"])
        ),
        "evidence_generated": _evidence_summary(artifacts),
    }


def _modules_detected(
    step_summaries: list[dict[str, Any]], artifacts: list[dict[str, Any]]
) -> str:
    direct = _first_summary_value(step_summaries, ["n_modules", "modules_detected"])
    if direct != "Not detected in generated summaries":
        return direct
    modules_artifact = _find_artifact(
        artifacts,
        {"modules_csv", "table_csv"},
        preferred_names={"monocyte_modules.csv", "modules.csv"},
    )
    if modules_artifact is None:
        return direct
    path = Path(str(modules_artifact.get("path", "")))
    if not path.exists():
        return direct
    try:
        with path.open(newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            modules = {
                (
                    row.get("module") or row.get("Module") or row.get("color") or ""
                ).strip()
                for row in reader
            }
        modules = {
            module
            for module in modules
            if module and module.lower() not in {"grey", "gray"}
        }
        if modules:
            return str(len(modules))
    except (OSError, csv.Error, UnicodeDecodeError):
        return direct
    return direct


def _first_summary_value(step_summaries: list[dict[str, Any]], keys: list[str]) -> str:
    for item in step_summaries:
        summary = item.get("summary") or {}
        if not isinstance(summary, dict):
            continue
        for key in keys:
            if key in summary and summary[key] is not None and summary[key] != "":
                return _format_value(summary[key])
    return "Not detected in generated summaries"


def _summary_for(step_summaries: list[dict[str, Any]], step: str) -> dict[str, Any]:
    for item in step_summaries:
        if item.get("step") == step and isinstance(item.get("summary"), dict):
            return item["summary"]
    return {}


def _value(summary: dict[str, Any], key: str, default: Any = "Not detected") -> str:
    value = summary.get(key, default)
    return _format_value(value)


def _format_value(value: Any) -> str:
    if value is None or value == "":
        return "Not detected"
    if isinstance(value, list):
        return ", ".join(_format_value(item) for item in value)
    if isinstance(value, dict):
        return ", ".join(f"{key}: {_format_value(val)}" for key, val in value.items())
    return str(value)


def _evidence_summary(artifacts: list[dict[str, Any]]) -> str:
    counts = {
        "PNG plots": sum(Path(item["path"]).suffix.lower() == ".png" for item in artifacts),
        "PDF plots": sum(Path(item["path"]).suffix.lower() == ".pdf" for item in artifacts),
        "CSV tables": sum(Path(item["path"]).suffix.lower() == ".csv" for item in artifacts),
        "state files": sum(item.get("type") in {"state_rds", "hdwgcna_state_rds"} for item in artifacts),
        "result JSONs": sum(item.get("type") == "result_json" for item in artifacts),
    }
    return "<br>".join(_plural_count(count, label) for label, count in counts.items() if count) or "See artifacts"



def _plural_count(count: int, plural_label: str) -> str:
    if count == 1:
        singular = {
            "PNG plots": "PNG plot",
            "PDF plots": "PDF plot",
            "CSV tables": "CSV table",
            "state files": "state file",
            "result JSONs": "result JSON",
        }[plural_label]
        return f"{count} {singular}"
    return f"{count} {plural_label}"


_IMAGE_ARTIFACT_FILENAMES = {
    "soft_power_png": {"soft_power.png"},
    "dendrogram_png": {"dendrogram.png"},
    "kme_distributions_png": {"kme_distributions.png"},
    "module_eigengene_umap_png": {"module_eigengene_umap.png"},
    "module_correlogram_png": {"module_correlogram.png"},
    "module_scores_umap_png": {"module_scores_umap.png"},
    "metacell_distribution_png": {"metacell_distribution.png"},
    "metacell_counts_png": {"metacell_counts.png"},
    "hub_gene_network_png": {"hub_gene_network.png"},
    "gene_network_umap_png": {"gene_network_umap.png"},
}


def _find_artifact(
    artifacts: list[dict[str, Any]],
    artifact_types: set[str],
    *,
    preferred_names: set[str] | None = None,
) -> dict[str, Any] | None:
    candidates = [item for item in artifacts if item.get("type") in artifact_types]
    if preferred_names:
        for item in candidates:
            if Path(str(item.get("path", ""))).name in preferred_names:
                return item
    return next((item for item in candidates if item.get("type") != "table_csv"), None)


def _find_artifact_by_name(
    artifacts: list[dict[str, Any]], names: set[str]
) -> dict[str, Any] | None:
    if not names:
        return None
    for artifact in artifacts:
        if Path(str(artifact.get("path", ""))).name in names:
            return artifact
    return None


def _plot_description(artifact_type: str, artifact: dict[str, Any], path: str) -> str:
    if artifact_type == "soft_power_png" or Path(path).name == "soft_power.png":
        return "Scale-free topology and mean connectivity diagnostics for tested WGCNA soft powers."
    if artifact_type == "kme_distributions_png":
        return "Module connectivity score visualization for hub-gene prioritization."
    if artifact_type == "module_correlogram_png":
        return "Module relationship and correlation visualization."
    if artifact.get("section") == "enrichr_plots" or artifact_type == "enrichr_plot":
        module_name = Path(path).stem.removeprefix("module_").replace("_", " ")
        return f"Enrichr result plot for module {module_name}."
    if "umap" in Path(path).stem.lower():
        return (
            "UMAP visualization of hdWGCNA module activity or gene-network structure."
        )
    return "hdWGCNA output plot generated during the workflow."


def _artifact_link_path(artifact: dict[str, Any]) -> str:
    if artifact.get("relative_path"):
        return str(artifact["relative_path"])
    path = artifact.get("path", "")
    if not path:
        return ""
    section = artifact.get("section")
    if section:
        return str(Path(section) / Path(path).name)
    return Path(path).name


def _artifact_href(artifact: dict[str, Any]) -> str:
    return str(artifact.get("report_href") or quote(_artifact_link_path(artifact)))


def _display_action(artifact: dict[str, Any]) -> str:
    artifact_type = str(artifact.get("type", ""))
    if Path(str(artifact.get("path", ""))).suffix.lower() == ".png":
        return "Embed image"
    if artifact_type.endswith("csv") or artifact_type == "table_csv":
        return "Interactive table"
    if artifact_type in {"state_rds", "hdwgcna_state_rds", "seurat_hdwgcna_rds"}:
        return "Link/download"
    if artifact_type == "result_json":
        return "Link/download"
    return "Link/download"


def _title_from_stem(stem: str) -> str:
    return stem.replace("_", " ").replace("-", " ").title()


def _r_variable_name(value: str) -> str:
    return (
        "".join(character if character.isalnum() else "_" for character in value).strip(
            "_"
        )
        or "table"
    )


def _r_string(value: str) -> str:
    return json.dumps(value)


def _r_single_string(value: str) -> str:
    return "'" + value.replace("\\", "\\\\").replace("'", "\\'") + "'"


def _r_bool(value: bool) -> str:
    return "TRUE" if value else "FALSE"


def _read_saved_json(path: Path) -> dict[str, Any]:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return data if isinstance(data, dict) else {}


def _completed_results(output_dir: Path) -> list[tuple[str, Path, dict[str, Any]]]:
    records = []
    for step in HDWGCNA_STEPS:
        path = output_dir / "results" / f"{step}_result.json"
        payload = _read_saved_json(path)
        if payload and payload.get("step", step) == step and payload.get("status", "completed") == "completed":
            records.append((step, path, payload))
    return records


def _selected_module_network(output_dir: Path) -> dict[str, Any]:
    try:
        selection = saved_selection(output_dir)
        if not selection.get("selected_module"):
            return {}
        options = {key: selection[key] for key in ("selected_module", "n_inner", "n_outer") if key in selection}
        record = network_result(ModuleRequest(output_dir=str(output_dir), include_image=False, **options))
    except (ValueError, OSError, AttributeError, csv.Error, KeyError):
        return {}
    return record if record.get("status") == "completed" else {}


def _load_step_summaries(
    output_dir: Path,
    records: list[tuple[str, Path, dict[str, Any]]],
    selection: dict[str, Any],
) -> list[dict[str, Any]]:
    summaries = []
    inspection_path = output_dir / "dataset_inspection" / "dataset_exploration.json"
    inspection = _read_saved_json(inspection_path)
    if inspection:
        dimensions = inspection.get("dimensions")
        if not isinstance(dimensions, dict):
            dimensions = {}
        metrics = {
            "cells": dimensions.get("cells"),
            "features": dimensions.get("features"),
            **{key: inspection.get(key) for key in ("assays", "reductions", "metadata_colnames")},
        }
        summaries.append({
            "step": "inspect_seurat_metadata",
            "summary": {key: value for key, value in metrics.items() if value is not None},
            "result_json_path": str(inspection_path),
        })
    for step, path, payload in records:
        summary = payload.get("summary")
        script = output_dir / "scripts" / f"{step}.R"
        settings = {}
        if script.is_file() and script.stat().st_mtime_ns <= path.stat().st_mtime_ns:
            settings = read_script_settings(script, _CONTEXT_KEYS)
        summaries.append({
            "step": step,
            "summary": summary if isinstance(summary, dict) else {},
            "settings": settings,
            "result_json_path": str(path),
        })
    if selection:
        params = selection["parameters"]
        summaries.append({
            "step": "selected_module_network",
            "summary": {key: params[key] for key in ("module", "n_inner", "n_outer")},
            "result_json_path": selection["record_path"],
        })
    return summaries


def _discover_artifacts(
    output_dir: Path,
    records: list[tuple[str, Path, dict[str, Any]]],
    selection: dict[str, Any],
) -> list[dict[str, Any]]:
    artifacts: dict[Path, dict[str, Any]] = {}

    def add(path: Path, artifact_type: str | None = None, step: str = "") -> None:
        if not path.is_absolute():
            path = output_dir / path
        path = path.resolve()
        if not path.is_relative_to(output_dir) or not path.is_file():
            return
        relative = path.relative_to(output_dir)
        section = relative.parts[0] if len(relative.parts) > 1 else None
        inferred = _artifact_type_for_path(path, section)
        if path.name.lower() in {"dme_volcano.png", "dme_volcano_tool_original.png", "dmes.csv", "monocyte_dmes.csv"} or (artifact_type or "").startswith("dme_"):
            return
        artifacts.setdefault(path, {
            "path": str(path),
            "type": inferred if inferred not in {"plot_png", "table_csv", "artifact"} else artifact_type or inferred,
            "section": section,
            "relative_path": relative.as_posix(),
            "step": step,
        })

    for step, result_path, payload in records:
        add(result_path, "result_json", step)
        for artifact in payload.get("artifacts", []) or []:
            if isinstance(artifact, dict) and isinstance(artifact.get("path"), str):
                add(Path(artifact["path"]), artifact.get("type"), step)
    inspection_path = output_dir / "dataset_inspection" / "dataset_exploration.json"
    if _read_saved_json(inspection_path):
        add(inspection_path, "result_json", "inspect_seurat_metadata")
    if selection:
        for field, kind in (
            ("record_path", "result_json"),
            ("png_path", "selected_module_network_png"),
            ("pdf_path", "selected_module_network_pdf"),
        ):
            add(Path(selection[field]), kind, "selected_module_network")

    for section, pattern in (
        ("plots", "*.png"),
        ("enrichr_plots", "*.png"),
        ("enrichr_plots", "*.pdf"),
        ("tables", "*.csv"),
        ("state", "*.rds"),
    ):
        for path in sorted((output_dir / section).glob(pattern)):
            add(path)
    add(output_dir / "analyzed_hdwgcna_seurat.rds")
    return list(artifacts.values())


def _artifact_type_for_path(path: Path, section: str | None) -> str:
    name = path.name
    stem = path.stem
    if section == "plots":
        return {
            "soft_power.png": "soft_power_png",
            "dendrogram.png": "dendrogram_png",
            "kme_distributions.png": "kme_distributions_png",
            "module_eigengene_umap.png": "module_eigengene_umap_png",
            "module_correlogram.png": "module_correlogram_png",
            "module_scores_umap.png": "module_scores_umap_png",
            "metacell_distribution.png": "metacell_distribution_png",
            "metacell_counts.png": "metacell_counts_png",
            "hub_gene_network.png": "hub_gene_network_png",
            "gene_network_umap.png": "gene_network_umap_png",
        }.get(name, "plot_png")
    if section == "enrichr_plots":
        return "enrichr_plot"
    if section == "tables":
        return {
            "monocyte_modules.csv": "modules_csv",
            "modules.csv": "modules_csv",
            "monocyte_hub_genes.csv": "hub_genes_csv",
            "hub_genes.csv": "hub_genes_csv",
            "monocyte_enrichment.csv": "enrichment_csv",
            "enrichment.csv": "enrichment_csv",
            "metacell_counts.csv": "metacell_counts_csv",
            "soft_power_table.csv": "soft_power_table_csv",
        }.get(name, "table_csv")
    if section == "state":
        return "hdwgcna_state_rds"
    if name == "analyzed_hdwgcna_seurat.rds" or stem == "analyzed_hdwgcna_seurat":
        return "seurat_hdwgcna_rds"
    if name.endswith("_result.json"):
        return "result_json"
    return "artifact"


def _run_process(command: Sequence[str], cwd: Path) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        list(command), cwd=cwd, check=True, text=True, capture_output=True
    )
