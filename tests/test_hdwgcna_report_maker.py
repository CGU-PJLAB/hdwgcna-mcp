import json
from pathlib import Path

from hdwgcna_mcp_app.runners.hdwgcna_report_maker import (
    HDWGCNAReportRequest,
    HDWGCNAReportRunner,
    render_hdwgcna_report_rmd,
    render_hdwgcna_report_script,
)


def test_render_hdwgcna_report_rmd_links_png_plots_and_tables(tmp_path: Path):
    artifacts = [
        {
            "path": str(tmp_path / "plots" / "soft_power.png"),
            "type": "plot_png",
            "section": "plots",
        },
        {
            "path": str(tmp_path / "enrichr_plots" / "module_blue.png"),
            "type": "plot_png",
            "section": "enrichr_plots",
        },
        {
            "path": str(tmp_path / "plots" / "dendrogram.png"),
            "type": "plot_png",
            "section": "plots",
        },
        {
            "path": str(tmp_path / "tables" / "modules.csv"),
            "type": "modules_csv",
            "section": "tables",
        },
        {
            "path": str(tmp_path / "tables" / "hub_genes.csv"),
            "type": "hub_genes_csv",
            "section": "tables",
        },
        {
            "path": str(tmp_path / "state" / "04_network.rds"),
            "type": "state_rds",
            "section": "state",
        },
        {
            "path": str(tmp_path / "results" / "select_soft_power_result.json"),
            "type": "result_json",
            "section": "results",
        },
    ]
    step_summaries = [
        {"step": "prepare_data", "summary": {"group_name": "Monocytes"}},
        {"step": "setup_metacells", "summary": {"n_metacells": 248}},
        {"step": "select_soft_power", "summary": {"selected_soft_power": 7}},
        {
            "step": "construct_network",
            "settings": {"min_module_size": 50},
            "summary": {"n_modules": 12, "soft_power": 9},
        },
    ]

    rmd = render_hdwgcna_report_rmd(
        title="hdWGCNA Report",
        narration_markdown="The network contains 12 detected modules.",
        step_summaries=step_summaries,
        artifacts=artifacts,
    )

    assert "# hdWGCNA Report" in rmd
    assert "The network contains 12 detected modules." in rmd
    assert "## Executive Summary" in rmd
    assert "Primary Interpretation" in rmd
    assert "Differential Module Eigengene Analysis" not in rmd
    assert "Analyzed Cell Type" in rmd
    assert "Monocytes" in rmd
    assert "Modules Detected" in rmd
    assert "12" in rmd
    assert "Metacells Created" in rmd
    assert "248" in rmd
    assert "Chosen Soft Power" in rmd
    assert '<h3>Chosen Soft Power</h3>\n<div class="hdwgcna-value">9</div>' in rmd
    assert 'Field = "Recommended power", Value = "7"' in rmd
    assert 'Field = "Power used", Value = "9"' in rmd
    assert 'Field = "Minimum module size", Value = "50"' in rmd
    assert "Evidence Generated" in rmd
    assert "3 PNG plots" in rmd
    assert "2 CSV tables" in rmd
    assert "1 state file" in rmd
    assert "1 result JSON" in rmd
    assert "Review Priorities" not in rmd
    assert "Review differential module eigengene results." not in rmd
    assert "Review enrichment terms for biological coherence." not in rmd
    assert "Validate top hub genes by module." not in rmd
    assert "## Agent Narration" not in rmd
    assert "select_soft_power" in rmd
    assert "selected_soft_power" in rmd
    assert "preview_table(step_summary_table, page_length = 10, filter = 'top')" in rmd
    assert "data.table::rbindlist" in rmd
    assert "fmt_sci <- function" in rmd
    assert "abs_x < 1e-3 | abs_x > 1e3" in rmd
    assert "DT::datatable(shown" in rmd
    assert "soft_power.png" in rmd
    assert "module_blue.png" in rmd
    assert "modules.csv" in rmd
    assert "04_network.rds" in rmd
    assert "(plots/soft_power.png)" in rmd
    assert "(enrichr_plots/module_blue.png)" in rmd
    assert "(tables/modules.csv)" in rmd
    assert "### Soft-Thresholding Power Selection" in rmd
    assert "Scale-free topology and mean connectivity diagnostics" in rmd
    assert "### Module Blue" in rmd
    assert "Enrichr result plot for module blue" in rmd
    assert "data.table::fread('tables/modules.csv')" in rmd
    assert "preview_table(modules_csv, page_length = 10, filter = 'top')" in rmd
    assert "## Report Rendering Environment" in rmd
    assert "Versions are recorded from the environment rendering this report." in rmd
    assert "package_version <- function(pkg)" in rmd
    assert (
        "version_packages <- c('hdWGCNA', 'WGCNA', 'Seurat', 'SeuratObject', 'UCell', 'dplyr', 'ggplot2', 'rmarkdown')"
        in rmd
    )
    assert "preview_table(package_versions, page_length = 10, filter = 'top')" in rmd
    assert "## Artifacts" in rmd
    assert "Defaults and Parameter Appendix" not in rmd
    assert str(tmp_path) not in rmd
    assert "![](" not in rmd


def test_render_hdwgcna_report_script_writes_rmd_and_renders_html(tmp_path: Path):
    report_rmd_path = tmp_path / "hdwgcna_report.Rmd"
    report_html_path = tmp_path / "hdwgcna_report.html"

    script = render_hdwgcna_report_script(
        report_rmd_path=report_rmd_path,
        report_html_path=report_html_path,
        report_rmd="---\ntitle: hdWGCNA Report\n---\n",
    )

    assert "library(rmarkdown)" in script
    assert "library(DT)" in script
    assert "write_report_rmd <- function(path)" not in script
    assert "R Markdown source does not exist" in script
    assert "rmarkdown::render" in script
    assert str(report_rmd_path) in script
    assert str(report_html_path) in script


def test_hdwgcna_report_runner_discovers_outputs_and_runs_script(tmp_path: Path):
    output_dir = tmp_path / "hdwgcna"
    (output_dir / "results").mkdir(parents=True)
    (output_dir / "plots").mkdir()
    (output_dir / "enrichr_plots").mkdir()
    (output_dir / "tables").mkdir()
    (output_dir / "state").mkdir()
    (output_dir / "scripts").mkdir()
    (output_dir / "scripts" / "select_soft_power.R").write_text("r2_threshold <- 0.87\n")
    (output_dir / "results" / "select_soft_power_result.json").write_text(
        json.dumps(
            {"step": "select_soft_power", "summary": {"selected_soft_power": 7}}
        ),
        encoding="utf-8",
    )
    (output_dir / "plots" / "soft_power.png").write_bytes(b"png")
    (output_dir / "enrichr_plots" / "blue.pdf").write_bytes(b"pdf")
    (output_dir / "tables" / "DMEs.csv").write_text("module,p\nblue,0.1\n")
    (output_dir / "results" / "differential_module_eigengenes_result.json").write_text(
        json.dumps({"step": "differential_module_eigengenes", "summary": {"n_dme_rows": 1}})
    )
    (output_dir / "enrichr_plots" / "module_blue.png").write_bytes(b"png")
    (output_dir / "tables" / "modules.csv").write_text(
        "module,gene\nblue,LYZ\n", encoding="utf-8"
    )
    (output_dir / "state" / "04_network.rds").write_bytes(b"rds")
    (output_dir / "analyzed_hdwgcna_seurat.rds").write_bytes(b"rds")
    commands = []

    def fake_run(command, cwd):
        commands.append((command, cwd))
        assert command == ["Rscript", str(output_dir / "hdwgcna_report.R")]
        (output_dir / "hdwgcna_report.html").write_text(
            "<html>report</html>", encoding="utf-8"
        )

    runner = HDWGCNAReportRunner(process_runner=fake_run)
    result = runner.run(
        HDWGCNAReportRequest(
            hdwgcna_output_dir=output_dir,
        )
    )

    assert result.report_html_path == output_dir / "hdwgcna_report.html"
    assert result.report_rmd_path == output_dir / "hdwgcna_report.Rmd"
    assert result.command == ["Rscript", str(output_dir / "hdwgcna_report.R")]
    assert commands[0][1] == output_dir
    assert (output_dir / "hdwgcna_report.R").exists()
    rmd = result.report_rmd_path.read_text(encoding="utf-8")
    assert "soft_power.png" in rmd
    assert 'Field = "R2 threshold", Value = "0.87"' in rmd
    assert '<a href="enrichr_plots/blue.pdf">blue.pdf</a>' in rmd
    assert '<img src="enrichr_plots/blue.pdf"' not in rmd
    assert "Primary Interpretation" not in rmd
    assert "Co-Expression Network Construction" not in rmd
    assert "Minimum module size" not in rmd
    assert "DMEs.csv" not in rmd
    assert "differential_module_eigengenes" not in rmd
    assert any(
        artifact["path"].endswith("soft_power.png") for artifact in result.artifacts
    )
    assert any(
        artifact["path"].endswith("analyzed_hdwgcna_seurat.rds")
        for artifact in result.artifacts
    )
    assert any(
        summary["step"] == "select_soft_power" for summary in result.step_summaries
    )
