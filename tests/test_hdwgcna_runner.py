import json
import subprocess
from pathlib import Path

import pytest

from hdwgcna_mcp_app.runners.hdwgcna import (
    HDWGCNA_STEPS,
    HDWGCNAStepRequest,
    HDWGCNARunner,
    render_hdwgcna_script,
)


def test_hdwgcna_steps_match_resource_cell_blocks():
    assert HDWGCNA_STEPS == [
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


def test_render_prepare_data_script_reads_input_and_writes_state(tmp_path: Path):
    request = HDWGCNAStepRequest(
        output_dir=tmp_path / "out",
        input_rds_path=tmp_path / "input.rds",
        group_name="Classical Mono",
    )

    script = render_hdwgcna_script("prepare_data", request, tmp_path / "result.json")

    assert "readRDS" in script
    assert "integrated_annotated_seurat.rds" not in script
    assert str(tmp_path / "input.rds") in script
    assert "colnames(seurat_obj@meta.data)" in script
    assert "02_prepare_data.rds" in script
    assert "write_json" in script


def test_runner_uses_fake_process_and_loads_result_json(tmp_path: Path):
    input_path = tmp_path / "input.rds"
    input_path.write_bytes(b"placeholder")

    def fake_run(command, cwd):
        result_path = tmp_path / "out" / "results" / "prepare_data_result.json"
        result_path.parent.mkdir(parents=True, exist_ok=True)
        result_path.write_text(
            json.dumps(
                {
                    "step": "prepare_data",
                    "state_rds_path": str(tmp_path / "out" / "state" / "02_prepare_data.rds"),
                    "artifacts": [],
                }
            ),
            encoding="utf-8",
        )

    runner = HDWGCNARunner(process_runner=fake_run)
    result = runner.run_step(
        "prepare_data",
        HDWGCNAStepRequest(
            output_dir=tmp_path / "out",
            input_rds_path=input_path,
            group_name="Classical Mono",
        ),
    )

    assert result.step == "prepare_data"
    assert result.command[0] == "Rscript"
    assert result.state_rds_path == tmp_path / "out" / "state" / "02_prepare_data.rds"


def test_render_setup_metacells_script_translates_cell_block(tmp_path: Path):
    request = HDWGCNAStepRequest(
        output_dir=tmp_path / "out",
        state_rds_path=tmp_path / "state.rds",
        group_name="Classical Mono",
        min_cells=35,
        target_metacells=250,
        ident_group="orig.ident",
    )
    script = render_hdwgcna_script("setup_metacells", request, tmp_path / "result.json")

    assert "SetupForWGCNA" in script
    assert "MetacellsByGroups" in script
    assert "cells.use = cells_use" in script
    assert "as.character(seurat_obj@meta.data[[annotation_column]]) == group_name" in script
    assert 'group_by <- c("final_annotation", "orig.ident", "condition")' in script
    assert 'ident_group <- "orig.ident"' in script
    assert "ident.group = ident_group" in script
    assert "min_cells <- 35" in script
    assert "target_metacells <- 250" in script
    assert "min_cells = min_cells" in script
    assert "target_metacells = target_metacells" in script
    assert "NormalizeMetacells" in script
    assert "saveRDS" in script
    assert "02_prepare_data.rds" in script
    assert "n_cells_read <- ncol(seurat_obj)" in script
    assert "n_metacells_created <- ncol(metacell_obj)" in script
    assert "n_input_cells = n_cells_read" in script
    assert "n_cells_read = n_cells_read" in script
    assert "n_metacells = n_metacells_created" in script
    assert "n_metacells_created = n_metacells_created" in script
    assert "metacell_distribution.png" in script
    assert "RunUMAP(plot_obj" in script


def test_soft_power_uses_cell_annotation_for_set_dat_expr(tmp_path: Path):
    request = HDWGCNAStepRequest(output_dir=tmp_path, group_name="Neuron", annotation_column="cell_type")
    script = render_hdwgcna_script("test_soft_powers", request, tmp_path / "result.json")
    assert "SetDatExpr(seurat_obj, group_name = group_name, group.by = annotation_column" in script


def test_render_enrichment_script_exports_table_and_plots(tmp_path: Path):
    request = HDWGCNAStepRequest(
        output_dir=tmp_path / "out",
        state_rds_path=tmp_path / "state.rds",
        group_name="Classical Mono",
    )
    script = render_hdwgcna_script("enrichment_analysis", request, tmp_path / "result.json")

    assert "RunEnrichr" in script
    assert "GetEnrichrTable" in script
    assert "EnrichrBarPlot" in script
    assert "enrichment.csv" in script
    assert "analyzed_hdwgcna_seurat.rds" in script


def test_render_plot_steps_generate_png_at_300_dpi(tmp_path: Path):
    request = HDWGCNAStepRequest(
        output_dir=tmp_path / "out",
        state_rds_path=tmp_path / "state.rds",
        group_name="Classical Mono",
    )

    soft_power_script = render_hdwgcna_script("test_soft_powers", request, tmp_path / "soft_power_result.json")
    network_script = render_hdwgcna_script("construct_network", request, tmp_path / "network_result.json")

    assert 'soft_power_path <- file.path(plots_dir, "soft_power.png")' in soft_power_script
    assert "ggsave(soft_power_path, plot = p_softpower, width = 10, height = 5, dpi = 300)" in soft_power_script
    assert 'dendrogram_path <- file.path(plots_dir, "dendrogram.png")' in network_script
    assert "png(dendrogram_path, width = 3000, height = 1500, res = 300)" in network_script


def test_render_select_soft_power_script_uses_power_table_threshold(tmp_path: Path):
    request = HDWGCNAStepRequest(
        output_dir=tmp_path / "out",
        state_rds_path=tmp_path / "state.rds",
        group_name="Classical Mono",
        r2_threshold=0.85,
    )

    script = render_hdwgcna_script("select_soft_power", request, tmp_path / "result.json")

    assert "select_soft_power <- function" in script
    assert "GetPowerTable" in script
    assert "r2_threshold <- 0.85" in script
    assert "selected_soft_power" in script
    assert "selected_mean_connectivity" in script
    assert "arrange(Power)" in script


def test_construct_network_uses_selected_correlation_type(tmp_path: Path):
    request = HDWGCNAStepRequest(
        output_dir=tmp_path / "out",
        state_rds_path=tmp_path / "state.rds",
        group_name="Classical Mono",
        cor_type="bicor",
    )
    script = render_hdwgcna_script("construct_network", request, tmp_path / "result.json")
    assert 'cor_type <- "bicor"' in script
    assert "corType = cor_type" in script
    assert 'tom_outdir = file.path(output_dir, "TOM")' in script
    assert 'tom_name = "network"' in script
    assert 'add_artifact(tom_file, "tom_rda")' in script
    assert "overwrite_tom = TRUE" in script
    assert "setDatExpr = FALSE" not in script


def test_runner_preserves_r_error_for_network_step(tmp_path: Path):
    def fail_run(command, cwd):
        raise subprocess.CalledProcessError(1, command, stderr="TOM already exists")

    (tmp_path / "state.rds").write_bytes(b"placeholder")
    runner = HDWGCNARunner(process_runner=fail_run)
    request = HDWGCNAStepRequest(
        output_dir=tmp_path / "out",
        state_rds_path=tmp_path / "state.rds",
        group_name="Neuron",
        soft_power=7,
    )

    with pytest.raises(RuntimeError, match="TOM already exists"):
        runner.run_step("construct_network", request)
    assert "TOM already exists" in (tmp_path / "out" / "results" / "construct_network.log").read_text()


def test_save_results_script_writes_final_analyzed_seurat_rds(tmp_path: Path):
    request = HDWGCNAStepRequest(
        output_dir=tmp_path / "out",
        state_rds_path=tmp_path / "state.rds",
        group_name="Classical Mono",
    )

    script = render_hdwgcna_script("save_results", request, tmp_path / "result.json")

    assert 'final_rds_path <- file.path(output_dir, "analyzed_hdwgcna_seurat.rds")' in script
    assert "seurat_hdwgcna.rds" not in script
    assert "atomic_save_rds(seurat_obj, final_rds_path)" in script


@pytest.mark.parametrize("step,filename", [
    ("export_modules", "modules.csv"),
    ("export_hub_genes", "hub_genes.csv"),
    ("enrichment_analysis", "enrichment.csv"),
    ("save_results", "modules.csv"),
])
def test_output_names_do_not_assume_cell_type(tmp_path, step, filename):
    request = HDWGCNAStepRequest(
        output_dir=tmp_path / "out", state_rds_path=tmp_path / "state.rds",
        group_name="T cells",
    )
    assert request.wgcna_name == "WGCNA"
    script = render_hdwgcna_script(step, request, tmp_path / "result.json")
    assert filename in script
    assert "monocyte_" not in script
    assert "Mono_WGCNA" not in script


def test_metacell_bar_plot_counts_the_selected_identity_metadata(tmp_path):
    request = HDWGCNAStepRequest(output_dir=tmp_path, state_rds_path=tmp_path / 'state.rds', group_name='Neurons', ident_group='annotation')
    script = render_hdwgcna_script('setup_metacells', request, tmp_path / 'result.json')
    assert 'metacell_metadata[[ident_group]]' in script
    assert 'table(count_labels)' in script
    assert 'metacell_counts.png' in script
    assert 'metacell_counts.csv' in script
    assert 'metacell_counts_png' in script
    assert 'metacells_by_group' in script
    assert 'geom_text(aes(label = metacells)' in script


def test_network_summaries_include_tested_and_actual_used_power(tmp_path):
    request = HDWGCNAStepRequest(output_dir=tmp_path, state_rds_path=tmp_path / 'state.rds', group_name='Neurons')
    tested = render_hdwgcna_script('test_soft_powers', request, tmp_path / 'test.json')
    assert 'soft_power_table.csv' in tested
    assert 'tested_powers = power_table$Power' in tested
    built = render_hdwgcna_script('construct_network', request, tmp_path / 'network.json')
    assert 'network_power_table$Power == soft_power' in built
    assert 'used_power_r2' in built
    assert 'n_modules = length(setdiff' in built


def test_steps_share_one_object_per_page(tmp_path):
    from hdwgcna_mcp_app.app import _APP_STAGE_STEPS
    from hdwgcna_mcp_app.runners.hdwgcna import STEP_STATE_FILENAMES
    expected = {'prepare': '02_prepare_data.rds', 'test_power': '03_network.rds',
                'build_network': '03_network.rds', 'modules': '04_module_analysis.rds',
                'downstream': 'analyzed_hdwgcna_seurat.rds'}
    for stage, steps in _APP_STAGE_STEPS.items():
        names = {STEP_STATE_FILENAMES[step] for step in steps if STEP_STATE_FILENAMES[step]}
        assert names == {expected[stage]}
    request = HDWGCNAStepRequest(output_dir=tmp_path, state_rds_path=tmp_path / 'state.rds', group_name='Neurons')
    script = render_hdwgcna_script('plot_gene_network_umap', request, tmp_path / 'result.json')
    assert 'state_rds_path <- file.path(state_dir, "04_module_analysis.rds")' in script
    assert '08_gene_network_umap.rds' not in script


def test_atomic_page_writer_keeps_one_file_and_preserves_previous_on_failure(tmp_path):
    import shutil
    from hdwgcna_mcp_app.runners.hdwgcna import ATOMIC_SAVE_RDS_R, STEP_STATE_FILENAMES
    rscript = shutil.which('Rscript')
    if not rscript:
        pytest.skip('Rscript is required for actual checkpoint roundtrip')
    output = tmp_path / 'out'
    output.mkdir()
    (output / 'state').mkdir()
    writes = []
    for step, filename in STEP_STATE_FILENAMES.items():
        if filename:
            directory = output if filename == 'analyzed_hdwgcna_seurat.rds' else output / 'state'
            writes.append(f'atomic_save_rds(list(step={json.dumps(step)}), {json.dumps(str(directory / filename))})')
    script = ATOMIC_SAVE_RDS_R + '\n' + '\n'.join(writes) + '\n' + f'''
path <- {json.dumps(str(output / 'state' / '02_prepare_data.rds'))}
stopifnot(readRDS(path)$step == "setup_metacells")
tryCatch(atomic_save_rds(stop("simulated save failure"), path), error=function(e) NULL)
stopifnot(readRDS(path)$step == "setup_metacells")
stopifnot(readRDS({json.dumps(str(output / 'state' / '03_network.rds'))})$step == "construct_network")
stopifnot(readRDS({json.dumps(str(output / 'state' / '04_module_analysis.rds'))})$step == "plot_gene_network_umap")
stopifnot(length(list.files({json.dumps(str(output))}, recursive=TRUE, pattern="[.]rds$")) == 4)
stopifnot(length(list.files({json.dumps(str(output))}, recursive=TRUE, all.files=TRUE, pattern="hdwgcna-state")) == 0)
'''
    subprocess.run([rscript, '--vanilla', '-e', script], check=True, capture_output=True, text=True)


def test_only_enrichment_attaches_enrichr(tmp_path):
    request = HDWGCNAStepRequest(output_dir=tmp_path, state_rds_path=tmp_path / 'state.rds', group_name='Neurons')
    for step in HDWGCNA_STEPS:
        script = render_hdwgcna_script(step, request, tmp_path / 'result.json')
        assert 'library(hdWGCNA, attach.required = FALSE)' in script
        assert ('library(enrichR)' in script) == (step == 'enrichment_analysis')


def test_module_startup_succeeds_when_enrichr_attach_is_unavailable(tmp_path):
    import shutil
    rscript = shutil.which('Rscript')
    if not rscript:
        pytest.skip('Rscript is required for namespace attachment regression')
    request = HDWGCNAStepRequest(output_dir=tmp_path, state_rds_path=tmp_path / 'state.rds', group_name='Neurons')
    module_header = render_hdwgcna_script('module_connectivity', request, tmp_path / 'module.json').split('step_name <-')[0]
    enrichment_header = render_hdwgcna_script('enrichment_analysis', request, tmp_path / 'enrichment.json').split('step_name <-')[0]
    script = '''assignInNamespace(".onAttach", function(...) stop("simulated Enrichr offline"), ns="enrichR")\n'''
    script += module_header
    script += '\nstopifnot(!"package:enrichR" %in% search())\n'
    script += 'failure <- tryCatch({eval(parse(text=' + json.dumps(enrichment_header) + ')); NULL}, error=function(e) conditionMessage(e))\n'
    script += 'stopifnot(!is.null(failure), grepl("simulated Enrichr offline", failure))\n'
    result = subprocess.run([rscript, '--vanilla', '-e', script], capture_output=True, text=True, timeout=30)
    assert result.returncode == 0, result.stderr
