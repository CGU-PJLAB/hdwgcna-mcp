import asyncio
import json
import os
from pathlib import Path

import pytest
from fastmcp import Client

from hdwgcna_mcp_app.app import APP_RESOURCE_URI, HDWGCNAAppResumeRequest, load_saved_hdwgcna_progress
from hdwgcna_mcp_app.app_job_worker import run_job
from hdwgcna_mcp_app.server import mcp
import hdwgcna_mcp_app.server as server
import hdwgcna_mcp_app.app as app_module


def test_open_app_prefills_paths_through_mcp():
    async def check():
        async with Client(mcp) as client:
            result = await client.call_tool(
                "open_hdwgcna_app",
                {"input_rds_path": "~/data/example.rds", "output_dir": "~/results/run-01"},
            )
            assert not result.is_error
            payload = json.loads(next(item.text for item in result.content if item.type == "text"))
            assert payload["input_rds_path"] == str(Path.home() / "data/example.rds")
            assert payload["output_dir"] == str(Path.home() / "results/run-01")

            resource = await client.read_resource(APP_RESOURCE_URI)
            assert "Check your data before you begin" in str(resource)

    asyncio.run(check())


def test_enrichment_plot_selects_database_page(tmp_path, monkeypatch):
    (tmp_path / "tables").mkdir()
    (tmp_path / "enrichr_plots").mkdir()
    (tmp_path / "tables" / "monocyte_enrichment.csv").write_text(
        "db,module,Term\nGO_BP,blue,first\nKEGG,blue,second\nGO_BP,red,third\n"
    )
    (tmp_path / "enrichr_plots" / "blue.pdf").write_bytes(b"pdf")
    commands = []

    def fake_convert(command, **kwargs):
        commands.append(command)
        Path(command[-1]).with_suffix(".png").write_bytes(b"png")

    monkeypatch.setattr(app_module.subprocess, "run", fake_convert)

    async def check():
        async with Client(mcp) as client:
            listed = await client.call_tool("list_hdwgcna_app_enrichment_plots", {
                "request": {"output_dir": str(tmp_path)}
            })
            assert not listed.is_error
            payload = json.loads(next(item.text for item in listed.content if item.type == "text"))
            assert payload["databases"] == ["GO_BP", "KEGG"]
            assert payload["plots"] == ["blue.pdf"]

            rendered = await client.call_tool("read_hdwgcna_app_enrichment_plot", {
                "request": {"output_dir": str(tmp_path), "filename": "blue.pdf", "database": "KEGG"}
            })
            assert not rendered.is_error
            payload = json.loads(next(item.text for item in rendered.content if item.type == "text"))
            assert payload["database"] == "KEGG"
            assert payload["data_uri"] == "data:image/png;base64,cG5n"

    asyncio.run(check())
    assert commands[0][commands[0].index("-f") + 1] == "2"
    assert commands[0][commands[0].index("-l") + 1] == "2"


@pytest.mark.parametrize("step", ["prepare_data", "enrichment_analysis"])
def test_app_background_step_accepts_requests_without_dme_groups(step, tmp_path, monkeypatch):
    calls = []

    def fake_step(**kwargs):
        calls.append(kwargs)
        return {"status": "completed", "step": kwargs["step"], "state_rds_path": str(tmp_path / "state.rds")}

    def run_worker(command, **kwargs):
        run_job(Path(command[-1]))

    monkeypatch.setattr(server, "run_hdwgcna_step_impl", fake_step)
    monkeypatch.setattr(app_module.subprocess, "Popen", run_worker)

    async def check():
        async with Client(mcp) as client:
            result = await client.call_tool("start_hdwgcna_app_step", {"request": {
                "step": step,
                "output_dir": str(tmp_path),
                "input_rds_path": str(tmp_path / "input.rds") if step == "prepare_data" else None,
                "state_rds_path": str(tmp_path / "modules.rds") if step == "enrichment_analysis" else None,
                "settings": {"group_name": "Neuron"},
            }})
            assert not result.is_error
            launched = json.loads(next(item.text for item in result.content if item.type == "text"))
            status = await client.call_tool("get_hdwgcna_app_step_status", {"request": {
                "output_dir": str(tmp_path), "job_id": launched["job_id"],
            }})
            assert not status.is_error
            finished = json.loads(next(item.text for item in status.content if item.type == "text"))
            assert finished["status"] == "completed"
            assert finished["result"]["state_rds_path"] == str(tmp_path / "state.rds")

    asyncio.run(check())
    assert calls[0]["step"] == step
    assert calls[0]["confirmed"] is True
    assert "dme_group_1" not in calls[0]["parameters"]
    assert "dme_group_2" not in calls[0]["parameters"]


def test_background_job_persists_result_and_failure(tmp_path):
    status_path = tmp_path / "job.json"
    spec_path = tmp_path / "job.request.json"
    spec_path.write_text(json.dumps({
        "job_id": "abc", "step": "construct_network", "output_dir": str(tmp_path),
        "state_rds_path": str(tmp_path / "state.rds"), "parameters": {"group_name": "Neuron"},
        "status_path": str(status_path),
    }))

    run_job(spec_path, runner=lambda **kwargs: {"status": "completed", "state_rds_path": str(tmp_path / "network.rds")})
    saved = json.loads(status_path.read_text())
    assert saved["status"] == "completed"
    assert saved["result"]["state_rds_path"] == str(tmp_path / "network.rds")

    def fail(**kwargs):
        raise RuntimeError("R process stopped")

    run_job(spec_path, runner=fail)
    saved = json.loads(status_path.read_text())
    assert saved["status"] == "failed"
    assert "R process stopped" in saved["error"]


def test_saved_run_restores_only_matching_completed_checkpoints(tmp_path):
    input_path = tmp_path / "cells.rds"
    input_path.touch()
    for folder in ("scripts", "results", "state", "dataset_inspection"):
        (tmp_path / folder).mkdir()
    (tmp_path / "scripts" / "prepare_data.R").write_text(f'input_rds_path <- {json.dumps(str(input_path))}\n')
    (tmp_path / "dataset_inspection" / "dataset_exploration.json").write_text(json.dumps({"metadata_colnames": ["cell_type"]}))
    current_state = None
    for index, (step, state) in enumerate((("setup_environment", None), ("prepare_data", "01_prepared.rds"),
                                          ("setup_metacells", "02_metacells.rds"), ("test_soft_powers", "03_soft_powers.rds"),
                                          ("select_soft_power", None), ("construct_network", "04_network.rds"))):
        if state:
            current_state = tmp_path / "state" / state
            current_state.touch()
        script = tmp_path / "scripts" / f"{step}.R"
        script.write_text(('input_rds_path <- ' + json.dumps(str(input_path)) + '\n' if step == 'prepare_data' else '')
                          + 'group_name <- "Neuron"\nsoft_power <- 7\n')
        result = tmp_path / "results" / f"{step}_result.json"
        result.write_text(json.dumps({"state_rds_path": str(current_state) if current_state else None, "artifacts": [], "summary": {"recorded_step": step}}))
        os.utime(script, (100 + 2 * index, 100 + 2 * index))
        os.utime(result, (101 + 2 * index, 101 + 2 * index))
    request = HDWGCNAAppResumeRequest(input_rds_path=str(input_path), output_dir=str(tmp_path))
    saved = load_saved_hdwgcna_progress(request)
    assert saved["status"] == "available"
    assert list(saved["stages"]) == ["prepare", "test_power", "build_network"]
    assert saved["settings"]["soft_power"] == 7
    assert len(saved["step_reports"]) == 6
    assert saved["step_reports"][-1]["step"] == "construct_network"
    assert saved["step_reports"][-1]["summary"] == {"recorded_step": "construct_network"}
    assert saved["step_reports"][-1]["outputs"] == [str(tmp_path / "scripts" / "construct_network.R"), str(tmp_path / "results" / "construct_network_result.json")]

    wrong = load_saved_hdwgcna_progress(HDWGCNAAppResumeRequest(input_rds_path=str(tmp_path / "other.rds"), output_dir=str(tmp_path)))
    assert wrong["status"] == "unavailable"
    (tmp_path / "state" / "04_network.rds").unlink()
    missing = load_saved_hdwgcna_progress(request)
    assert list(missing["stages"]) == ["prepare", "test_power"]
    assert all(item["step"] != "construct_network" for item in missing["step_reports"])


def test_enrichment_table_prefers_neutral_name_and_reads_legacy(tmp_path):
    tables = tmp_path / "tables"
    tables.mkdir()
    legacy = tables / "monocyte_enrichment.csv"
    legacy.write_text("db,module,Term\nLegacy,blue,term\n")
    assert app_module._enrichment_databases(tmp_path) == ["Legacy"]
    (tables / "enrichment.csv").write_text("db,module,Term\nCurrent,blue,term\n")
    assert app_module._enrichment_databases(tmp_path) == ["Current"]


def _write_saved_steps_for_score_move(tmp_path, include_scores, include_networks=True):
    from hdwgcna_mcp_app.runners.hdwgcna import HDWGCNA_STEPS, STEP_STATE_FILENAMES
    input_path = tmp_path / 'input.rds'
    input_path.touch()
    for folder in ('scripts', 'results', 'state', 'dataset_inspection'):
        (tmp_path / folder).mkdir()
    (tmp_path / 'dataset_inspection' / 'dataset_exploration.json').write_text('{}')
    end = (HDWGCNA_STEPS.index('plot_gene_network_umap') + 1 if include_scores and include_networks
           else HDWGCNA_STEPS.index('compute_module_scores') + (1 if include_scores else 0))
    current_state = None
    for index, step in enumerate(HDWGCNA_STEPS[:end]):
        state_name = STEP_STATE_FILENAMES[step]
        if state_name:
            current_state = tmp_path / 'state' / state_name
            current_state.touch()
        script = tmp_path / 'scripts' / f'{step}.R'
        script.write_text(f'input_rds_path <- {json.dumps(str(input_path))}\nmodule_score_method <- "UCell"\nmodule_score_n_genes <- 25\n')
        result = tmp_path / 'results' / f'{step}_result.json'
        result.write_text(json.dumps({'state_rds_path': str(current_state) if current_state else None, 'artifacts': [], 'summary': {}}))
        os.utime(script, (100 + index * 2, 100 + index * 2))
        os.utime(result, (101 + index * 2, 101 + index * 2))
    return HDWGCNAAppResumeRequest(input_rds_path=str(input_path), output_dir=str(tmp_path))


def test_old_module_run_resumes_at_scores_in_page_four(tmp_path):
    request = _write_saved_steps_for_score_move(tmp_path, include_scores=False)
    saved = load_saved_hdwgcna_progress(request)
    assert saved['status'] == 'available'
    assert 'modules' not in saved['stages']
    assert saved['partial_stage'] == 'modules'
    assert saved['partial']['completed_steps'] == list(app_module._APP_STAGE_STEPS['modules'][:6])
    assert saved['partial']['state_rds_path'].endswith('04_module_analysis.rds')
    assert saved['settings']['module_score_method'] == 'UCell'


def test_existing_scores_are_restored_as_completed_page_four(tmp_path):
    request = _write_saved_steps_for_score_move(tmp_path, include_scores=True)
    saved = load_saved_hdwgcna_progress(request)
    assert saved['status'] == 'available'
    assert saved['stages']['modules']['state_rds_path'].endswith('04_module_analysis.rds')
    assert saved['partial_stage'] is None
    assert 'downstream' not in saved['stages']


def test_frontend_and_saved_stage_definitions_match_after_moving_scores():
    import re
    source = (Path(app_module.__file__).parents[1] / 'frontend' / 'src' / 'hdwgcna.ts').read_text()
    stage_section = source.split('const stageSteps:', 1)[1].split('const stageInput:', 1)[0]
    for stage, steps in app_module._APP_STAGE_STEPS.items():
        match = re.search(rf'\b{stage}: (\[[^\]]*\])', stage_section)
        assert tuple(json.loads(match.group(1))) == steps
    assert app_module._APP_STAGE_STEPS['modules'][-1] == 'plot_gene_network_umap'
    assert app_module._APP_STAGE_STEPS['downstream'][-1] == 'save_results'
    assert 'export' not in app_module._APP_STAGE_STEPS
    assert 'compute_module_scores' not in app_module._APP_STAGE_STEPS['downstream']


def test_shared_page_object_resumes_without_duplicate_checkpoints(tmp_path):
    request = _write_saved_steps_for_score_move(tmp_path, include_scores=True)
    saved = load_saved_hdwgcna_progress(request)
    assert saved['stages']['prepare']['state_rds_path'].endswith('02_prepare_data.rds')
    assert saved['stages']['test_power']['state_rds_path'] == saved['stages']['build_network']['state_rds_path']
    assert saved['stages']['modules']['state_rds_path'].endswith('04_module_analysis.rds')
    assert len(list((tmp_path / 'state').glob('*.rds'))) == 3
    # A script changed after its last result must invalidate that page even
    # though the shared checkpoint file is still present.
    script = tmp_path / 'scripts' / 'module_connectivity.R'
    os.utime(script, (10000,10000))
    stale = load_saved_hdwgcna_progress(request)
    assert 'modules' not in stale['stages']
    assert stale['latest_stage'] == 'build_network'


def test_dotplot_reads_saved_enrichr_columns_without_analysis_or_pdf(tmp_path, monkeypatch):
    import csv
    table = tmp_path / 'tables' / 'enrichment.csv'
    table.parent.mkdir()
    with table.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=['module', 'Term', 'Adjusted.P.value', 'Combined.Score', 'db'])
        writer.writeheader()
        for p, score in [('0.000255', '209.68'), ('0', '2'), ('NaN', '3'), ('0.2', '0'), ('0.1', '-1'), ('0.1', 'inf')]:
            writer.writerow({'module': 'brown', 'Term': 'Synapse organization', 'Adjusted.P.value': p, 'Combined.Score': score, 'db': 'GO_BP'})
    before = table.read_bytes()
    (table.parent / 'modules.csv').write_text('module,color\nred,#FF0000\nbrown,brown\nred,#FF0000\n')
    monkeypatch.setattr(app_module.subprocess, 'run', lambda *a, **k: (_ for _ in ()).throw(AssertionError('Must not execute R or conversion')))

    async def check():
        async with Client(mcp) as client:
            result = await client.call_tool('list_hdwgcna_app_enrichment_plots', {
                'request': {'output_dir': str(tmp_path), 'include_dotplot_data': True}
            })
            assert not result.is_error
            payload = json.loads(next(item.text for item in result.content if item.type == 'text'))
            assert payload['plots'] == []
            data = payload['dotplot']
            assert data['status'] == 'available'
            assert data['skipped_rows'] == 4
            assert data['rows'][0] == {'module': 'brown', 'pathway': 'Synapse organization', 'padj': 0.000255, 'database': 'GO_BP', 'source': 'enrichr', 'combinedScore': 209.68, 'geneRatio': None}
            assert data['rows'][1]['padj'] == 0
            assert data['modules'] == [{'name': 'brown', 'color': 'brown'}]
    asyncio.run(check())
    assert table.read_bytes() == before
    assert sorted(p.relative_to(tmp_path).as_posix() for p in tmp_path.rglob('*') if p.is_file()) == ['tables/enrichment.csv', 'tables/modules.csv']


def test_dotplot_empty_invalid_and_legacy_scores(tmp_path):
    read = app_module._enrichment_dotplot_data
    assert read(tmp_path)['status'] == 'empty'
    table = tmp_path / 'tables' / 'monocyte_enrichment.csv'
    table.parent.mkdir()
    table.write_text('module,Term,db\nblue,term,GO\n')
    assert read(tmp_path)['status'] == 'invalid'
    table.write_text('module,Term,db,Adjusted.P.value,Combined.Score\nblue,term,GO,0.01,0.5\n')
    assert read(tmp_path)['rows'][0]['combinedScore'] == 0.5
    table.write_text('module,Term,db,Adjusted.P.value,Combined.Score\n')
    assert read(tmp_path)['status'] == 'empty'


def test_dotplot_clusterprofiler_ratio_and_saved_module_order(tmp_path):
    table = tmp_path / 'tables' / 'enrichment.csv'
    table.parent.mkdir()
    table.write_text('module,Description,database,p.adjust,GeneRatio\nblue,term,GO,0.01,3/10\nred,term,GO,0,2/5\nblue,bad,GO,0.2,3/0\nblue,bad,GO,0.2,NA\nblue,bad,GO,0.2,11/10\n')
    (table.parent / 'modules.csv').write_text('module,color\nred,#FF0000\nblue,blue\nred,#FF0000\n')
    result = app_module._enrichment_dotplot_data(tmp_path)
    assert result['skipped_rows'] == 3
    assert result['rows'][0]['source'] == 'clusterProfiler'
    assert result['rows'][0]['geneRatio'] == 0.3
    assert result['rows'][1]['padj'] == 0
    assert result['modules'] == [{'name': 'red', 'color': '#FF0000'}, {'name': 'blue', 'color': 'blue'}]


def test_old_scores_without_network_plots_resume_in_modules(tmp_path):
    request = _write_saved_steps_for_score_move(tmp_path, include_scores=True, include_networks=False)
    result = load_saved_hdwgcna_progress(request)
    assert result['workflow_sections'] == 6
    assert 'modules' not in result['stages']
    assert result['partial_stage'] == 'modules'
    assert result['partial']['completed_steps'][-1] == 'compute_module_scores'


def _write_completed_six_section_run(tmp_path, legacy=False):
    request = _write_saved_steps_for_score_move(tmp_path, include_scores=True)
    from hdwgcna_mcp_app.runners.hdwgcna import HDWGCNA_STEPS
    order = list(HDWGCNA_STEPS)
    if legacy:
        order.remove('enrichment_analysis')
        at = order.index('plot_hub_gene_network')
        order[at:at] = ['enrichment_analysis', 'differential_module_eigengenes']
    final = tmp_path / 'analyzed_hdwgcna_seurat.rds'; final.touch()
    legacy_state = tmp_path / 'state' / '05_downstream.rds'; legacy_state.touch()
    for i, step in enumerate(order):
        script = tmp_path / 'scripts' / f'{step}.R'
        result_path = tmp_path / 'results' / f'{step}_result.json'
        if not script.exists(): script.write_text('module_score_method <- "UCell"\n')
        result = json.loads(result_path.read_text()) if result_path.exists() else {'artifacts': [], 'summary': {}}
        if step in ('enrichment_analysis', 'differential_module_eigengenes'):
            result['state_rds_path'] = str(legacy_state if legacy else final)
        if step == 'save_results' or legacy and step == 'plot_gene_network_umap':
            result['state_rds_path'] = str(final)
        result_path.write_text(json.dumps(result))
        os.utime(script, (100+i*2, 100+i*2)); os.utime(result_path, (101+i*2,101+i*2))
    return request


def test_six_section_run_finishes_with_downstream_and_final_object(tmp_path):
    request = _write_completed_six_section_run(tmp_path)
    result = load_saved_hdwgcna_progress(request)
    assert result['latest_stage'] == 'downstream'
    assert result['partial_stage'] is None
    assert result['stages']['modules']['state_rds_path'].endswith('04_module_analysis.rds')
    assert result['stages']['downstream']['state_rds_path'].endswith('analyzed_hdwgcna_seurat.rds')
    assert result['step_reports'][-1]['step'] == 'save_results'


def test_completed_seven_section_run_restores_without_rerunning_enrichment(tmp_path):
    request = _write_completed_six_section_run(tmp_path, legacy=True)
    result = load_saved_hdwgcna_progress(request)
    assert result['latest_stage'] == 'downstream'
    assert result['partial_stage'] is None
    assert result['stages']['downstream']['state_rds_path'].endswith('analyzed_hdwgcna_seurat.rds')
    assert {r['step'] for r in result['step_reports']} >= {'plot_gene_network_umap','enrichment_analysis','save_results'}


def test_new_module_rerun_invalidates_old_downstream_results(tmp_path):
    request = _write_completed_six_section_run(tmp_path)
    result_path = tmp_path / 'results' / 'plot_gene_network_umap_result.json'
    os.utime(result_path, (1000,1000))
    result = load_saved_hdwgcna_progress(request)
    assert result['latest_stage'] == 'modules'
    assert 'downstream' not in result['stages']


def test_app_resume_completes_without_any_dme_files(tmp_path):
    request = _write_completed_six_section_run(tmp_path)
    for path in (tmp_path / 'scripts' / 'differential_module_eigengenes.R', tmp_path / 'results' / 'differential_module_eigengenes_result.json'):
        path.unlink(missing_ok=True)
    result = load_saved_hdwgcna_progress(request)
    assert result['latest_stage'] == 'downstream'
    assert result['partial_stage'] is None
    assert [r['step'] for r in result['step_reports']][-2:] == ['enrichment_analysis', 'save_results']
    assert 'differential_module_eigengenes' not in app_module._APP_STAGE_STEPS['downstream']
