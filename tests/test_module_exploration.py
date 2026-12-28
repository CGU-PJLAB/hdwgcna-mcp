import asyncio
import json
import os
from pathlib import Path

import pytest
from fastmcp import Client
from hdwgcna_mcp_app import module_exploration as mod
from hdwgcna_mcp_app.server import mcp


def fixture(root):
    for name in ('tables','state','scripts','results'):
        (root/name).mkdir(exist_ok=True)
    (root/'tables/modules.csv').write_text('gene_name,module,color,kME_blue,kME_red\nA,blue,blue,0.9,0\nB,red,red,0,0.8\nC,grey,grey,0,0\n')
    (root/'tables/hub_genes.csv').write_text('gene_name,module,kME,rank\nA,blue,0.9,1\nB,red,0.8,1\n')
    (root/'state/04_module_analysis.rds').write_bytes(b'checkpoint')
    (root/'scripts/module_connectivity.R').write_text('wgcna_name <- "custom_network"\n')
    return mod.ModuleRequest(output_dir=str(root),selected_module='blue')


def mock_worker(monkeypatch, request, create_pdf=True):
    root,state,config,folder=mod.network_context(request)
    launches=[]
    monkeypatch.setattr(mod.subprocess,'Popen',lambda *a,**k: launches.append(a))
    def run(command,**kwargs):
        if command[0]=='Rscript':
            if create_pdf: (folder/f'{request.selected_module}.pdf').write_bytes(b'%PDF-test')
            return mod.subprocess.CompletedProcess(command,0,'ok','')
        assert command[0]=='pdftoppm'
        Path(command[-1]).with_suffix('.png').write_bytes(b'PNG-test')
        return mod.subprocess.CompletedProcess(command,0,'','')
    monkeypatch.setattr(mod.subprocess,'run',run)
    return folder,launches


def test_catalog_and_hubs_use_real_csv_fields_and_never_start_analysis(tmp_path,monkeypatch):
    request=fixture(tmp_path)
    monkeypatch.setattr(mod.subprocess,'Popen',lambda *a,**k: pytest.fail('analysis forbidden'))
    blue=mod.read_module(request)
    red=mod.read_module(request.model_copy(update={'selected_module':'red'}))
    assert [m['name'] for m in blue['modules']]==['blue','red']
    assert blue['hub_columns']==['gene_name','kME','rank']
    assert blue['hub_genes']==[{'gene_name':'A','kME':'0.9','rank':'1'}]
    assert red['hub_genes'][0]['gene_name']=='B'
    assert blue['hub_genes_path']==str(tmp_path/'tables/hub_genes.csv')
    assert not (tmp_path/'results/module_selection.json').exists()


@pytest.mark.parametrize('name',['../blue','absent','grey','/tmp/blue'])
def test_module_input_must_exist_and_cannot_be_a_path(tmp_path,name):
    request=fixture(tmp_path).model_copy(update={'selected_module':name})
    with pytest.raises(ValueError): mod.generate_network(request)
    assert not (tmp_path/'plots').exists()


def test_unsafe_actual_csv_module_and_symlink_are_rejected(tmp_path):
    request=fixture(tmp_path)
    with (tmp_path/'tables/modules.csv').open('a') as file: file.write('X,../escape,blue,0,0\n')
    with pytest.raises(ValueError): mod.read_module(request.model_copy(update={'selected_module':'../escape'}))
    outside=tmp_path.parent/'outside-modules.csv';outside.write_text('module\nblue\n')
    (tmp_path/'tables/modules.csv').unlink();(tmp_path/'tables/modules.csv').symlink_to(outside)
    with pytest.raises(ValueError): mod.read_module(request)


def test_background_cache_records_params_outputs_and_restores_selection(tmp_path,monkeypatch):
    request=fixture(tmp_path)
    folder,launches=mock_worker(monkeypatch,request)
    queued=mod.generate_network(request)
    assert mod.generate_network(request)['job_id']==queued['job_id']
    assert len(launches)==1
    spec=tmp_path/'app_jobs'/f"{queued['job_id']}.request.json"
    mod.run_network_job(spec)
    status=json.loads(spec.with_name(f"{queued['job_id']}.json").read_text())
    assert status['status']=='completed'
    record=json.loads((folder/'module_network_result.json').read_text())
    script=Path(record['script_path']).read_text()
    assert 'ModuleNetworkPlot(seurat_obj, mods = selected_module' in script
    assert 'n_inner = 10, n_outer = 15' in script
    assert 'wgcna_name <- "custom_network"' in script
    assert mod.TOM_PATH_REPAIR_R in script
    assert 'RunEnrichr' not in script and 'ConstructNetwork' not in script
    assert Path(record['pdf_path']).name=='blue.pdf'
    cached=mod.generate_network(request)
    assert cached['cached'] and cached['data_uri'].startswith('data:image/png;')
    assert len(launches)==1
    restored=mod.read_module(mod.ModuleRequest(output_dir=str(tmp_path)))
    assert restored['selected_module']=='blue' and restored['network']['status']=='completed'
    assert restored['network']['pdf_data_uri'].startswith('data:application/pdf;')
    # Re-exporting identical assignments must not invalidate the network cache.
    os.utime(tmp_path/'tables/modules.csv',None)
    assert mod.generate_network(request)['cached']
    changed=request.model_copy(update={'n_inner':11})
    assert mod.network_context(changed)[3]!=folder
    assert mod.network_result(changed)['status']=='pending'


def test_missing_pdf_fails_clearly_and_retry_is_possible(tmp_path,monkeypatch):
    request=fixture(tmp_path)
    folder,launches=mock_worker(monkeypatch,request,create_pdf=False)
    folder.mkdir(parents=True)
    (folder/'blue.pdf').write_bytes(b'old incomplete PDF from a failed attempt')
    queued=mod.generate_network(request)
    mod.run_network_job(tmp_path/'app_jobs'/f"{queued['job_id']}.request.json")
    result=json.loads((folder/'module_network_result.json').read_text())
    assert result['status']=='failed' and 'did not produce' in result['error']
    mod.generate_network(request)
    assert len(launches)==2


def test_module_tool_and_enrichment_result_filter_are_mcp_accessible(tmp_path,monkeypatch):
    request=fixture(tmp_path)
    (tmp_path/'tables/enrichment.csv').write_text('module,Term,db,Adjusted.P.value,Combined.Score\nblue,first,GO,0.01,10\nred,second,GO,0.02,5\n')
    monkeypatch.setattr(mod.subprocess,'Popen',lambda *a,**k: pytest.fail('analysis forbidden'))
    async def check():
        async with Client(mcp) as client:
            for module,gene in [('blue','A'),('red','B')]:
                result=await client.call_tool('read_hdwgcna_module',{'request':{'output_dir':str(tmp_path),'selected_module':module}})
                assert not result.is_error
                data=json.loads(next(c.text for c in result.content if c.type=='text'))
                assert data['hub_genes'][0]['gene_name']==gene
                result=await client.call_tool('list_hdwgcna_app_enrichment_plots',{'request':{'output_dir':str(tmp_path),'selected_module':module,'include_dotplot_data':True}})
                assert not result.is_error
                data=json.loads(next(c.text for c in result.content if c.type=='text'))
                assert [r['module'] for r in data['dotplot']['rows']]==[module]
    asyncio.run(check())


def test_network_generation_is_available_through_mcp_and_queues_without_enrichment(tmp_path,monkeypatch):
    request=fixture(tmp_path)
    launches=[]
    monkeypatch.setattr(mod.subprocess,'Popen',lambda *a,**k: launches.append(a))
    async def check():
        async with Client(mcp) as client:
            result=await client.call_tool('generate_hdwgcna_module_network',{'request':request.model_dump()})
            assert not result.is_error
            data=json.loads(next(c.text for c in result.content if c.type=='text'))
            assert data['status']=='queued'
            status=await client.call_tool('get_hdwgcna_app_step_status',{'request':{'output_dir':str(tmp_path),'job_id':data['job_id']}})
            assert not status.is_error
    asyncio.run(check())
    assert len(launches)==1
    assert 'hdwgcna_mcp_app.module_exploration' in launches[0][0]
    assert not (tmp_path/'results/enrichment_analysis_result.json').exists()


def test_existing_tom_path_repair_handles_relocated_output(tmp_path):
    import shutil
    executable=shutil.which('Rscript')
    if not executable: pytest.skip('Rscript required for TOM repair branch check')
    (tmp_path/'TOM').mkdir()
    target=tmp_path/'TOM/network_TOM.rda';target.touch()
    script=f'''output_dir <- {json.dumps(str(tmp_path))}
wgcna_name <- "WGCNA"
seurat_obj <- list(net=list(TOMFiles="/missing/old-output/TOM/network_TOM.rda"))
GetNetworkData <- function(object,wgcna_name) object$net
SetNetworkData <- function(object,net,wgcna_name) {{object$net <- net; object}}
{mod.TOM_PATH_REPAIR_R}
stopifnot(seurat_obj$net$TOMFiles[[1]] == normalizePath({json.dumps(str(target))},winslash="/"))
'''
    mod.subprocess.run([executable,'--vanilla','-e',script],check=True,capture_output=True,text=True)


def test_selection_persists_without_generating_or_enriching(tmp_path, monkeypatch):
    request = fixture(tmp_path).model_copy(update={"selected_module": "red"})
    monkeypatch.setattr(mod.subprocess, "Popen", lambda *a, **k: pytest.fail("analysis forbidden"))
    selected = mod.save_module_selection(request)
    assert selected["selected_module"] == "red"
    restored = mod.read_module(mod.ModuleRequest(output_dir=str(tmp_path)))
    assert restored["selected_module"] == "red"
    assert restored["hub_genes"][0]["gene_name"] == "B"
    assert not (tmp_path / "app_jobs").exists()
    with pytest.raises(ValueError):
        mod.save_module_selection(request.model_copy(update={"selected_module": "../escape"}))


def test_full_module_genes_include_non_hubs_and_use_selected_kme(tmp_path, monkeypatch):
    request = fixture(tmp_path)
    with (tmp_path/'tables/modules.csv').open('a') as f:
        f.write('NonHub,blue,blue,0.123456789,0.9\nMissing,blue,blue,NA,0.8\n')
    monkeypatch.setattr(mod.subprocess, 'Popen', lambda *a, **k: pytest.fail('analysis forbidden'))
    blue = mod.read_module(request)
    assert blue['module_gene_kme_column'] == 'kME_blue'
    assert blue['module_genes'] == [{'gene':'A','kme':0.9},{'gene':'NonHub','kme':0.123456789},{'gene':'Missing','kme':None}]
    assert len(blue['hub_genes']) == 1
    red = mod.read_module(request.model_copy(update={'selected_module':'red'}))
    assert red['module_gene_kme_column'] == 'kME_red'
    assert red['module_genes'] == [{'gene':'B','kme':0.8}]
