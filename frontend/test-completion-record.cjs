const assert = require('node:assert/strict');
const {test} = require('node:test');
const fs = require('node:fs');
const ts = require('typescript');
const source = fs.readFileSync(`${__dirname}/src/completion-record.ts`, 'utf8');
const built = ts.transpileModule(source, {compilerOptions: {module: ts.ModuleKind.CommonJS, target: ts.ScriptTarget.ES2022}});
const recordModule = {exports: {}};
new Function('module', 'exports', built.outputText)(recordModule, recordModule.exports);
const {inspectionRecord, analysisRecord, recordMarkdown} = recordModule.exports;

test('inspection distinguishes metadata columns and omits preview limits', () => {
  const record = inspectionRecord({dimensions:{cells:7498, features:32285}, metadata_colnames:['Sample','annotation'],assays:'RNA',reductions:['harmony','umap']}, '/input.rds','/output');
  const message = recordMarkdown(record);
  assert.match(message, /\nOutputs:\n- /);
  assert.doesNotMatch(message, /20 rows|unique values|50 per field/);
  assert.match(message, /Inspect Seurat metadata \(inspect_seurat_metadata\)/);
  assert.match(message, /7498 cells; 32285 features; 2 metadata columns/);
  assert.match(message, /dataset_inspection\/ → explore_dataset.R \(R script\), dataset_exploration.json \(Seurat metadata inspection\)/);
  assert.doesNotMatch(message, /metacells|TOM/);
});

test('prepare recap lists actual tools, frozen run settings and reported counts', () => {
  const record = analysisRecord('prepare','Prepare data',[
    {step:'prepare_data',summary:{}},
    {step:'setup_metacells',summary:{n_cells_selected:100,n_metacells:12}},
  ],{group_name:'MHb-Neuron',metacell_k:20,group_by:['annotation','Sample']},['/out/plots/metacell_umap.png'],'/out');
  assert.match(record.steps,/Prepare Seurat data \(prepare_hdwgcna_data\)/);
  assert.match(record.steps,/Build and normalize metacells \(create_hdwgcna_metacells\)/);
  assert.match(record.settings,/Metacell k = 20/);
  assert.match(record.results,/Selected cells = 100; Metacells created = 12/);
});

test('missing values are never turned into invented counts', () => {
  const record = inspectionRecord({},'/input','/out');
  assert.match(record.results,/Not reported cells; Not reported features/);
  const analysis = analysisRecord('modules','Module analysis',[{step:'export_modules',summary:{}}],{},[],'/out');
  assert.match(analysis.results,/Steps completed/);
  assert.doesNotMatch(analysis.results,/0 modules|0 cells/);
});

test('each page retains the same completion schema', () => {
  for (const page of ['prepare','network','modules','downstream','export']) {
    const message = recordMarkdown(analysisRecord(page,page,[{step:'save_results',summary:{}}],{},[],'/out'));
    assert.deepEqual(message.split('\n').map(line=>line.split(':')[0]).slice(1,5), ['Steps','Settings','Results and checks','Outputs']);
  }
});


test('analysis outputs include artifacts, executed scripts and result records grouped by folder', () => {
  const record = analysisRecord('network','Select network',[
    {step:'construct_network',summary:{},outputs:['/out/scripts/construct_network.R','/out/results/construct_network_result.json','/out/results/construct_network.log']},
  ],{},['/out/TOM/network_TOM.rda','/out/plots/dendrogram.png','/out/state/04_network.rds','/out/TOM/network_TOM.rda'],'/out');
  const outputs = record.outputs.join('\n');
  assert.match(outputs, /\/out\/TOM\/ → network_TOM.rda \(Topological overlap matrix\)/);
  assert.match(outputs, /\/out\/state\/ → 04_network.rds \(Seurat object checkpoint\)/);
  assert.match(outputs, /\/out\/scripts\/ → construct_network.R \(R script\)/);
  assert.match(outputs, /construct_network_result.json \(Step summary and output paths\)/);
  assert.equal(outputs.match(/network_TOM.rda/g).length,1);
});


test('prepare report includes only biological counts and the actual plot mode', () => {
  const record = analysisRecord('prepare','Prepare data',[
    {step:'setup_environment',summary:{n_threads:10}},
    {step:'prepare_data',summary:{}},
    {step:'setup_metacells',summary:{n_input_cells:7498,n_cells_read:7498,n_cells_selected:100,n_metacells:12,n_metacells_created:12,metacell_plot_mode:'UMAP'}},
  ],{gene_select:'variable',fraction:0.05,group_name:'MHb-Neuron',group_by:['annotation','Sample'],metacell_k:20},[], '/out');
  assert.equal(record.results, 'Input cells = 7498; Selected cells = 100; Metacells created = 12. Review the metacell plot (UMAP) before continuing to network selection.');
  assert.doesNotMatch(record.results, /threads/);
  assert.doesNotMatch(record.settings, /Expression fraction/);
  assert.match(record.settings, /Metacell grouping columns = annotation, Sample/);
});

test('prepare report never substitutes input counts for unknown selected counts', () => {
  const record = analysisRecord('prepare','Prepare data',[{step:'prepare_data',summary:{}}],{},[], '/out');
  assert.match(record.results, /Selected cells = Not reported; Metacells created = Not reported/);
});

test('network recap reports the actual power and never substitutes a different recommendation fit', () => {
  const record = analysisRecord('network','Select network',[
    {step:'test_soft_powers',summary:{tested_powers:[1,2,3,4]}},
    {step:'select_soft_power',summary:{selected_soft_power:3,selected_r2:0.9,selected_mean_connectivity:45}},
    {step:'construct_network',summary:{soft_power:4,n_modules:5,n_network_genes:2500}},
  ],{power_selection:'manual',soft_power:4},['/out/TOM/network_TOM.rda'],'/out');
  assert.match(record.results,/Tested powers = 1, 2, 3, 4; Power used for network = 4/);
  assert.match(record.results,/Scale-free fit R² = Not reported/);
  assert.doesNotMatch(record.results,/0.9|45/);
  assert.match(record.results,/Modules \(excluding grey\) = 5/);
  assert.match(record.steps,/Test soft powers \(test_hdwgcna_soft_powers\)/);
});

test('network recap includes measured fit for the power used', () => {
  const record = analysisRecord('network','Select network',[
    {step:'construct_network',summary:{soft_power:4,used_power_r2:0.88,used_power_mean_connectivity:22,n_modules:5,n_network_genes:2500}},
  ],{soft_power:4},[],'/out');
  assert.match(record.results,/Scale-free fit R² = 0.88; Mean connectivity = 22/);
});

test('score settings and score tool are reported with module analysis, not downstream settings', () => {
  const settings = {module_score_method:'UCell',module_score_n_genes:25};
  const modules = analysisRecord('modules','Module analysis',[{step:'compute_module_scores',summary:{method:'UCell',n_genes:25}}],settings,['/out/state/06_module_scores.rds','/out/plots/module_scores_umap.png'],'/out');
  assert.match(modules.steps,/Compute module expression scores \(compute_hdwgcna_module_scores\)/);
  assert.match(modules.settings,/Scoring method = UCell; Genes per module score = 25/);
  assert.match(modules.outputs.join(' '),/06_module_scores.rds/);
  const downstream = analysisRecord('downstream','Downstream analysis',[{step:'enrichment_analysis',summary:{}}],settings,[],'/out');
  assert.doesNotMatch(downstream.settings,/Scoring method|Genes per module score/);
  assert.doesNotMatch(downstream.results,/Review module scores/);
});


test('module recap includes merged network plots and downstream reports the final saved object', () => {
  const modules = recordMarkdown(analysisRecord('modules','Module analysis',[
    {step:'plot_hub_gene_network',summary:{}}, {step:'plot_gene_network_umap',summary:{}}
  ],{n_other:5,edge_prop:0.75,module_umap_edge_prop:0.05,module_umap_label_hubs:5},['/out/plots/hub_gene_network.png','/out/plots/gene_network_umap.png'],'/out'));
  assert.match(modules,/plot_hdwgcna_hub_gene_network/);
  assert.match(modules,/plot_hdwgcna_gene_network_umap/);
  assert.match(modules,/module umap edge prop = 0.05/);
  const downstream = recordMarkdown(analysisRecord('downstream','Downstream analysis',[
    {step:'save_results',summary:{final_rds_path:'/out/analyzed_hdwgcna_seurat.rds'}}
  ],{},['/out/analyzed_hdwgcna_seurat.rds'],'/out'));
  assert.match(downstream,/save_hdwgcna_results/);
  assert.match(downstream,/Final analyzed Seurat object/);
});

test('Explore module recap names the selected module, static plot tool, and no DME step', () => {
  const message=recordMarkdown(analysisRecord('downstream','Explore module',[
    {step:'module_network',summary:{selected_module:'blue',n_inner:10,n_outer:15}},
    {step:'enrichment_analysis',summary:{n_enrichment_rows:100}},
    {step:'save_results',summary:{final_rds_path:'/out/analyzed_hdwgcna_seurat.rds'}}
  ],{selected_module:'blue',n_inner:10,n_outer:15},['/out/plots/module_networks/cache/blue.pdf'],'/out'));
  assert.match(message,/Selected module = blue/);
  assert.match(message,/Inner genes = 10/);
  assert.match(message,/generate_hdwgcna_module_network/);
  assert.doesNotMatch(message,/differential_module|condition comparison/);
});
