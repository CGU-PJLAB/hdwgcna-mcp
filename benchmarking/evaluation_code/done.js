// Is a stage's output complete? Presence only, never correctness.
const fs=require('fs'),path=require('path');
const walk=d=>fs.existsSync(d)?fs.readdirSync(d,{withFileTypes:true}).flatMap(e=>e.isDirectory()?walk(path.join(d,e.name)):[path.join(d,e.name)]):[];
module.exports=(o,s,nNet)=>{const has=f=>fs.existsSync(path.join(o,f)),miss=[];const need=(...a)=>a.forEach(f=>has(f)||miss.push(f));
if(s==1)need('dataset_inspection/dataset_exploration.json');
if(s==2)need('state/02_prepare_data.rds','tables/metacell_counts.csv','plots/metacell_distribution.png','plots/metacell_counts.png');
if(s==3)need('state/03_network.rds','tables/soft_power_table.csv','plots/soft_power.png','plots/dendrogram.png','TOM/network_TOM.rda');
if(s==4)need('tables/modules.csv','tables/hub_genes.csv',...['kme_distributions','module_eigengene_umap','module_correlogram','module_scores_umap','hub_gene_network','gene_network_umap'].map(x=>`plots/${x}.png`));
if(s==5){need('analyzed_hdwgcna_seurat.rds','tables/enrichment.csv');const n=walk(o+'/plots/module_networks').filter(f=>f.endsWith('.pdf')).length;if(n<nNet)miss.push(`module network PDFs ${n}/${nNet}`);if(walk(o+'/enrichr_plots').filter(f=>f.endsWith('.pdf')).length<9)miss.push('enrichr_plots')}
return miss};
