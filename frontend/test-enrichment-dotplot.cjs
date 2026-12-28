const assert = require('node:assert/strict');
const {test} = require('node:test');
const fs = require('node:fs');
const ts = require('typescript');
function load(name) {
  const compiled = ts.transpileModule(fs.readFileSync(`${__dirname}/src/${name}.ts`, 'utf8'), {
    compilerOptions: {module: ts.ModuleKind.CommonJS, target: ts.ScriptTarget.ES2022}
  });
  const loaded = {exports: {}};
  new Function('module', 'exports', 'require', compiled.outputText)(loaded, loaded.exports, name => load(name.replace('./','')));
  return loaded.exports;
}
const {selectDotplotRows, pathwayKey, pathwayLabel, pathwayOptionKey, pathwayOptionLabel, sizeValue, colorValue, wrapPathway, renderDotplot, legendTicks, manualPathwayEligible} = load('enrichment-dotplot');
const palettes = load('dotplot-colors').default;
const row = (module, pathway, padj, combinedScore = 100, database = 'GO_BP') => ({module, pathway, padj, combinedScore, database, geneRatio: null, source: 'enrichr'});

test('top five are ranked independently per module after collapsing duplicate pathways across databases', () => {
  const rows = ['blue','red'].flatMap(module => Array.from({length:7}, (_,i) => row(module, `p${i}`, (7-i)/10)));
  rows.push(row('blue','GO_BP: p6',0.2,1),row('blue','p6',0.05,2,'KEGG'));
  const selected = selectDotplotRows(rows,'top5');
  assert.equal(selected.length,10);
  for (const module of ['blue','red']) assert.deepEqual(selected.filter(r => r.module === module).map(pathwayLabel), ['p6','p5','p4','p3','p2']);
  assert.equal(selected.find(r => r.module === 'blue').database, 'KEGG');
});

test('pathway labels remove only the matching database prefix and preserve meaningful parentheses', () => {
  assert.equal(pathwayLabel(row('blue','  GO_BP :  Synapse   organization (GO:0050808) ',0.1)), 'Synapse organization');
  assert.equal(pathwayLabel(row('blue','KEGG: Signal (mouse)',0.1)), 'KEGG: Signal (mouse)');
  assert.equal(pathwayLabel(row('blue','GO_BP_other: Signal (mouse)',0.1)), 'GO_BP_other: Signal (mouse)');
  assert.equal(pathwayLabel(row('blue','Synapse (GO:1)',0.1)), 'Synapse');
  assert(wrapPathway('A very long biological pathway with meaningful (GO:123456789) annotation retained').every(line => line.length <= 35));
});

test('manual selection preserves database and identifier identity before deduplicating plot labels', () => {
  const a = row('blue','shared',0.8), b = row('red','shared',0.001), c = row('blue','shared',0.01,5,'KEGG');
  assert.deepEqual(selectDotplotRows([a,b,c],'manual'),[]);
  assert.deepEqual(selectDotplotRows([a,b,c],'manual',[pathwayOptionKey(a)]),[b,a]);
  assert.deepEqual(selectDotplotRows([a,b,c],'manual',['missing']),[]);
});

test('menu labels retain original identifiers and database while chart labels remove identifiers only', () => {
  const a = row('blue', 'Synapse (GO:0050808)', 0.01, 20, 'GO_BP');
  const b = row('blue', 'Synapse (GO:0099999)', 0.02, 20, 'GO_CC');
  assert.equal(pathwayOptionLabel(a), 'Synapse (GO:0050808) [GO_BP]');
  assert.notEqual(pathwayOptionKey(a), pathwayOptionKey(b));
  assert.equal(pathwayLabel(a), 'Synapse');
  assert.equal(pathwayLabel(row('blue','Signaling (type 2) (mmu04010)',0.1)), 'Signaling (type 2)');
  assert.equal(pathwayLabel(row('blue','Synapse [GO:0050808]',0.1)), 'Synapse');
  assert.deepEqual(selectDotplotRows([a,b], 'manual', [pathwayOptionKey(b)]), [b]);
  assert.deepEqual(selectDotplotRows([a,b], 'manual', [pathwayOptionKey(a), pathwayOptionKey(b)]), [a]);
});

test('Enrichr uses natural logs, caps significance at 10 and safely excludes invalid Combined.Score', () => {
  const best = row('blue','a',0,Math.E**2);
  assert.equal(sizeValue(best),2);
  assert.equal(colorValue(best),10);
  assert.equal(colorValue(row('blue','x',Math.exp(-3))),3);
  assert.equal(sizeValue(row('blue','x',0.1,0.5)), Math.log(0.5));
  const invalid = [0,-1,NaN,Infinity].map(score => row('blue','invalid',0.01,score));
  assert.deepEqual(selectDotplotRows([best,...invalid,row('red','bad',NaN)],'top5'),[best]);
});

class Element {
  constructor(tag) {this.tag=tag; this.attrs={}; this.children=[]; this.style={}; this.textContent='';}
  setAttribute(key,value) {this.attrs[key]=value;}
  append(...nodes) {this.children.push(...nodes);}
  replaceChildren(...nodes) {this.children=nodes;}
}
const draw = (rows,modules) => {
  global.document = {createElementNS: (_,tag) => new Element(tag)};
  const target = new Element('div'); renderDotplot(target,rows,modules); delete global.document;
  return target;
};
const role = (svg,name) => svg.children.filter(n => n.attrs['data-role'] === name);

test('module order, original R colors and aligned strip survive; labels appear only beneath the strip', () => {
  const svg = draw([row('blue','GO_BP: Synapse (GO:1)',1,1),row('red','Synapse (GO:1)',0,100)], [{name:'red',color:'green'},{name:'blue',color:'#123456'},{name:'brown',color:'brown'}]).children[0];
  const tiles=role(svg,'module-color'), labels=role(svg,'module-label'), dots=role(svg,'enrichment-point');
  assert.deepEqual(labels.map(n=>n.textContent),['red','blue','brown']);
  assert.equal(tiles[0].attrs.fill,'#00FF00');
  assert.equal(tiles[1].attrs.fill,'#123456');
  for (let i=0;i<2;i++) assert(Math.abs(Number(tiles[i].attrs.x)+Number(tiles[i].attrs.width)/2 - Number(dots[i].attrs.cx)) < 1e-8);
  assert(labels.every(n=>n.attrs.transform.startsWith('rotate(-45')));
  assert.deepEqual(dots.map(n=>Number(n.attrs.r)).sort((a,b)=>a-b),[2.5,9]);
  assert.equal(dots[0].attrs.fill,palettes.magma[255]);
  const pathway=role(svg,'pathway-label')[0];
  assert.equal(pathway.attrs.fill,'#000'); assert.equal(pathway.attrs['font-weight'],'700');
  assert.equal(pathway.children.map(n=>n.textContent).join(' '),'Synapse');
  assert(!svg.children.some(n=>n.textContent==='Matched genes'));
  assert(svg.children.some(n=>n.textContent==='-log(adjusted P)'));
  assert(svg.children.some(n=>n.textContent==='log(Combined.Score)'));
});

test('clusterProfiler uses numeric GeneRatio and reversed viridis D for adjusted P', () => {
  const cp = (module,padj,geneRatio) => ({...row(module,'term',padj),source:'clusterProfiler',geneRatio});
  const svg=draw([cp('red',0.01,0.1),cp('blue',0.2,0.4)],[{name:'red',color:'red'},{name:'blue',color:'blue'}]).children[0];
  const dots=role(svg,'enrichment-point');
  assert.equal(dots[0].attrs.fill,palettes.viridis[0]);
  assert.equal(dots[1].attrs.fill,palettes.viridis[255]);
  assert.equal(dots[0].attrs.r,'2.5'); assert.equal(dots[1].attrs.r,'9');
  assert(svg.children.some(n=>n.textContent==='GeneRatio'));
  assert(svg.children.some(n=>n.textContent==='Adjusted P value'));
});

test('empty rows display a message and constant scores produce finite sizes and colors', () => {
  assert.match(draw([],[]).textContent,/No plottable/);
  const svg=draw([row('red','<script>text</script>',1,1)],[]).children[0];
  const dot=role(svg,'enrichment-point')[0];
  assert.equal(dot.attrs.r,'5.75');
  assert(!JSON.stringify(svg).includes('NaN'));
  assert(role(svg,'pathway-label')[0].children[0].textContent.includes('<script>text</script>'));
});

test('legend ticks are tidy and do not round plotting values', () => {
  assert.deepEqual(legendTicks(1.13,10,5),[2,4,6,8,10]);
  assert.deepEqual(legendTicks(-0.1,4.1,3),[0,2,4]);
  const sample=row('blue','Signal',0.0123456789,Math.exp(3.14159265));
  assert.equal(sizeValue(sample),3.14159265);
  assert.equal(colorValue(sample),-Math.log(sample.padj));
  for (const [min,max] of [[0.00013,0.00087],[-4.7,-1.2],[3,3]]) {
    const ticks=legendTicks(min,max);
    assert(ticks.length > 0 && ticks.length <= 6);
    assert(ticks.every(value=>value>=min && value<=max));
  }
});

test('Enrichr color legend uses clean reference ticks even with a single selected pathway', () => {
  const sample=row('blue','Selected pathway',Math.exp(-3.14159265),Math.exp(2.3456789));
  const svg=draw([sample],[{name:'blue',color:'blue'}]).children[0];
  assert.deepEqual(role(svg,'color-legend-tick').map(n=>n.textContent),['4','6','8','10']);
  assert(svg.children.some(n=>n.textContent==='-log(adjusted P)'));
  assert(svg.children.some(n=>n.textContent==='log(Combined.Score)'));
  const tooltip=role(svg,'enrichment-point')[0].children[0].textContent;
  assert(tooltip.includes(String(colorValue(sample))));
  assert(tooltip.includes(String(sizeValue(sample))));
});
test('Top 5 pools databases and ranks adjusted P rather than Combined.Score', () => {
  const rows=Array.from({length:6},(_,i)=>row('blue','term'+i,(i+1)/100,i===5?100000:1,i%2?'KEGG':'GO_BP'));
  assert.deepEqual(selectDotplotRows(rows,'top5').map(r=>r.pathway),['term0','term1','term2','term3','term4']);
});

test('manual pathways require adjusted P strictly below 0.05, independently of Combined.Score magnitude', () => {
  const rows=[row('blue','borderline',0.05,100000),row('blue','not significant',0.5,100000),row('blue','significant',0.049999,0.5),row('blue','zero log score',0.01,1),row('blue','invalid score',0.01,0),row('blue','invalid P',NaN,100)];
  assert.deepEqual(rows.filter(manualPathwayEligible).map(r=>r.pathway),['significant','zero log score']);
  assert.equal(sizeValue(rows[3]),0);
  assert.equal(sizeValue(rows[2]),Math.log(0.5));
  assert.deepEqual([rows[0],rows[1]].filter(manualPathwayEligible),[]);
  assert.equal(selectDotplotRows(rows.slice(0,2),'top5').length,2);
});
