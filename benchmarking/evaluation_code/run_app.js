// App mode: open the App by prompt, then click the real App UI inside the Goose Desktop window.
const L=require('./lib'),done=require('./done'),fs=require('fs');const run=process.argv[2],out=`${L.T}/workspace/${run}`,data=process.argv[3]||`${L.T}/workspace/GSE208081_MHb_neuronmap.rds`;
(async()=>{const p=await L.connect();const n0=L.rows('select count(*) n from sessions')[0].n;await L.newSession(p);let sid,F;
const frame=()=>p.frames().find(f=>f.url().includes('mcp-app-guest'));
const reveal=async e=>{ // click the result tab, then open collapsed sections by their headers, as a user would
 const tp=e.locator('xpath=ancestor::*[@role="tabpanel" and @hidden]').first();if(await tp.count()){const tab=await tp.getAttribute('aria-labelledby');await F.locator('#'+tab).click({timeout:10000});L.log(run,{ev:'open_tab',id:tab});await p.waitForTimeout(300)}
 for(let k=0;k<4;k++){const d=e.locator('xpath=ancestor::details[not(@open)]').first();if(!await d.count())break;const h=d.locator('summary').first(),name=(await h.innerText()).slice(0,60);await h.click({timeout:10000});L.log(run,{ev:'open_section',name});await p.waitForTimeout(300)}};
const val=async(id,v)=>{const e=F.locator('#'+id);await reveal(e);const tag=await e.evaluate(x=>x.tagName);if(tag=='SELECT')await e.selectOption(await e.evaluate((x,v)=>[...x.options].find(o=>o.value==v||o.text.trim()==v)?.value??('NOT_FOUND:'+v),v));else{await e.fill(String(v));await e.press('Tab')}const got=await e.inputValue();if(String(got)!=String(v)&&tag!='SELECT')throw Error(`${id}: wanted ${v}, got ${got}`);L.log(run,{ev:'set',id,value:got})};
const click=async id=>{L.log(run,{ev:'click',id});await F.locator('#'+id).click({timeout:30000})};
const boxes=async(sel,want)=>{await reveal(F.locator(sel).first());const n=await F.locator(sel).count();const got=[];for(let i=0;i<n;i++){const b=F.locator(sel).nth(i),v=await b.inputValue();if(await b.isChecked()!==want.includes(v))await b.setChecked(want.includes(v));if(await b.isChecked())got.push(v)}L.log(run,{ev:'checked',sel,got});if(got.sort().join()!=[...want].sort().join())throw Error('checkboxes '+sel+' '+got)};
const busyApp=()=>F.locator('.shell').getAttribute('aria-busy');
const settled=async(id,ms=7200e3)=>{for(let k=0;k<20&&await busyApp()!='true';k++)await p.waitForTimeout(250);const t=Date.now();while(await busyApp()=='true'){if(Date.now()-t>ms)throw Error('App still busy: '+id);await p.waitForTimeout(1000)}
 const b=F.locator('#'+id);for(let k=0;k<10;k++){if(await b.isVisible()&&await b.isEnabled())return;await p.waitForTimeout(1000)}throw Error('App step ended without enabling '+id+': '+JSON.stringify(await alerts()))};
const alerts=()=>F.evaluate(()=>[...document.querySelectorAll('[role=alert],.error,.toast')].filter(e=>e.offsetParent).map(e=>e.innerText.slice(0,300))).catch(()=>[]);
const recs=()=>L.rows(`select id,content_json c from messages where session_id='${sid}' and role='user' and content_json like '%[hdWGCNA App completion record]%'`).filter(r=>JSON.parse(r.c).some(b=>b.type=='text'&&(b.text||'').includes('[hdWGCNA App completion record]'))).map(r=>r.id);
const turnEnd=async(s,uiAt,rec)=>{const ok=await L.idle(p);const miss=s?done(out,s,1):[];L.log(run,{ev:'turn_end',stage:s,sid,ui_done:uiAt,miss,completion_record_sent:rec,alerts:await alerts()});await p.screenshot({path:`${L.T}/logs/${run}/stage${s}.png`});if(!ok)throw Error('model idle timeout')};
// The App sends its completion record when Next is clicked; wait until the model has answered it before the next stage.
const next=async(s,id)=>{const uiAt=now(),n=recs().length;await click(id);let r;for(let k=0;k<60&&!(r=recs()[n]);k++)await p.waitForTimeout(1000);
 if(r){const q=()=>L.rows(`select count(*) n from messages where session_id='${sid}' and role='assistant' and id>${r}`)[0].n;for(let k=0;k<1800&&!q();k++)await p.waitForTimeout(1000);if(!q())throw Error('no reply to completion record')}
 await turnEnd(s,uiAt,!!r)};
const now=()=>new Date().toISOString();
L.log(run,{ev:'send',stage:0,kind:'prompt'});await L.send(p,'Open hdwgcna APP');sid=L.rows('select id from sessions order by rowid desc limit 1')[0].id;if(L.rows('select count(*) n from sessions')[0].n!=n0+1)throw Error('not a new session');
await L.idle(p);for(let i=0;i<30&&!frame();i++)await p.waitForTimeout(1000);F=frame();if(!F)throw Error('App frame not found');await F.locator('#rds').waitFor({timeout:60000});await turnEnd(0,now(),null);
L.log(run,{ev:'send',stage:1,kind:'ui'});await val('rds',data);await val('output',out);await click('preview');await settled('next-prepare');await next(1,'next-prepare');
L.log(run,{ev:'send',stage:2,kind:'ui'});await val('annotation-column','cell_type');await p.waitForTimeout(500);await val('cell-group','MHb-Neuron');await boxes('#metacell-group-by-options input',['Sample','Group','cell_type','annotation']);
for(const [k,v] of [['metacell-ident-group','annotation'],['metacell-k',25],['max-shared',15],['min-cells',25],['target-metacells',100],['assay','RNA'],['reduction','harmony'],['gene-select','fraction'],['fraction',0.05],['sample-column','Sample'],['condition-column','Group']])await val(k,v);
await click('run-prepare');await settled('next-network');await next(2,'next-network');
L.log(run,{ev:'send',stage:3,kind:'ui'});await val('network-type','signed');await val('r2-threshold',0.8);await click('run-soft-power');await settled('run-network');
for(const [k,v] of [['power-mode','manual'],['soft-power',7],['tom-type','signed'],['cor-type','pearson'],['min-module-size',50],['merge-cut-height',0.2]])await val(k,v);
await click('run-network');await settled('next-modules');await next(3,'next-modules');
L.log(run,{ev:'send',stage:4,kind:'ui'});for(const [k,v] of [['module-umap-reduction','neuron_umap'],['score-method','UCell'],['score-genes',25],['n-other',5],['edge-prop',0.75],['n-hubs',10],['umap-edge-prop',0.05],['umap-label-hubs',5]])await val(k,v);
await click('run-modules');await settled('next-downstream');await next(4,'next-downstream');
L.log(run,{ev:'send',stage:5,kind:'ui'});await F.locator('#explore-module-select:enabled').waitFor({timeout:600000});const pdfs=()=>+require('child_process').execSync(`find '${out}/plots' -name '*.pdf' | wc -l`).toString().trim();
const mods=await F.evaluate(()=>[...document.getElementById('explore-module-select').options].map(o=>o.value).filter(v=>v&&v!='grey'));L.log(run,{ev:'modules',mods});
for(let k=0;k<mods.length;k++){await val('explore-module-select',mods[k]);await p.waitForTimeout(1000);while(await busyApp()=='true')await p.waitForTimeout(500);await val('module-network-inner',10);await val('module-network-outer',15);
 await click('update-module-network');await settled('update-module-network');for(let i=0;i<20&&pdfs()<k+1;i++)await p.waitForTimeout(1000);if(pdfs()<k+1)throw Error('no network plot for '+mods[k]+': '+JSON.stringify(await alerts()));L.log(run,{ev:'network_done',module:mods[k],pdfs:pdfs()})}
const dbSel=await F.evaluate(()=>{const e=[...document.querySelectorAll('input[type=checkbox]')].find(x=>x.value=='KEGG_2019_Mouse'||x.closest('label')?.innerText.includes('KEGG_2019_Mouse'));let n=e;while(n&&!n.id)n=n.parentElement;return n?.id});
await boxes(`#${dbSel} input[type=checkbox]`,['GO_Biological_Process_2021','GO_Cellular_Component_2021','GO_Molecular_Function_2021','WikiPathways_2019_Mouse','KEGG_2019_Mouse']);
if(await F.locator('#enrichr-dbs').getAttribute('open')!=null)await F.locator('#enrichr-dbs-summary').click();
await val('enrichr-max-genes',100);await val('enrichr-n-terms',10);await click('run-downstream');await settled('next-review');await next(5,'next-review');await p.waitForTimeout(2000);await p.screenshot({path:`${L.T}/logs/${run}/review.png`});
L.log(run,{ev:'done',sid});process.exit(0)})().catch(async e=>{L.log(run,{ev:'script_error',e:String(e).slice(0,600)});try{const p=await L.connect();await p.screenshot({path:`${L.T}/logs/${run}/error.png`,timeout:10000})}catch(_){}process.exit(1)});
