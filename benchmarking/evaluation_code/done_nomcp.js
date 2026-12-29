// Presence check for no-MCP runs, whose file names are free. Never checks correctness.
// v2: files in other folders that the run itself made under outputs/ (another run_id) also count. Older ones are swept away before each run.
const fs=require('fs'),path=require('path');
const walk=d=>fs.existsSync(d)?fs.readdirSync(d,{withFileTypes:true}).flatMap(e=>e.isDirectory()?walk(path.join(d,e.name)):[path.join(d,e.name)]):[];
const others=o=>{const p=path.dirname(o);return fs.existsSync(p)?fs.readdirSync(p,{withFileTypes:true}).filter(e=>e.isDirectory()&&e.name!==path.basename(o)).map(e=>path.join(p,e.name)):[]};
const done=(o,s,since)=>{const fresh=x=>!x.endsWith('.DS_Store')&&fs.statSync(x).mtimeMs>=since-2000,g=others(o).flatMap(walk).filter(fresh),f=walk(o).filter(fresh).concat(g),has=r=>f.some(x=>r.test(x)),miss=[];
if(s==1){if(!f.some(x=>x.includes('/dataset_inspection/'))&&!g.some(x=>/\.(csv|tsv|txt|md|json)$/i.test(x)))miss.push('dataset_inspection files')}
else{if(!has(/\.(csv|tsv|txt|xlsx|json)$/i))miss.push('table');if(!has(/\.(png|pdf)$/i))miss.push('plot');if(s==5&&!has(/\.(rds|qs|rda|rdata)$/i))miss.push('final object')}
return miss};
// before a run: move leftovers out of outputs/, so that no run can read another run's files
done.sweep=(o,held)=>others(o).map(d=>{fs.mkdirSync(held,{recursive:true});const t=path.join(held,`${path.basename(d)}_${Date.now()}`);fs.renameSync(d,t);return t});
// after a run: put its other folders inside its own folder, where the checker and the archive find them
done.collect=o=>others(o).map(d=>{const n=walk(d).filter(x=>!x.endsWith('.DS_Store')).length,t=path.join(o,'_other_output_folders');fs.mkdirSync(t,{recursive:true});fs.renameSync(d,path.join(t,path.basename(d)));return{folder:path.basename(d),files:n}});
module.exports=done;
