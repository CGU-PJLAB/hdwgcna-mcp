const {test}=require('node:test');
const assert=require('node:assert/strict');
const fs=require('node:fs');
const ts=require('typescript');
const moduleObject={exports:{}};
new Function('exports',ts.transpileModule(fs.readFileSync(__dirname+'/src/module-genes.ts','utf8'),{compilerOptions:{module:ts.ModuleKind.CommonJS,target:ts.ScriptTarget.ES2022}}).outputText)(moduleObject.exports);
const {genePage}=moduleObject.exports;
test('all genes remain reachable with pagination, search and numeric sorting',()=>{
 const rows=Array.from({length:25},(_,i)=>({gene:'Gene'+i,kme:i/100}));
 assert.deepEqual(genePage(rows,'',true,0,10).rows.map(r=>r.gene),Array.from({length:10},(_,i)=>'Gene'+(24-i)));
 assert.equal(genePage(rows,'',true,2,10).rows.length,5);
 assert.equal(genePage(rows,' Gene2 ',true,2,10).total,6);
 assert.equal(genePage(rows,'Gene2',true,2,10).page,0);
 assert.equal(genePage(rows,'',false,0,10).rows[0].gene,'Gene0');
 assert.equal(genePage(rows,'no match',true,0,10).total,0);
 assert.equal(rows[0].gene,'Gene0');
});
test('missing kME stays last in either direction and raw values are preserved',()=>{
 const rows=[{gene:'Missing',kme:null},{gene:'B',kme:-0.123456789},{gene:'A',kme:0.87654321}];
 for(const desc of [true,false]) assert.equal(genePage(rows,'',desc,0,10).rows.at(-1).gene,'Missing');
 assert.equal(genePage(rows,'A',true,0,10).rows[0].kme,0.87654321);
});
