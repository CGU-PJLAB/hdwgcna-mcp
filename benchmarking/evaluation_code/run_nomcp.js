// Same loop and follow-up rules as run_nl.js; stage numbers start at 1 because no-MCP runs get no common instructions.
const L=require('./lib'),done=require('./done_nomcp'),fs=require('fs');const run=process.argv[2],out=`${L.T}/nomcp/outputs/${run}`;
const P=JSON.parse(fs.readFileSync(`${L.T}/logs/${run}/prompts.json`));
const FP='Follow the parameters indicated above to perform this stage.',CO='Continue this stage.';
const swept=done.sweep(out,`${L.T}/held_files`);if(swept.length)L.log(run,{ev:'swept_before_start',swept});
process.on('exit',()=>{try{const x=done.collect(out);if(x.length)L.log(run,{ev:'other_output_folders',folders:x})}catch(e){L.log(run,{ev:'collect_error',e:String(e)})}});
(async()=>{const p=await L.connect();await L.newSession(p);let sid;
for(let i=0;i<P.length;i++){const s=i+1,t0=Date.now();L.log(run,{ev:'send',stage:s,kind:'prompt'});await L.send(p,P[i][1]);
 sid=sid||L.rows('select id from sessions order by rowid desc limit 1')[0].id;let fp=0,co=0;
 for(;;){if(!await L.idle(p)){L.log(run,{ev:'fail',stage:s,why:'2h without progress',sid});process.exit(2)}
  const miss=done(out,s,t0);const last=L.rows(`select content_json c from messages where session_id='${sid}' and role='assistant' order by id desc limit 1`)[0];
  const txt=last?JSON.parse(last.c).filter(x=>x.type=='text').map(x=>x.text).join(' ').slice(-600):'';
  L.log(run,{ev:'turn_end',stage:s,sid,miss,tail:txt});if(!miss.length)break;
  if(/\?/.test(txt)&&fp<1){fp++;L.log(run,{ev:'send',stage:s,kind:'followup_params'});await L.send(p,FP)}
  else if(co<3){co++;L.log(run,{ev:'send',stage:s,kind:'followup_continue'});await L.send(p,CO)}
  else{L.log(run,{ev:'fail',stage:s,why:'follow-ups used up',miss,sid});process.exit(2)}}
}L.log(run,{ev:'done',sid});process.exit(0)})().catch(e=>{L.log(run,{ev:'script_error',e:String(e)});process.exit(1)})
