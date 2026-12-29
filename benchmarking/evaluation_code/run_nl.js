const L=require('./lib'),done=require('./done'),fs=require('fs');const run=process.argv[2],out=`${L.T}/workspace/${run}`;
const P=JSON.parse(fs.readFileSync(`${L.T}/logs/${run}/prompts.json`));
const FP='Follow the parameters indicated above to perform this stage.',CO='Continue this stage.';
(async()=>{const p=await L.connect();await L.newSession(p);let sid;
for(let s=0;s<P.length;s++){L.log(run,{ev:'send',stage:s,kind:'prompt'});await L.send(p,P[s][1]);
 sid=sid||L.rows('select id from sessions order by rowid desc limit 1')[0].id;let fp=0,co=0;
 for(;;){if(!await L.idle(p)){L.log(run,{ev:'fail',stage:s,why:'2h without progress',sid});process.exit(2)}
  const miss=s?done(out,s,9):[];const last=L.rows(`select content_json c from messages where session_id='${sid}' and role='assistant' order by id desc limit 1`)[0];
  const txt=last?JSON.parse(last.c).filter(x=>x.type=='text').map(x=>x.text).join(' ').slice(-600):'';
  L.log(run,{ev:'turn_end',stage:s,sid,miss,tail:txt});if(!miss.length)break;
  if(/\?/.test(txt)&&fp<1){fp++;L.log(run,{ev:'send',stage:s,kind:'followup_params'});await L.send(p,FP)}
  else if(co<3){co++;L.log(run,{ev:'send',stage:s,kind:'followup_continue'});await L.send(p,CO)}
  else{L.log(run,{ev:'fail',stage:s,why:'follow-ups used up',miss,sid});process.exit(2)}}
}L.log(run,{ev:'done',sid});process.exit(0)})().catch(e=>{L.log(run,{ev:'script_error',e:String(e)});process.exit(1)})
