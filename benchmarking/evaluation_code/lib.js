const {chromium}=require('playwright-core');const {execFileSync}=require('child_process');const fs=require('fs');
const T='/Users/USER/MCP_apps/goose_rerun',DB=T+'/profile/data/sessions/sessions.db';
const log=(r,e)=>{const l=JSON.stringify({t:new Date().toISOString(),...e});fs.appendFileSync(`${T}/logs/${r}/events.jsonl`,l+'\n');console.log(l.slice(0,400))};
const sql=q=>execFileSync('/usr/bin/sqlite3',['-readonly','-json',DB,q],{maxBuffer:1e8}).toString().trim();
const rows=q=>{for(let i=0;i<5;i++){try{const s=sql(q);return s?JSON.parse(s):[]}catch(e){if(i==4)throw e;Atomics.wait(new Int32Array(new SharedArrayBuffer(4)),0,0,1000)}}};
async function connect(){const b=await chromium.connectOverCDP('http://127.0.0.1:9333');return b.contexts()[0].pages()[0]}
async function newSession(p){await p.getByRole('button',{name:'新交談'}).first().click();await p.waitForTimeout(3000)}
const busy=p=>p.locator('button[aria-label=Stop]').count();
const lastId=()=>(rows('select max(id) m from messages')[0]||{}).m||0;
async function send(p,text){const before=lastId();await p.locator('[data-testid=chat-input]').last().fill(text);await p.locator('[data-testid=chat-input]').last().press('Enter');
 for(let i=0;i<60;i++){await p.waitForTimeout(1000);if(lastId()>before)return before}throw Error('message not recorded')}
async function idle(p,limitMs=7200e3){let quiet=0,last=lastId(),t=Date.now();for(;;){await p.waitForTimeout(2000);const m=lastId();if(m!=last){last=m;t=Date.now()}
 if(await busy(p))quiet=0;else if(++quiet>=4)return true;if(Date.now()-t>limitMs)return false}}
module.exports={T,log,rows,connect,newSession,send,idle,busy,lastId};
