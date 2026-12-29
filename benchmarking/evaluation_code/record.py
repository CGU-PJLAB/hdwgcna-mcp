"""Export one session from the isolated Goose DB (read-only). usage: record.py RUN SESSION_ID"""
import sqlite3,json,sys,subprocess,hashlib,os,re
T='/Users/USER/MCP_apps/goose_rerun';run,sid=sys.argv[1:3];L=f'{T}/logs/{run}'
c=sqlite3.connect(f'file:{T}/profile/data/sessions/sessions.db?mode=ro',uri=True);c.row_factory=sqlite3.Row
s=dict(c.execute('select * from sessions where id=?',(sid,)).fetchone())
u=[dict(r) for r in c.execute('select * from usage_ledger where session_id=? order by id',(sid,))]
m=[dict(r) for r in c.execute('select * from messages where session_id=? order by id',(sid,))]
json.dump({'session':s,'usage':u,'messages':m},open(L+'/session_full.json','w'),ensure_ascii=False)
ev=[json.loads(l) for l in open(L+'/events.jsonl')]
calls=[];res={}
for x in m:
    for b in json.loads(x['content_json']):
        if b.get('type')=='toolRequest': calls.append({'msg':x['id'],'id':b['id'],'t':x['created_timestamp'],'name':b['toolCall'].get('value',{}).get('name'),'args':b['toolCall'].get('value',{}).get('arguments'),'status':b['toolCall'].get('status')})
        if b.get('type')=='toolResponse':
            r=b['toolResult'];v=r.get('value') or {};res[b['id']]={'status':r.get('status'),'isError':v.get('isError') if isinstance(v,dict) else None,'error':r.get('error')}
for k in calls: k['result']=res.get(k['id'])
tools=set()
for x in m:
    for t in (json.loads(x['metadata_json'] or '{}').get('operations',{}).get('llm',{}) or {}).get('advertised_tools',[]): tools.add(t)
S=lambda k:sum(r[k] or 0 for r in u)
o={'run':run,'session_id':sid,'provider':s['provider_name'],'model':json.loads(s['model_config_json']),'mode':s['goose_mode'],'working_dir':s['working_dir'],'extensions':json.loads(s['extension_data']),
 'advertised_tools':sorted(tools),'requests':len(u),'first_request_input':u[0]['input_tokens'] if u else None,'input':S('input_tokens'),'output':S('output_tokens'),'total':S('total_tokens'),'cache_read':S('cache_read_tokens'),'cost':S('cost'),'compactions':S('is_compaction'),
 'tool_calls':calls,'n_tool_calls':len(calls),'n_tool_errors':sum(1 for k in calls if not k['result'] or k['result']['status']!='success' or k['result']['isError']),
 'followups':[e for e in ev if str(e.get('kind','')).startswith('followup')],'started':ev[0]['t'],'ended':ev[-1]['t'],'last_event':ev[-1]['ev']}
sh=lambda *a:subprocess.run(a,capture_output=True,text=True).stdout.strip()
o['versions']={'goose':'1.52.0','docker':sh('/usr/local/bin/docker','version','--format','{{.Server.Version}}'),'app_image':sh('/usr/local/bin/docker','image','inspect','--format','{{.Id}}','sinnn90/hdwgcna-mcp-app:1.0.0'),'baseline_image':sh('/usr/local/bin/docker','image','inspect','--format','{{.Id}}','hdwgcna-baseline:0.1.2')}
st=None;by={}
sends=[(e['t'],e['stage']) for e in ev if e['ev']=='send']; ends=[(e['t'],e['stage']) for e in ev if e['ev'] in('turn_end','fail')]
import datetime as D
P=lambda t:D.datetime.fromisoformat(t.replace('Z','+00:00')).timestamp()
for t,g in sends: by.setdefault(g,{'start':P(t)})
for t,g in ends: by[g]['end']=P(t)
gs=sorted(by)
for i,g in enumerate(gs):
    lo=by[g]['start']-5;hi=by[gs[i+1]]['start']-5 if i+1<len(gs) else 9e18
    q=[r for r in u if lo<=r['created_timestamp']<hi]; by[g].update(minutes=round((by[g].get('end',by[g]['start'])-by[g]['start'])/60,1),requests=len(q),total_tokens=sum(r['total_tokens'] or 0 for r in q),cost=sum(r['cost'] or 0 for r in q))
o['stages']=by
json.dump(o,open(L+'/record.json','w'),ensure_ascii=False,indent=1)
print(json.dumps({k:v for k,v in o.items() if k not in('tool_calls','advertised_tools','extensions')},indent=1)); print('tools',len(tools),[t for t in tools if not t.startswith('hdwgcnaapp__')]); print([k['name'].split('__')[-1]+('' if k['result'] and k['result']['status']=='success' and not k['result']['isError'] else ' !ERR') for k in calls])
