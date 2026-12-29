"""polling.py: requests a model made only to check on a running job.
A request is a polling request when every tool call in it is get_hdwgcna_app_step_status (MCP), or a shell command that only waits or looks at a running job (no-MCP).
Tokens = usage row of that request (whole resent context). Returns [(time, tokens, cost)] ."""
import json,re,bisect
W=re.compile(r'(^|[;&|\s])(sleep\s+\d|pgrep|ps\s+(aux|-ef)|jobs\b)')
def polls(s):
    U=sorted(s['usage'],key=lambda u:(u['created_timestamp'],u['id'])); seq=[]; 
    for m in s['messages']:
        c=json.loads(m['content_json'])
        if m['role']!='assistant': continue
        q=[x['toolCall'].get('value') or {} for x in c if x['type']=='toolRequest']
        if q: seq.append((m['created_timestamp'],q))
    o=[];used=set()
    for t,q in seq:
        def p(v):
            n=str(v.get('name',''))
            if 'get_hdwgcna_app_step_status' in n: return True
            cmd=str((v.get('arguments') or {}).get('command','')); return n.endswith('docker_shell') and bool(W.search(cmd)) and 'Rscript' not in cmd
        if not all(map(p,q)): continue
        k=min((abs(u['created_timestamp']-t),i) for i,u in enumerate(U) if i not in used)[1]; used.add(k); o.append((t,U[k]['total_tokens'] or 0,U[k]['cost'] or 0,abs(U[k]['created_timestamp']-t)))
    return o
