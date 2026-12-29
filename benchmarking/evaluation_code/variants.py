"""Prompt variants P1-P5. P1 = S2b baseline (via prompts.py); P2-P5 verbatim from S4 (GPT sheet), paths normalised.
Writes prompts/variants.json with {DATA} and {OUT} placeholders and reports any difference between the six S4 sheets."""
import openpyxl,re,json,subprocess,os,hashlib
T='/Users/USER/MCP_apps/goose_rerun'; os.makedirs(T+'/prompts',exist_ok=True)
subprocess.run(['python3','-I',T+'/scripts/prompts.py','{OUT}','{DATA}',T+'/prompts/_p1.json'],check=True,capture_output=True)
p1=json.load(open(T+'/prompts/_p1.json')); common=p1[0][1]; V={'P1':[q[1] for q in p1[1:]]}
w=openpyxl.load_workbook('/Users/USER/MCP_apps/hdWGCNA-MCP_paper/hdwgcna-mcp-app-supplementary/Supplementary_Table_S4_prompt variants.xlsx',data_only=True)
def norm(t):
    t=t.replace('\r','').strip()
    if t[0] in '"“' and t[-1] in '"”': t=t[1:-1].strip()
    t=t.replace('/Users/USER/MCP_apps/singlecell-test/data/GSE208081_MHb_neuronmap.rds','{DATA}')
    return re.sub(r'/Users/USER/MCP_apps/outputs/[A-Za-z0-9_.-]+','{OUT}',t)
S={}
for s in w.worksheets[2:]:
    for r in s.iter_rows(min_row=3,values_only=True):
        if r[0] and str(r[0]).startswith('run_') and r[3]: S.setdefault((r[1],r[2][0]),{})[s.title]=norm(r[3])
ws=lambda t:re.sub(r'\s+',' ',t).strip()
for (v,g),d in sorted(S.items()):
    ref=d['GPT-6.2-Sol']; diff=[m for m,t in d.items() if ws(t)!=ws(ref)]
    if diff: 
        print('DIFF',v,g,diff)
        for m in diff:
            a,b=ws(ref),ws(d[m]); i=next((k for k,(x,y) in enumerate(zip(a,b)) if x!=y),min(len(a),len(b))); print('   ',m,'| ref:',a[max(0,i-30):i+90],'| this:',b[max(0,i-30):i+90],len(a),len(b))
    if v!='P1': V.setdefault(v,[None]*5)[int(g)-1]=ref
for g in range(5): print('P1',g+1,'same as S2b' if ws(S[('P1',str(g+1))]['GPT-6.2-Sol'])==ws(V['P1'][g]) else 'differs from S2b')
assert all(len(x)==5 and all(x) for x in V.values()) and len(V)==5
bad=[(v,i+1) for v,x in V.items() for i,t in enumerate(x) if '/Users/' in t]; assert not bad,bad
json.dump({'common':common,'variants':V},open(T+'/prompts/variants.json','w'),ensure_ascii=False,indent=1)
print({v:[(('{DATA}' in t)*'D'+('{OUT}' in t)*'O') or '-' for t in x] for v,x in V.items()}, hashlib.sha256(open(T+'/prompts/variants.json','rb').read()).hexdigest())
