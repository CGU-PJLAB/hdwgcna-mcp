"""Extract the exact S2b natural-language prompts; replace only dataset and output paths."""
import zipfile,sys,json,re
import xml.etree.ElementTree as E
T='/Users/USER/MCP_apps/goose_rerun'
out=sys.argv[1]; data=sys.argv[2]; dst=sys.argv[3]
z=zipfile.ZipFile('/Users/USER/MCP_apps/hdWGCNA-MCP_paper/hdwgcna-mcp-app-supplementary/Supplementary_Table_S2 Model evaluation.xlsx')
X=lambda e:''.join(t.text or '' for t in e.iter() if t.tag.endswith('}t'))
ss=[X(s) for s in E.fromstring(z.read('xl/sharedStrings.xml'))] if 'xl/sharedStrings.xml' in z.namelist() else []
p=[]
for r in E.fromstring(z.read('xl/worksheets/sheet2.xml')).iter():
    if not r.tag.endswith('}row'): continue
    o=[]
    for c in r:
        v=next((x.text for x in c if x.tag.endswith('}v')),None); o.append(ss[int(v)] if c.get('t')=='s' and v else (v or X(c)))
    if o and o[0]=='Natural-language mode':
        t=o[2].strip(); assert t[0] in '"“' and t[-1] in '"”',t; p.append([o[1],t[1:-1].strip()])
assert len(p)==6,len(p)
OD='/Users/USER/MCP_apps/singlecell-test/data/GSE208081_MHb_neuronmap.rds'; OO='/Users/USER/MCP_apps/outputs/11_20_mcptools_token_test1'
for q in p: q[1]=q[1].replace(OD,data).replace(OO,out)
assert not any('MCP_apps/outputs' in q[1] or 'singlecell-test' in q[1] and 'nomcp' not in q[1] for q in p)
json.dump(p,open(dst,'w'),ensure_ascii=False,indent=1); print([(a,len(b)) for a,b in p])
