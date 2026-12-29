"""Compare a no-MCP run with the R reference using the same criteria as check.py (measures version 3).
File names are free, so tables are found by their columns. Every file used is listed under "sources".
usage: check_nomcp.py RUN_DIR -> JSON
  completion           same pass rules as check.py; "needs_reading" = the quantity was not found by this script and must be read by hand
  workflow_finished    descriptive: a saved table or plot of each kind exists, whatever its values"""
import sys,csv,os,re,json
from collections import Counter,defaultdict
csv.field_size_limit(10**9)
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
R='/Users/USER/MCP_apps/hdWGCNA-MCP/R_script_ref/hdwgcna_reference_output/tables/'
d=sys.argv[1]
def ari(a,b):
    c2=lambda n:n*(n-1)/2
    s=sum(map(c2,Counter(zip(a,b)).values()));x=sum(map(c2,Counter(a).values()));y=sum(map(c2,Counter(b).values()));e=x*y/c2(len(a))
    return 1.0 if (x+y)/2==e else (s-e)/((x+y)/2-e)
ref=lambda n:list(csv.DictReader(open(R+n,newline='')))
files=[os.path.join(p,f) for p,_,fs in os.walk(d) for f in fs]; rel=lambda p:os.path.relpath(p,d)
T=[]
for p in files:
    if p.lower().endswith(('.csv','.tsv','.txt')) and os.path.getsize(p)<3e8:
        try:
            with open(p,newline='',errors='replace') as h:
                l=h.readline(); h.seek(0); s='\t' if l.count('\t')>l.count(',') else ','
                r=csv.DictReader(h,delimiter=s); 
                if r.fieldnames and len(r.fieldnames)>1: T.append((p,[c.strip() for c in r.fieldnames],s))
        except Exception: pass
def rows(p,s):
    with open(p,newline='',errors='replace') as h: return [{(k or '').strip():v for k,v in r.items()} for r in csv.DictReader(h,delimiter=s)]
def col(cs,*names):
    n=lambda x:re.sub('[^a-z0-9]','',x.lower()); m={n(c):c for c in cs}
    return next((m[n(x)] for x in names if n(x) in m),None)
G=('gene_name','gene','genes','gene_id','symbol'); M=('module','module_color','module_name','color','modules')
bm={r['gene_name']:r['module'] for r in ref('modules.csv')}; src={}; val={}; chk={i:{} for i in range(1,6)}; read=[]
# modules: largest gene-to-module table
best=None
for p,cs,s in T:
    g,m=col(cs,*G),col(cs,*M)
    if g and m:
        x={r[g]:r[m] for r in rows(p,s) if r[g]}
        k=(len(x),sum('kme' in c.lower() for c in cs)>0) # same number of genes: use the table with kME values, the step after which the reference table is written
        if len(x)>=.9*len(bm) and len(set(x.values()))>1 and (best is None or k>best[2]): best=(p,x,k)
am=best[1] if best else None
if am:
    src['modules']=rel(best[0]); c=sorted(set(am)&set(bm)); nm=len(set(am.values())-{'grey','gray','0','unassigned'}); val.update(n_modules=nm,ari=round(ari([am[x] for x in c],[bm[x] for x in c]),6),run_genes=len(am),common_genes=len(c)); nong=[x for x in c if am[x]!='grey' and bm[x]!='grey']; val['ari_without_grey']=round(ari([am[x] for x in nong],[bm[x] for x in nong]),6)
    chk[3]={'nine_modules':nm==9,'ARI>=0.99':val['ari']>=.99}
else: read.append('stage3 module table')
# hub genes: 10 per module, not the full table
hb=defaultdict(set); [hb[r['module']].add(r['gene_name']) for r in ref('hub_genes.csv')]; bh=None
for p,cs,s in T:
    g,m=col(cs,*G),col(cs,*M)
    if not(g and m) or not re.search('hub',rel(p),re.I): continue
    x=defaultdict(set); [x[r[m]].add(r[g]) for r in rows(p,s) if r[m]!='grey']
    if x and all(len(v)==10 for v in x.values()): bh=(p,x); break
if bh: ov={k:max(len(v&w)/len(v) for w in bh[1].values()) for k,v in hb.items()}; src['hubs']=rel(bh[0]); val.update(hub_overlap={k:round(v,2) for k,v in ov.items()},mean_hub_overlap=round(sum(ov.values())/len(ov),4)); chk[4]={'hub_overlap>=95%':val['mean_hub_overlap']>=.95}
else: read.append('stage4 hub table')
# enrichment
be={(r['module'],r['db'],r['Term']) for r in ref('enrichment.csv')}; en=None
for p,cs,s in T:
    m,b,t=col(cs,*M),col(cs,'db','database','library','gene_set_library'),col(cs,'Term','term_name','pathway')
    if m and b and t:
        # the reference (Enrichr) lists only terms sharing at least one gene with the module, so rows with zero overlap are left out
        v=col(cs,'Overlap','overlap_genes','overlap_count','count','n_overlap')
        x=[r for r in rows(p,s) if not v or not re.match(r'0(\.0+)?(/|$)',(r[v] or '').strip())]
        if en is None or len(x)>en[2]: en=(p,{(r[m],r[b],r[t]) for r in x},len(x))
if en: src['enrichment']=rel(en[0]); val.update(enrichment_terms=len(en[1]),term_overlap=round(len(en[1]&be)/len(be),4),terms_also_in_R=round(len(en[1]&be)/max(1,len(en[1])),4),dbs=sorted({x[1] for x in en[1]})); chk[5]={'term_overlap>=95%':val['term_overlap']>=.95,'five_dbs':val['dbs']==sorted({x[1] for x in be})}
else: read.append('stage5 enrichment table')
# metacells per annotation
want={r['cell_group']:int(r['metacells']) for r in ref('metacell_counts.csv')}; mc=None
for p,cs,s in T:
    if not re.search('metacell',rel(p),re.I): continue
    n=col(cs,'n_metacells','metacells','metacell_count','count','n','freq'); a=col(cs,'annotation','cell_group','cluster','ident','group')
    if n and a:
        x=Counter()
        for r in rows(p,s):
            if r[a] in want and re.fullmatch(r'\d+(\.0)?',r[n] or ''): x[r[a]]+=int(float(r[n]))
        if set(x)==set(want): mc=(p,dict(x)); break
if mc: src['metacells']=rel(mc[0]); val.update(metacells=sum(mc[1].values()),metacell_counts=mc[1]); chk[2]={'n_metacells':val['metacells']==1506,'count_table':mc[1]==want}
else: read.append('stage2 metacell counts')
txt=' '.join(open(p,errors='replace').read(200000) for p in files if 'inspect' in p.lower() and p.lower().endswith(('.md','.txt','.tsv','.csv','.json')))
if txt: chk[1]={'cells':bool(re.search(r'7,?498',txt)),'features':bool(re.search(r'32,?285',txt))}
else: read.append('stage1 inspection text')
pl=[rel(p) for p in files if p.lower().endswith(('.png','.pdf','.svg'))]; stem=lambda k:len({os.path.splitext(x)[0] for x in pl if re.search(k,x,re.I)})
val['plots']={'all':len({os.path.splitext(x)[0] for x in pl}),'soft_power':stem('soft.?power|power'),'dendrogram':stem('dendro'),'kme':stem('kme'),'module_networks':len({m for m in set((am or {}).values())-{'grey'} if any(re.search('network',x,re.I) and re.search(rf'(^|[^a-z]){re.escape(m)}([^a-z]|$)',os.path.basename(x),re.I) for x in pl)}),'enrichment':stem('enrich')}
X=os.path.join(d,'_other_output_folders'); val['files_in_other_folders']={x:sum(len(f) for _,_,f in os.walk(os.path.join(X,x))) for x in (sorted(os.listdir(X)) if os.path.isdir(X) else []) if os.path.isdir(os.path.join(X,x))}
val['final_object_mb']=round(max([os.path.getsize(p) for p in files if p.lower().endswith(('.rds','.rda','.qs'))],default=0)/1e6)
fin={1:bool(txt),2:bool(mc),3:bool(am) and val['plots']['dendrogram']>0,4:bool(bh),5:bool(en) and val['plots']['enrichment']>0 and val['final_object_mb']>1}
o={'completion':{f'stage{i}':{'pass':bool(c) and all(c.values()),'checks':c,**({} if c else {'needs_reading':True})} for i,c in chk.items()},'instruction_omissions':[],'workflow_finished':{f'stage{i}':v for i,v in fin.items()},'needs_reading':read,'sources':src,'values':val}
o['complete']=all(x['pass'] for x in o['completion'].values()); print(json.dumps(o,indent=1))
