"""Compare one run with the R reference.
usage: check.py RUN_DIR MODE(nl|app) -> JSON"""
import sys,json,csv,os,glob
from collections import Counter,defaultdict
R='/Users/USER/MCP_apps/hdWGCNA-MCP/R_script_ref/hdwgcna_reference_output/tables/'
d,mode=sys.argv[1:3]
rd=lambda p:list(csv.DictReader(open(p,newline='')))
J=lambda n:json.load(open(f'{d}/results/{n}_result.json'))['summary']
def ari(a,b):
    c2=lambda n:n*(n-1)/2
    s=sum(map(c2,Counter(zip(a,b)).values()));x=sum(map(c2,Counter(a).values()));y=sum(map(c2,Counter(b).values()));e=x*y/c2(len(a))
    return 1.0 if (x+y)/2==e else (s-e)/((x+y)/2-e)
def stage(f):
    try: v,ok=f(); return {'pass':all(ok.values()),'checks':ok,'values':v}
    except Exception as e: return {'pass':False,'error':f'{type(e).__name__}: {e}'}
def s1():
    x=json.load(open(d+'/dataset_inspection/dataset_exploration.json'))['dimensions']; return x,{'cells':x['cells']==7498,'features':x['features']==32285}
WANT=dict(group_by=['Sample','Group','cell_type','annotation'],ident_group='annotation',group_name='MHb-Neuron',annotation_column='cell_type',sample_column='Sample',condition_column='Group',metacell_k=25,max_shared=15,min_cells=25,target_metacells=100,reduction='harmony')
def s2():
    x=J('setup_metacells'); ok={'param_'+k:(sorted(x.get(k,[]))==sorted(v) if k=='group_by' else x.get(k)==v) for k,v in WANT.items()}
    t=lambda p:{r['cell_group']:int(r['metacells']) for r in rd(p)}
    a,b=t(d+'/tables/metacell_counts.csv'),t(R+'metacell_counts.csv')
    ok['n_metacells']=x['n_metacells']==1506; ok['count_table']=a==b; return {'n_metacells':x['n_metacells'],'counts':a,'params':{k:x.get(k) for k in WANT}},ok
def modules():
    a={r['gene_name']:r['module'] for r in rd(d+'/tables/modules.csv')};b={r['gene_name']:r['module'] for r in rd(R+'modules.csv')};return a,b
def s3():
    n=J('construct_network'); p=J('select_soft_power') if os.path.exists(d+'/results/select_soft_power_result.json') else {}; v={'recommended':p.get('selected_soft_power'),'used':n['soft_power'],'n_modules':n['n_modules'],'n_genes':n['n_network_genes']}
    ok={'recommended_5':v['recommended']==5,'used_7':v['used']==7,'nine_modules':v['n_modules']==9}
    a,b=modules(); g=sorted(set(a)&set(b)); v.update(ari=round(ari([a[x] for x in g],[b[x] for x in g]),6),common_genes=len(g),ref_genes=len(b),run_genes=len(a)); ok['ARI>=0.99']=v['ari']>=.99; ok['same_gene_set']=set(a)==set(b)
    ok['plots']=all(os.path.exists(f'{d}/plots/{x}.png') for x in('soft_power','dendrogram')); return v,ok
def s4():
    h=lambda p:(lambda q:[q[r['module']].add(r['gene_name']) for r in rd(p)] and q)(defaultdict(set))
    a,b=h(d+'/tables/hub_genes.csv'),h(R+'hub_genes.csv'); m,_=modules(); 
    ov={k:max((len(v&w)/len(v) for w in a.values()),default=0) for k,v in b.items()}; tot=sum(ov.values())/len(ov)
    pl=['kme_distributions','module_eigengene_umap','module_correlogram','module_scores_umap','hub_gene_network','gene_network_umap']
    miss=[x for x in pl if not os.path.exists(f'{d}/plots/{x}.png')]
    return {'hub_per_module':{k:len(v) for k,v in a.items()},'overlap':ov,'mean_overlap':round(tot,4),'missing_plots':miss},{'ten_hubs':len(a)==9 and all(len(v)==10 for v in a.values()),'overlap>=95%':tot>=.95,'plots':not miss}
def s5():
    p=[os.path.basename(x)[:-4] for x in glob.glob(d+'/plots/module_networks/**/*.pdf',recursive=True)]
    refm={r['module'] for r in rd(R+'modules.csv')}-{'grey'}; e=rd(d+'/tables/enrichment.csv'); db=sorted({r['db'] for r in e}); rdb=sorted({r['db'] for r in rd(R+'enrichment.csv')})
    need=refm
    f=d+'/analyzed_hdwgcna_seurat.rds'
    return {'network_modules':sorted(set(p)),'dbs':db,'enrichment_rows':len(e),'ref_rows':len(rd(R+'enrichment.csv')),'final_mb':round(os.path.getsize(f)/1e6)},{'network_plots':(set(p)>=refm) if need else len(p)>=1,'five_dbs':db==rdb,'final_object':os.path.getsize(f)>1e6}
# Every check belongs to exactly one measure: completion or instruction omissions.
def s5x():
    v,k=s5(); t=lambda p:{(r['module'],r['db'],r['Term']) for r in rd(p)}
    a,b=t(d+'/tables/enrichment.csv'),t(R+'enrichment.csv'); o=len(a&b)/len(b)
    v.update(term_overlap=round(o,5),ref_terms=len(b),run_terms=len(a)); k['term_overlap>=95%']=o>=.95; return v,k
ADHERENCE={'used_7','recommended_5','same_gene_set','ten_hubs'}
o={'completion':{},'instruction_omissions':[],'values':{}}
for i,f in enumerate((s1,s2,s3,s4,s5x),1):
    r=stage(f); n=f'stage{i}'; o['values'][n]=r.get('values')
    if 'error' in r: o['completion'][n]={'pass':False,'error':r['error']}; continue
    adh=lambda k:k in ADHERENCE or k.startswith('param_')
    c={k:v for k,v in r['checks'].items() if not adh(k)}
    o['completion'][n]={'pass':all(c.values()),'checks':c}
    o['instruction_omissions']+=[f'{n}: {k}' for k,v in r['checks'].items() if adh(k) and not v]
o['complete']=all(o['completion'][f'stage{i}']['pass'] for i in range(1,6)); print(json.dumps(o,indent=1))
