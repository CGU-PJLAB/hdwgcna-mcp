"""mkprompts.py RUN nl|nomcp P1..P5 -> logs/RUN/prompts.json"""
import json,sys,os
T=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); run,mode,v=sys.argv[1:4]
d=json.load(open(T+'/prompts/variants.json'))
data,out=(T+'/workspace/GSE208081_MHb_neuronmap.rds',T+'/workspace/'+run) if mode=='nl' else (T+'/nomcp/singlecell-test/data/GSE208081_MHb_neuronmap.rds',T+'/nomcp/outputs/'+run)
q=[['Stage %d'%(i+1),t.replace('{DATA}',data).replace('{OUT}',out)] for i,t in enumerate(d['variants'][v])]
if mode=='nl': q.insert(0,['Common instructions',d['common']])
os.makedirs(f'{T}/logs/{run}',exist_ok=True); json.dump(q,open(f'{T}/logs/{run}/prompts.json','w'),ensure_ascii=False,indent=1)
