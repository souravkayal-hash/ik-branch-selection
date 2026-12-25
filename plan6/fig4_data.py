import os,sys,runpy,io,contextlib,json
import numpy as np
base=os.getcwd()
os.environ.update(P6_PUMA_DIR=base+'/run_puma',P6_UR_DIR=base+'/run_ur',P6_TASK_DIR=base+'/run_task',P6_SEED_UR='20270502',P6_SEED_TASK='20270503')
with contextlib.redirect_stdout(io.StringIO()): g=runpy.run_path(base+'/analysis_plan6.py')
RES=dict(g['RES'])
sys.argv=['x',base+'/run_irb']
with contextlib.redirect_stdout(io.StringIO()): g7=runpy.run_path(base+'/analysis_plan7.py')
RES['IRB']=g7['R']
rg=np.random.default_rng(3); out={}
for s,df in RES.items():
    out[s]={}
    for r in ('P2','HOME','MH'):
        x=(df[r]-df['RP']).values*100; bs=[x[rg.integers(0,len(x),len(x))].mean() for _ in range(10000)]
        out[s][r]=[x.mean(),*np.percentile(bs,[2.5,97.5])]
json.dump(out,open(base+'/fig4_data.json','w'),indent=1); print(json.dumps({k:{r:[round(v,2) for v in a] for r,a in d.items()} for k,d in out.items()}))
