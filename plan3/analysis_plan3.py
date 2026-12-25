"""Pre-specified analysis for PLAN3.md. Usage: python3 -I analysis_plan3.py puma_graph_results.csv task_paths_360.csv
Per-pose statistic = mean completion over the paths of the vector chosen by the rule (RANDOM_PRINCIPAL = mean over vectors with all |q|<=180 deg). Graph step 5 deg."""
import sys,os; HERE=os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
import numpy as np,pandas as pd
ALL=['forward','lateral','circular','long_x','long_y','long_z','big_circle','reorient']; TP=['descend','transfer_x','transfer_y','arc','yaw_turn']
rng=np.random.default_rng(2027)
def perm_p(x,n=200000):
    s=rng.choice([-1,1],size=(n,len(x))); return ((np.abs((s*x).mean(axis=1))>=abs(x.mean())-1e-15).sum()+1)/(n+1)
def ci(x): return np.percentile([x[rng.integers(0,len(x),len(x))].mean() for _ in range(20000)],[2.5,97.5])*100
def report(name,tests,primary):
    res=[(k,x.mean()*100,*ci(x),perm_p(x)) for k,x in tests.items()]
    sec=sorted([r for r in res if r[0]!=primary],key=lambda r:r[4]); holm={r[0]:min(1,r[4]*(len(sec)-i)) for i,r in enumerate(sec)}
    print('\n==',name)
    for k,m,l,h,p in res: print(f'{"PRIMARY " if k==primary else ""}{k}: {m:+.2f} [{l:+.2f},{h:+.2f}] p={p:.4f}'+(f' Holm p={holm[k]:.4f}' if k in holm else ''))
# ---- Part A: PUMA-type arm
R=pd.read_csv(sys.argv[1]); S=R.pivot_table(index=['pose','branch'],columns='path',values='ok',aggfunc='max').astype(float); S['score']=S[ALL].mean(axis=1)
S=S.join(R.groupby(['pose','branch']).agg(margin=('margin','first'),mn=('margin_norm','first'),cond=('cond','first'),pr=('principal','first')))
K50=R.pivot_table(index=['pose','branch'],columns='path',values='k50',aggfunc='max'); rows=[]
for p,g in S.groupby('pose'):
    sc=g.score.values; pr=g.pr.values.astype(bool); k=K50.loc[p]
    rows.append(dict(RP=sc[pr].mean() if pr.any() else np.nan,P2=sc[g.margin.values.argmax()],P2n=sc[g.mn.values.argmax()],P3=sc[g.cond.values.argmin()],
      L50=np.mean([(g.loc[k[a].values.astype(bool),a].mean() if k[a].any() else 0.0) for a in ALL])))
D=pd.DataFrame(rows); print('PUMA poses',len(D),'with a principal vector',int(D.RP.notna().sum()))
d=lambda a,b: (D[a]-D[b]).dropna().values
report('Part A: PUMA-type arm',{'A-P  P2 - RANDOM_PRINCIPAL':d('P2','RP'),'A-S1 P3 - RANDOM_PRINCIPAL':d('P3','RP'),'A-S2 P2 - LOOK50':d('P2','L50'),'A-S3 P2normalised - P2':d('P2n','P2')},'A-P  P2 - RANDOM_PRINCIPAL')
# ---- Part B: task cell
T=pd.read_csv(sys.argv[2]); T['score']=T[TP].mean(axis=1); rows=[]
for p,g in T.groupby('pose'):
    sc=g.score.values; pr=g.principal.values.astype(bool); rows.append(dict(RP=sc[pr].mean() if pr.any() else np.nan,P2=sc[g.margin.values.argmax()],P3=sc[g.cond.values.argmin()]))
E=pd.DataFrame(rows); print('\nTask-cell poses',len(E))
e=lambda a,b: (E[a]-E[b]).dropna().values
report('Part B: task cell, UR5e-type, +-360 deg',{'B-P  P2 - RANDOM_PRINCIPAL':e('P2','RP'),'B-S1 P3 - RANDOM_PRINCIPAL':e('P3','RP'),'B-S2 P3 - P2':e('P3','P2')},'B-P  P2 - RANDOM_PRINCIPAL')
