"""Paired comparison across limit settings of the UR5e-type arm (all unwrapped vector graphs, delta 5 deg).
360: every in-limit 2pi representation (run_arm2_full.py); 180 and 150: run_arm2.py with LIM=180/150 (vectors inside the limits)."""
import os,sys; HERE=os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
import numpy as np,pandas as pd
ALL=['forward','lateral','circular','long_x','long_y','long_z','big_circle','reorient']
FILES={360:'ur5e_graph_results_full360.csv',180:'ur5e_graph_results_lim180.csv',150:'ur5e_graph_results_lim150.csv'}
def per_pose(F):
    R=pd.read_csv(F,usecols=['pose','path','branch','margin','cond','ok_d5'])
    S=R.pivot_table(index=['pose','branch'],columns='path',values='ok_d5',aggfunc='max').astype(float); S['score']=S[ALL].mean(axis=1)
    M=R.groupby(['pose','branch']).agg(margin=('margin','first'),cond=('cond','first')); S=S.join(M); out={}
    for p,g in S.groupby('pose'):
        out[p]=dict(RANDOM=g.score.mean(),P2=g.loc[g.margin.idxmax()].score,P3=g.loc[g.cond.idxmin()].score,OR=g.score.max())
    return pd.DataFrame(out).T
X={k:per_pose(v) for k,v in FILES.items()}
rng=np.random.default_rng(5)
def ci(x): return np.percentile([x[rng.integers(0,len(x),len(x))].mean() for _ in range(20000)],[2.5,97.5])*100
for k,d in X.items():
    for a,b in (('P2','RANDOM'),('P3','RANDOM'),('P3','P2')):
        x=(d[a]-d[b]).values; l,h=ci(x); print(f'limits {k}: {a}-{b} {x.mean()*100:+.2f} [{l:+.2f},{h:+.2f}]')
    print(f'limits {k}: RANDOM {d.RANDOM.mean()*100:.1f} P2 {d.P2.mean()*100:.1f} P3 {d.P3.mean()*100:.1f} ORACLE {d.OR.mean()*100:.1f}')
for a,b in ((180,360),(150,360)):
    for r in ('P2','P3'):
        x=((X[a][r]-X[a].RANDOM)-(X[b][r]-X[b].RANDOM)).values; l,h=ci(x); print(f'change in {r}-RANDOM gain, limits {b}->{a}: {x.mean()*100:+.2f} [{l:+.2f},{h:+.2f}]')
