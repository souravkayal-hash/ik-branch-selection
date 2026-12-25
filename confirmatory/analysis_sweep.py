import os; HERE=os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
import numpy as np,pandas as pd
ALL=['forward','lateral','circular','long_x','long_y','long_z','big_circle','reorient']; qc=[f'q{j}_deg' for j in range(1,7)]
V=pd.read_csv('vector_results.csv'); key=lambda D:D['configuration']+'|'+D[qc].round(3).astype(str).agg(','.join,axis=1); V['key']=key(V)
cond=V.set_index('key').cond; gen=V.set_index('key').is_generator
LO=np.array([-185,-155,-130,-350,-130,-350.]); UP=np.array([185,35,154,350,130,350.]); CEN=(LO+UP)/2; HW=(UP-LO)/2
rng=np.random.default_rng(3)
def ci(x): return np.percentile([x[rng.integers(0,len(x),len(x))].mean() for _ in range(20000)],[2.5,97.5])*100
print('limit scale | poses | vectors/pose | RANDOM | P2-RANDOM [95% CI] | P3-RANDOM [95% CI] | oracle-RANDOM | P2 share | P3 share')
for s in (0.7,0.85,1.0):
    if s==1.0:
        G=pd.read_csv('graph_results_long.csv'); G=G.rename(columns={'ok_d5':'ok'})[['configuration','path','ok']+qc]
    else: G=pd.read_csv(f'sweep_s{s}.csv')
    G['key']=key(G); P=G.pivot_table(index=['configuration','key'],columns='path',values='ok',aggfunc='max').reindex(columns=ALL).astype(float).reset_index()
    P['score']=P[ALL].mean(axis=1); q=np.array([[float(x) for x in k.split('|')[1].split(',')] for k in P.key])
    lo=CEN-s*HW; hi=CEN+s*HW; P['margin']=np.minimum(q-lo,hi-q).min(axis=1).round(6); P['cond']=P.key.map(cond)
    rows=[]
    for c,g in P.groupby('configuration'):
        top=g[g.margin==g.margin.max()]; t3=g[g.cond==g.cond.min()]
        rows.append(dict(n=len(g),R=g.score.mean(),P2=top.score.mean(),P3=t3.score.mean(),O=g.score.max()))
    X=pd.DataFrame(rows); d2=(X.P2-X.R).values; d3=(X.P3-X.R).values; l2=ci(d2); l3=ci(d3)
    print(f'{s:.2f} | {len(X)} | {X.n.mean():.1f} | {X.R.mean()*100:.1f} | {d2.mean()*100:+.2f} [{l2[0]:+.2f},{l2[1]:+.2f}] | {d3.mean()*100:+.2f} [{l3[0]:+.2f},{l3[1]:+.2f}] | {(X.O-X.R).mean()*100:.1f} | {d2.mean()/(X.O-X.R).mean()*100:.0f}% | {d3.mean()/(X.O-X.R).mean()*100:.0f}%')
