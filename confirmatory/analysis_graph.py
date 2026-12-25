import os
HERE=os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
import numpy as np,pandas as pd
G=pd.read_csv('graph_results_long.csv'); V=pd.read_csv('vector_results.csv'); N=pd.read_csv('vector_results_solver2.csv')
ALL=['forward','lateral','circular','long_x','long_y','long_z','big_circle','reorient']; qc=[f'q{j}_deg' for j in range(1,7)]
key=lambda D: D['configuration']+'|'+D[qc].round(3).astype(str).agg(','.join,axis=1)
V['key']=key(V); G['key']=key(G)
assert G.key.nunique()==len(V), (G.key.nunique(),len(V))
V=V.merge(N.drop(columns='branch'),on=['configuration','vec'],suffixes=('','_n'))
out={}
for d in (5,10):
    for p in ALL:
        g=G[G.path==p].set_index('key'); V[f'g{d}_{p}']=V.key.map(g[f'ok_d{d}']).astype(bool)
        for K in (5,10,25,50): V[f'k{K}d{d}_{p}']=V.key.map(g[f'k{K}_d{d}']).astype(bool)
for p in ALL: V['n_'+p]=V[p+'_ok'].astype(bool)
print('=== vector level, graph-feasible (delta=5 / 10 deg) vs Newton continuation (Solver 2), 2,570 vectors x 8 paths')
for d in (5,10):
    gt=np.stack([V[f'g{d}_{p}'] for p in ALL],1); nt=np.stack([V['n_'+p] for p in ALL],1)
    print(f'delta {d}: graph-feasible {gt.mean()*100:.1f}%  Newton-complete {nt.mean()*100:.1f}%  graph yes & Newton no {(gt&~nt).sum()} ({(gt&~nt).sum()/nt.size*100:.1f}%)  Newton yes & graph no {(~gt&nt).sum()}')
print('\n=== pose-path pairs (1,200): feasible for at least one vector')
for d in (5,10):
    gf=sum(V.groupby('configuration')[f'g{d}_{p}'].max().sum() for p in ALL); nf=sum(V.groupby('configuration')[f'n_{p}'].max().sum() for p in ALL)
    print(f'delta {d}: graph-feasible pairs {gf}/1200   Newton-feasible pairs {nf}/1200')
# rules, evaluated with the graph outcome (solver-free), vector level, expectation over ties
V['mr']=V.margin_deg.round(6)
def evaluate(d):
    cols=[f'g{d}_{p}' for p in ALL]; V['score']=V[cols].mean(axis=1)
    rows=[]
    for c,g in V.groupby('configuration'):
        top=g[g.mr==g.mr.max()]; tc=g.sort_values(['cond','mr'],ascending=[True,False]); tcm=tc[(tc.cond==tc.cond.iloc[0])]
        gen=g[g.is_generator]
        r=dict(RANDOM=g.score.mean(),P2=top.score.mean(),P3=tcm.score.mean(),G=gen.score.mean(),ORACLE_pose=g.score.max())
        # per-path (path-aware) rules
        pa={}
        for K in (5,10,25,50):
            s=[]
            for p in ALL:
                f=g[g[f'k{K}d{d}_{p}']]; s.append(f[f'g{d}_{p}'].mean() if len(f) else 0.0)
            pa[f'LOOK{K}']=np.mean(s)
        r.update(pa); r['PATHAWARE_FULL']=np.mean([g[f'g{d}_{p}'].max() for p in ALL]); rows.append(r)
    return pd.DataFrame(rows)
for d in (5,10):
    R=evaluate(d); print(f'\n=== rules with solver-free graph outcome, delta {d} deg, vector level, 150 poses (mean fraction of 8 paths completed)')
    print((R.mean()*100).round(1).to_string())
    rng=np.random.default_rng(7); x=(R.P2-R.RANDOM).values
    ci=np.percentile([x[rng.integers(0,150,150)].mean() for _ in range(20000)],[2.5,97.5])*100
    print(f'P2-RANDOM {x.mean()*100:+.2f} points, 95% CI [{ci[0]:+.2f}, {ci[1]:+.2f}]; share of pose-level oracle gain: {(R.P2-R.RANDOM).mean()/(R.ORACLE_pose-R.RANDOM).mean()*100:.0f}%; share of path-aware gain: {(R.P2-R.RANDOM).mean()/(R.PATHAWARE_FULL-R.RANDOM).mean()*100:.0f}%')
