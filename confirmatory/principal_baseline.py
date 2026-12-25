"""EXPLORATORY: KR16-type graph outcome (delta 5 deg, vector level) with a random pick among PRINCIPAL vectors (all |q|<=180 deg) as extra baseline, and a centre-distance rule P5."""
import os,sys; HERE=os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
import numpy as np,pandas as pd
R=pd.read_csv('graph_results_long.csv',usecols=['configuration','path','ok_d5','q1_deg','q2_deg','q3_deg','q4_deg','q5_deg','q6_deg'])
Qc=[f'q{j}_deg' for j in range(1,7)]; LO=np.array([-185,-155,-130,-350,-130,-350.]); HI=np.array([185,35,154,350,130,350.]); MID=(LO+HI)/2
R['vec']=R[Qc].round(6).astype(str).agg('|'.join,axis=1)
S=R.pivot_table(index=['configuration','vec'],columns='path',values='ok_d5',aggfunc='max').astype(float); S['score']=S.mean(axis=1)
Q=np.array([[float(x) for x in v.split('|')] for v in S.index.get_level_values(1)]); S['margin']=np.minimum(Q-LO,HI-Q).min(axis=1)
S['principal']=np.abs(Q).max(axis=1)<=180+1e-6; S['l2']=np.linalg.norm(Q-MID,axis=1)
rows=[]
for c,g in S.groupby(level=0):
    sc=g.score.values; pr=g.principal.values
    rows.append(dict(RANDOM=sc.mean(),RANDOM_PRINCIPAL=sc[pr].mean() if pr.any() else np.nan,P2=sc[g.margin.values.argmax()],P5=sc[g.l2.values.argmin()],ORACLE=sc.max(),npr=pr.sum(),n=len(g)))
D=pd.DataFrame(rows); print('poses',len(D),'mean vectors',D.n.mean().round(1),'mean principal vectors',D.npr.mean().round(2)); print((D.drop(columns=['npr','n']).mean()*100).round(1).to_dict())
rng=np.random.default_rng(9)
def ci(x): return np.percentile([x[rng.integers(0,len(x),len(x))].mean() for _ in range(20000)],[2.5,97.5])*100
for a,b in (('P2','RANDOM'),('RANDOM_PRINCIPAL','RANDOM'),('P2','RANDOM_PRINCIPAL'),('P5','RANDOM_PRINCIPAL'),('ORACLE','RANDOM_PRINCIPAL')):
    x=(D[a]-D[b]).dropna().values; l,h=ci(x); print(f'{a}-{b}: {x.mean()*100:+.2f} [{l:+.2f},{h:+.2f}] (n={len(x)})')
