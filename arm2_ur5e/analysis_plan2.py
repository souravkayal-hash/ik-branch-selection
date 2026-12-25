"""Pre-specified analysis for the confirmatory UR5e-type run (PLAN2.md). Reads the outputs of run_arm2_full.py 360 and run_arm2.py 180.
Per-pose statistic = mean completion over the eight paths of the vector chosen by the rule (RANDOM = mean over all vectors). Graph step 5 deg."""
import os,sys; HERE=os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
import numpy as np,pandas as pd
ALL=['forward','lateral','circular','long_x','long_y','long_z','big_circle','reorient']
F360=sys.argv[1] if len(sys.argv)>1 else 'ur5e_graph_results_full360.csv'; F180=sys.argv[2] if len(sys.argv)>2 else 'ur5e_graph_results_lim180.csv'
def per_pose(F):
    R=pd.read_csv(F,usecols=['pose','path','branch','margin','cond','gen','ok_d5'])
    S=R.pivot_table(index=['pose','branch'],columns='path',values='ok_d5',aggfunc='max').astype(float); S['score']=S[ALL].mean(axis=1)
    S=S.join(R.groupby(['pose','branch']).agg(margin=('margin','first'),cond=('cond','first'))); out={}
    for p,g in S.groupby('pose'): out[p]=dict(RANDOM=g.score.mean(),P2=g.loc[g.margin.idxmax()].score,P3=g.loc[g.cond.idxmin()].score,ORACLE=g.score.max())
    return pd.DataFrame(out).T
A=per_pose(F360); B=per_pose(F180); rng=np.random.default_rng(2027)
def perm_p(x,n=200000):
    s=rng.choice([-1,1],size=(n,len(x))); return ((np.abs((s*x).mean(axis=1))>=abs(x.mean())-1e-15).sum()+1)/(n+1)
def ci(x): return np.percentile([x[rng.integers(0,len(x),len(x))].mean() for _ in range(20000)],[2.5,97.5])*100
tests={'PRIMARY change in (P2-RANDOM) from 360 to 180':((B.P2-B.RANDOM)-(A.P2-A.RANDOM)).values,
       'S1 P2-RANDOM at 360':(A.P2-A.RANDOM).values,'S2 P3-RANDOM at 360':(A.P3-A.RANDOM).values,'S3 P3-P2 at 360':(A.P3-A.P2).values}
res=[(k,x.mean()*100,*ci(x),perm_p(x)) for k,x in tests.items()]
sec=sorted([r for r in res if not r[0].startswith('PRIMARY')],key=lambda r:r[4]); holm={}
for i,r in enumerate(sec): holm[r[0]]=min(1,r[4]*(len(sec)-i))
print('poses',len(A),len(B))
for k,m,l,h,p in res: print(f'{k}: {m:+.2f} [{l:+.2f},{h:+.2f}] p={p:.4f}'+(f' Holm p={holm[k]:.4f}' if k in holm else ''))
for nm,D in (('360',A),('180',B)): print(nm,(D.mean()*100).round(1).to_dict())
