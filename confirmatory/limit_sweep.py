"""Same 150 poses and 8 paths, graph outcome, with joint limits shrunk about each joint's centre by a factor s.
Shows how the ranking of margin (P2) and condition number (P3) changes as limits start to bind. Exploratory."""
import os,sys
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[os.path.join(HERE,'source'),HERE]; os.chdir(HERE)
import numpy as np,pandas as pd
from multiprocessing import Pool
import fast_ik as F, rehab_reaching_study as m, track2 as t2
import graph_search as gs
S=float(sys.argv[1]) if len(sys.argv)>1 else 1.0
LO0=m.LOWER.copy(); UP0=m.UPPER.copy(); CEN=(LO0+UP0)/2; HW=(UP0-LO0)/2
def setlim(s): m.LOWER[:]=CEN-s*HW; m.UPPER[:]=CEN+s*HW
def work(i):
    setlim(S); C=gs.C; row=C.iloc[i]; q0=np.deg2rad(row[[f'q{j}_deg' for j in range(1,7)]].values.astype(float)); T0=m.fk(q0); out=[]
    for p in gs.ALL:
        layers=[np.array([np.degrees(s['q']) for s in F.enumerate_ik_fast(T)]).reshape(-1,6) for T in gs.poses(T0,p)]
        if len(layers[0])==0: continue
        res={d:gs.good_sets(layers,d,[None]) for d in (5.0,)}
        for j,q in enumerate(layers[0]):
            r=dict(configuration=row.configuration,path=p,ok=bool(res[5.0][None][j])); r.update({f'q{k+1}_deg':q[k] for k in range(6)}); out.append(r)
    return out
if __name__=='__main__':
    with Pool(2) as pool: R=pool.map(work,range(len(gs.C)),chunksize=5)
    pd.DataFrame([x for r in R for x in r]).to_csv(f'sweep_s{S}.csv',index=False); print('done',S)
