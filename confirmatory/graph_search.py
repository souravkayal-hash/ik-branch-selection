"""Solver-free, path-aware reference: layered graph over ALL in-limit IK vectors at every waypoint
(closed-form enumerator fast_ik.py). A vector at T0 is 'graph-feasible' for a path if a chain of vectors
exists through all 101 waypoints with max joint step <= DELTA. Lookahead-k asks the same for the first k waypoints."""
import os,sys
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[os.path.join(HERE,'source'),HERE]; os.chdir(HERE)
import numpy as np,pandas as pd,pickle
from multiprocessing import Pool
import fast_ik as F, rehab_reaching_study as m, track2 as t2
DELTAS=(5.0,10.0); LOOK=(5,10,25,50)
C=pd.read_csv('confirm_configs.csv'); ALL=t2.ALL
def poses(T0,p): return m.path_poses(T0,p)[1] if p in m.PATHS else t2.hard_poses(T0,p)
def good_sets(layers,delta,kmax):
    """layers: list of (n_i x 6) arrays in degrees. returns bool arrays for layer 0 for each k in kmax list (None=full)"""
    n=len(layers); res={}
    for K in kmax:
        last=(n-1) if K is None else K
        good=np.ones(len(layers[last]),bool)
        for i in range(last-1,-1,-1):
            if len(layers[i])==0 or len(layers[i+1])==0: good=np.zeros(len(layers[i]),bool); continue
            D=np.abs(layers[i][:,None,:]-layers[i+1][None,:,:]).max(axis=2)<=delta
            good=(D&good[None,:]).any(axis=1)
        res[K]=good
    return res
def work(i):
    row=C.iloc[i]; cid=row.configuration; q0=np.deg2rad(row[[f'q{j}_deg' for j in range(1,7)]].values.astype(float)); T0=m.fk(q0)
    out=[]
    for p in ALL:
        layers=[np.array([np.degrees(s['q']) for s in F.enumerate_ik_fast(T)]).reshape(-1,6) for T in poses(T0,p)]
        L0=layers[0]
        res={d:good_sets(layers,d,[None]+list(LOOK)) for d in DELTAS}
        for j in range(len(L0)):
            r=dict(configuration=cid,path=p,q=L0[j])
            for d in DELTAS:
                r[f'ok_d{int(d)}']=bool(res[d][None][j])
                for K in LOOK: r[f'k{K}_d{int(d)}']=bool(res[d][K][j])
            out.append(r)
    return out
if __name__=='__main__':
    with Pool(2) as pool: R=pool.map(work,range(len(C)),chunksize=5)
    rows=[x for r in R for x in r]
    for r in rows:
        for k,q in enumerate(r.pop('q')): r[f'q{k+1}_deg']=q
    pd.DataFrame(rows).to_csv('graph_results_long.csv',index=False); print('rows',len(rows))
