"""Resumable wrapper around run_arm2_full.py / run_arm2.py (identical computation; only batching + checkpointing added so a stopped session can resume)."""
import os,sys,importlib,pickle
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE); os.chdir(HERE)
mod=sys.argv[1]; lim=sys.argv[2]; sys.argv=[mod+'.py',lim]
import numpy as np,pandas as pd
from multiprocessing import Pool
from scipy.stats import qmc
M=importlib.import_module(mod)
out=f'ur5e_graph_results_full{int(M.LIM)}.csv' if mod=='run_arm2_full' else ('ur5e_graph_results.csv' if M.LIM==360 else f'ur5e_graph_results_lim{int(M.LIM)}.csv')
if __name__=='__main__':
    X=qmc.LatinHypercube(d=6,seed=M.SEED).random(M.N); Q0=(X*2-1)*np.deg2rad(144.0)
    os.makedirs(f'ckpt_{mod}_{lim}',exist_ok=True); B=10
    with Pool(2) as pool:
        for b in range(0,M.N,B):
            f=f'ckpt_{mod}_{lim}/b{b:03d}.pkl'
            if os.path.exists(f): continue
            R=pool.map(M.work,list(enumerate(Q0))[b:b+B],chunksize=1); pickle.dump(R,open(f,'wb')); print('batch',b,flush=True)
    rows=[x for b in range(0,M.N,B) for r in pickle.load(open(f'ckpt_{mod}_{lim}/b{b:03d}.pkl','rb')) for x in r]
    pd.DataFrame(rows).to_csv(out,index=False); print('done',len(rows))
