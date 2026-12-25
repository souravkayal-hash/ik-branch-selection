"""Exploratory robustness check: velocity-aware graph for the IRB 120-type arm. The edge limit is per joint, delta_j = vmax_j * T/100, with ABB datasheet axis speeds (250,250,250,320,320,420 deg/s) and path duration T seconds (101 waypoints). Same 150 poses as PLAN7 (seed 20270601). Usage: python3 -I sens_vel_irb120.py T"""
import os,sys,shutil
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
T=float(sys.argv[1]); out=f'{HERE}/run_vel_T{sys.argv[1]}'; os.makedirs(out,exist_ok=True); os.chdir(out)
import numpy as np, pandas as pd
os.environ['G19_SEED']='20270601'
import run_irb120 as R
DV=np.deg2rad(np.array([250,250,250,320,320,420.])*T/100)
def good(layers,delta,last):
    g=np.ones(len(layers[last]),bool)
    for i in range(last-1,-1,-1):
        if len(layers[i])==0 or len(layers[i+1])==0: g=np.zeros(len(layers[i]),bool); continue
        D=(np.abs(layers[i][:,None,:]-layers[i+1][None,:,:])<=DV).all(axis=2); g=(D&g[None,:]).any(axis=1)
    return g
R.good=good; os.chdir(out)
from multiprocessing import Pool
from scipy.stats import qmc
if __name__=='__main__':
    X=qmc.LatinHypercube(d=6,seed=20270601).random(150); mid=(R.P.LO+R.P.HI)/2; half=(R.P.HI-R.P.LO)/2; Q0=mid+(X*2-1)*0.8*half
    pd.DataFrame(np.degrees(Q0),columns=[f'q{j}_deg' for j in range(1,7)]).to_csv('irb120_configs.csv',index=False)
    with Pool(2) as pool: res=pool.map(R.work,list(enumerate(Q0)),chunksize=3)
    pd.DataFrame([x for r in res for x in r]).to_csv('irb120_graph_results.csv',index=False); print('done',T,np.round(np.degrees(DV),1))
