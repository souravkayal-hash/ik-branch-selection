"""Run here after moveit_validate.py output files are copied into this folder. Compares MoveIt/KDL with the original model. Usage: python3 -I compare_moveit.py"""
import os,sys,glob
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.dirname(HERE)); os.chdir(HERE)
import numpy as np,pandas as pd
import importlib.util
FIN=os.path.dirname(os.path.dirname(HERE)); sys.path[:0]=[os.path.join(FIN,'confirmatory','source')]
import rehab_reaching_study as m
qc=[f'q{j}_deg' for j in range(1,7)]; T=pd.read_csv('targets_150.csv')
if not glob.glob('moveit_*'): print('no MoveIt output files found in this folder; run moveit_validate.py first (see README_MOVEIT.md)')
for f in sorted(glob.glob('moveit_ik_results_*.csv')):
    R=pd.read_csv(f); ok=R.ik_ok==1; ep=[];eo=[];inl=[]
    for (_,t),(_,r) in zip(T.iterrows(),R.iterrows()):
        if not r.ik_ok: continue
        q=np.deg2rad(r[qc].values.astype(float)); Tc=m.fk(q); Tt=m.fk(np.deg2rad(t[qc].values.astype(float)))
        ep.append(np.linalg.norm(Tc[:3,3]-Tt[:3,3])); Rd=Tc[:3,:3]@Tt[:3,:3].T; eo.append(np.arccos(np.clip((np.trace(Rd)-1)/2,-1,1)))
        inl.append(((q>=m.LOWER-1e-9)&(q<=m.UPPER+1e-9)).all())
    print(f'{f}: IK success {ok.sum()}/{len(R)}; FK reconstruction max {max(ep):.4g} mm, {max(eo):.3g} rad; within limits {sum(inl)}/{len(inl)}')
P=pd.read_csv('moveit_path_results.csv') if os.path.exists('moveit_path_results.csv') else None
if P is not None:
    for _,r in P.iterrows():
        Q=np.load(f'moveit_path_{r.path}_{r.scale}.npy'); s=np.degrees(np.abs(np.diff(Q,axis=0))).max() if len(Q)>1 else float('nan')
        v=((Q>=m.LOWER-1e-9)&(Q<=m.UPPER+1e-9)).all() if len(Q) else False
        print(f'{r.path:9s}{r.scale:8s} fraction {r.fraction:.3f} points {r.n_points} max step {s:.2f} deg within limits {v}')
if os.path.exists('moveit_fk_results.csv'):
    from scipy.spatial.transform import Rotation as R
    a=pd.read_csv('fk_reference.csv'); b=pd.read_csv('moveit_fk_results.csv'); ep=np.linalg.norm(a[['x','y','z']].values-b[['x','y','z']].values,axis=1)*1000
    eo=[(R.from_quat(x[['qx','qy','qz','qw']].values.astype(float))*R.from_quat(y[['qx','qy','qz','qw']].values.astype(float)).inv()).magnitude() for (_,x),(_,y) in zip(a.iterrows(),b.iterrows())]
    print(f'FK vs original model: n={len(a)} max position {np.nanmax(ep):.3e} mm, max orientation {np.nanmax(eo):.3e} rad')
