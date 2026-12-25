import os,sys
HERE=os.path.dirname(os.path.abspath(__file__))
sys.path[:0]=[os.path.join(HERE,'source'),HERE]
os.chdir(HERE)
"""Solver 2: plain Newton continuation (no joint clipping inside iterations), limits checked afterwards.
Path outcome = every waypoint converges (0.1 mm, 1e-4 rad) with all joints inside limits."""
import sys,pickle,numpy as np,pandas as pd,time

import rehab_reaching_study as m
from scipy.spatial.transform import Rotation
from multiprocessing import Pool
LC=m.LC_MM
def newton_wp(T,q):
    q=q.copy()
    for it in range(60):
        ep,er=m.pose_error(T,m.fk(q))
        if np.linalg.norm(ep)<=m.POS_TOL_MM and np.linalg.norm(er)<=m.ORI_TOL_RAD: return q,True,'ok'
        J=m.jacobian(q); J[3:]*=LC; e=np.r_[ep,LC*er]
        sv=np.linalg.svd(J,compute_uv=False)
        if sv[-1]<1e-6: lam=1e-2
        else: lam=1e-6
        dq=J.T@np.linalg.solve(J@J.T+lam**2*np.eye(6),e)
        n=np.max(np.abs(dq)); 
        if n>np.deg2rad(5): dq*=np.deg2rad(5)/n
        q=q+dq
    return q,False,'no_convergence'
def hard_poses(T0,kind,n=101):
    p0=T0[:3,3]; R0=T0[:3,:3]; out=[]
    for u in np.linspace(0,1,n):
        T=T0.copy()
        if kind=='long_x': T[:3,3]=p0+[250*u,0,0]
        elif kind=='long_y': T[:3,3]=p0+[0,250*u,0]
        elif kind=='long_z': T[:3,3]=p0+[0,0,-200*u]
        elif kind=='big_circle': T[:3,3]=p0+[120*(np.cos(2*np.pi*u)-1),120*np.sin(2*np.pi*u),0]
        elif kind=='reorient':
            T[:3,3]=p0+[50*u,0,0]; T[:3,:3]=R0@Rotation.from_euler('z',60*u,degrees=True).as_matrix()
        out.append(T)
    return out
ALL=list(m.PATHS)+['long_x','long_y','long_z','big_circle','reorient']
def run_path(q0,poses):
    q=q0.copy(); qs=[q.copy()]
    for k,T in enumerate(poses[1:],1):
        q,ok,why=newton_wp(T,q)
        if not ok: return False,k,why
        if np.any(q<m.LOWER-1e-9) or np.any(q>m.UPPER+1e-9): return False,k,'joint_limit_exit'
        qs.append(q.copy())
    return True,len(qs),''
def work(cid):
    ex=pickle.load(open('exact_solutions.pkl','rb'))[cid]
    T0=m.fk(ex['q0']); rows=[]
    P={p:(m.path_poses(T0,p)[1] if p in m.PATHS else hard_poses(T0,p)) for p in ALL}
    for vi,s in enumerate(ex['sols']):
        r=dict(configuration=cid,vec=vi,branch=s['branch'])
        for p in ALL:
            ok,k,why=run_path(s['q'],P[p]); r[f'{p}_ok']=int(ok); r[f'{p}_k']=k; r[f'{p}_why']=why
        rows.append(r)
    return rows
if __name__=='__main__':
    cfgs=list(pickle.load(open('exact_solutions.pkl','rb')).keys()); t=time.time()
    with Pool(2) as pool:
        out=[]
        for i,rows in enumerate(pool.imap(work,cfgs)): out+=rows; print(i+1,f'{time.time()-t:.0f}s',flush=True)
    pd.DataFrame(out).to_csv('vector_results_solver2.csv',index=False); print('done')
