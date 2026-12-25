"""Second arm: UR5e-type (non-spherical wrist, +-360 deg limits). Same protocol as the G19 arm, solver-free graph outcome.
EXPLORATORY: the analysis plan for this arm was not hashed before the run. Paths are the eight G19 paths scaled by SC (reach ratio)."""
import os,sys
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE); os.chdir(HERE)
import numpy as np,pandas as pd
from multiprocessing import Pool
from scipy.stats import qmc
from scipy.spatial.transform import Rotation
import ur5e as U
LIM=float(sys.argv[1]) if len(sys.argv)>1 else 360.0
SC=0.5; SEED=int(os.environ.get('G19_SEED',20270105)); N=int(os.environ.get('NPOSE',150)); DELTAS=(5.0,10.0); LOOK=(5,10,25,50); LC=100.0
ALL=['forward','lateral','circular','long_x','long_y','long_z','big_circle','reorient']
def make_poses(T0,kind,n=101):
    p0=T0[:3,3]; R0=T0[:3,:3]; out=[]
    for u in np.linspace(0,1,n):
        T=T0.copy(); d={'forward':[100*u,0,0],'lateral':[0,100*u,0],'circular':[50*(np.cos(2*np.pi*u)-1),50*np.sin(2*np.pi*u),0],
          'long_x':[250*u,0,0],'long_y':[0,250*u,0],'long_z':[0,0,-200*u],'big_circle':[120*(np.cos(2*np.pi*u)-1),120*np.sin(2*np.pi*u),0],'reorient':[50*u,0,0]}[kind]
        T[:3,3]=p0+SC*np.array(d)
        if kind=='reorient': T[:3,:3]=R0@Rotation.from_euler('z',60*u,degrees=True).as_matrix()
        out.append(T)
    return out
def cond(q):
    J=np.zeros((6,6)); h=1e-6; T=U.fk(q)
    for j in range(6):
        dq=np.zeros(6); dq[j]=h; Tp=U.fk(q+dq); Tm=U.fk(q-dq)
        J[:3,j]=(Tp[:3,3]-Tm[:3,3])/(2*h)
        R=(Tp[:3,:3]@Tm[:3,:3].T); J[3:,j]=LC*Rotation.from_matrix(R).as_rotvec()/(2*h)
    s=np.linalg.svd(J,compute_uv=False); return s[0]/max(s[-1],1e-300)
def good(layers,delta,last):
    g=np.ones(len(layers[last]),bool)
    for i in range(last-1,-1,-1):
        if len(layers[i])==0 or len(layers[i+1])==0: g=np.zeros(len(layers[i]),bool); continue
        Df=layers[i][:,None,:]-layers[i+1][None,:,:]
        D=np.abs(Df).max(axis=2)<=np.deg2rad(delta)
        g=(D&g[None,:]).any(axis=1)
    return g
def lim_ik(T):
    """FULL mode: every in-limit 2*pi representation of every branch (+-360 deg joints), unwrapped differences."""
    S=U.ik_all(T)
    if not len(S): return S
    out=[]
    for s in S:
        reps=[[x] if abs(abs(x)-np.pi)<1e-12 else [x,x-2*np.pi*np.sign(x)] for x in s]
        grid=np.array(np.meshgrid(*reps,indexing='ij')).reshape(6,-1).T
        out.append(grid[np.abs(grid).max(axis=1)<=np.deg2rad(LIM)+1e-12])
    return np.vstack(out)
def work(a):
    i,q0=a; T0=U.fk(q0); L0=lim_ik(T0); out=[]
    gen=[k for k,s in enumerate(L0) if np.linalg.norm(U.wrap(s-q0))<1e-6]
    met=[dict(margin=LIM-np.degrees(np.abs(s).max()) ,cond=cond(s),gen=(k in gen)) for k,s in enumerate(L0)]
    for p in ALL:
        layers=[lim_ik(T) for T in make_poses(T0,p)]
        # layer 0 is recomputed from the same pose -> same order as L0
        r={}
        for d in DELTAS:
            r[('ok',d)]=good(layers,d,100)
            for K in LOOK: r[(K,d)]=good(layers,d,K)
        for k in range(len(L0)):
            row=dict(pose=i,path=p,branch=k,n_branches=len(L0),**met[k])
            for d in DELTAS:
                row[f'ok_d{int(d)}']=bool(r[('ok',d)][k])
                for K in LOOK: row[f'k{K}_d{int(d)}']=bool(r[(K,d)][k])
            out.append(row)
    return out
if __name__=='__main__':
    X=qmc.LatinHypercube(d=6,seed=SEED).random(N); Q0=(X*2-1)*np.deg2rad(144.0)
    pd.DataFrame(np.degrees(Q0),columns=[f'q{j}_deg' for j in range(1,7)]).to_csv('ur5e_configs_check.csv',index=False)
    with Pool(int(os.environ.get("NPROC",2))) as pool: R=pool.map(work,list(enumerate(Q0)),chunksize=5)
    pd.DataFrame([x for r in R for x in r]).to_csv(f'ur5e_graph_results_full{int(LIM)}.csv',index=False); print('done')
