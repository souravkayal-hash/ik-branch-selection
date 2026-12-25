"""Fourth arm: ABB IRB 120-type. Confirmatory under PLAN7. Same protocol as the UR5e-type arm: eight G19 paths scaled by 0.5, unwrapped vector graph, 5 deg step.
Poses: Latin hypercube over the central 80% of each joint range, seed 20270601, N=150."""
import os,sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE); os.chdir(HERE)
import numpy as np,pandas as pd
from multiprocessing import Pool
from scipy.stats import qmc
from scipy.spatial.transform import Rotation
import irb120 as P
SC=0.5; SEED=int(os.environ.get('G19_SEED',20270601)); N=int(os.environ.get('NPOSE',150)); ALL=['forward','lateral','circular','long_x','long_y','long_z','big_circle','reorient']
def make_poses(T0,kind,n=101):
    p0=T0[:3,3]; R0=T0[:3,:3]; out=[]
    for u in np.linspace(0,1,n):
        T=T0.copy(); d={'forward':[100*u,0,0],'lateral':[0,100*u,0],'circular':[50*(np.cos(2*np.pi*u)-1),50*np.sin(2*np.pi*u),0],'long_x':[250*u,0,0],'long_y':[0,250*u,0],'long_z':[0,0,-200*u],'big_circle':[120*(np.cos(2*np.pi*u)-1),120*np.sin(2*np.pi*u),0],'reorient':[50*u,0,0]}[kind]
        T[:3,3]=p0+SC*np.array(d)
        if kind=='reorient': T[:3,:3]=R0@Rotation.from_euler('z',60*u,degrees=True).as_matrix()
        out.append(T)
    return out
def cond(q):
    J=np.zeros((6,6)); h=1e-6
    for j in range(6):
        dq=np.zeros(6); dq[j]=h; Tp=P.fk(q+dq); Tm=P.fk(q-dq)
        J[:3,j]=(Tp[:3,3]-Tm[:3,3])/(2*h); R=Tp[:3,:3]@Tm[:3,:3].T; J[3:,j]=100*Rotation.from_matrix(R).as_rotvec()/(2*h)
    s=np.linalg.svd(J,compute_uv=False); return s[0]/max(s[-1],1e-300)
def good(layers,delta,last):
    g=np.ones(len(layers[last]),bool)
    for i in range(last-1,-1,-1):
        if len(layers[i])==0 or len(layers[i+1])==0: g=np.zeros(len(layers[i]),bool); continue
        D=np.abs(layers[i][:,None,:]-layers[i+1][None,:,:]).max(axis=2)<=np.deg2rad(delta); g=(D&g[None,:]).any(axis=1)
    return g
def work(a):
    i,q0=a; T0=P.fk(q0); L0=P.in_limit_vectors(T0); out=[]
    gen=[k for k,s in enumerate(L0) if np.linalg.norm(s-q0)<1e-6]
    mg=np.degrees(np.minimum(L0-P.LO,P.HI-L0)); mrg=mg.min(axis=1); mn=(np.minimum(L0-P.LO,P.HI-L0)/(P.HI-P.LO)).min(axis=1)
    met=[dict(margin=mrg[k],margin_norm=mn[k],cond=cond(s),principal=bool(np.abs(s).max()<=np.pi+1e-9),gen=(k in gen)) for k,s in enumerate(L0)]
    for p in ALL:
        layers=[P.in_limit_vectors(T) for T in make_poses(T0,p)]; r={'ok':good(layers,5.0,100),'k50':good(layers,5.0,50)}
        for k in range(len(L0)): out.append(dict(pose=i,path=p,branch=k,n_vec=len(L0),ok=bool(r['ok'][k]),k50=bool(r['k50'][k]),**met[k]))
    return out
if __name__=='__main__':
    X=qmc.LatinHypercube(d=6,seed=SEED).random(N); mid=(P.LO+P.HI)/2; half=(P.HI-P.LO)/2; Q0=mid+(X*2-1)*0.8*half
    pd.DataFrame(np.degrees(Q0),columns=[f'q{j}_deg' for j in range(1,7)]).to_csv('irb120_configs.csv',index=False)
    with Pool(2) as pool: R=pool.map(work,list(enumerate(Q0)),chunksize=3)
    pd.DataFrame([x for r in R for x in r]).to_csv('irb120_graph_results.csv',index=False); print('done')
