"""Exploratory executor-style outcome for the PUMA-type arm, the UR5e-type arm (+-180 and +-360) and the task cell, on the fresh PLAN6 poses.
Same executor as exec_irb120.py (seeded damped-least-squares IK, 0.1 mm / 1e-3 rad, joint limits, 10 deg jump). The executor outcome replaces the graph outcome in a copy of the PLAN6 run CSVs; margin and condition number are unchanged.
Usage: python3 -I exec_arms.py puma|ur180|ur360|task"""
import os,sys
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
which=sys.argv[1]
import numpy as np,pandas as pd
from scipy.stats import qmc
def fkb(q,ALPHA,A,D,OFF):
    N=q.shape[0]; T=np.tile(np.eye(4),(N,1,1))
    for i in range(6):
        th=q[:,i]+OFF[i]; ct,st=np.cos(th),np.sin(th); ca,sa=np.cos(ALPHA[i]),np.sin(ALPHA[i])
        L=np.zeros((N,4,4)); L[:,0,0]=ct; L[:,0,1]=-st*ca; L[:,0,2]=st*sa; L[:,0,3]=A[i]*ct
        L[:,1,0]=st; L[:,1,1]=ct*ca; L[:,1,2]=-ct*sa; L[:,1,3]=A[i]*st; L[:,2,1]=sa; L[:,2,2]=ca; L[:,2,3]=D[i]; L[:,3,3]=1
        T=T@L
    return T
def rvec(Re):
    tr=np.clip((np.trace(Re,axis1=1,axis2=2)-1)/2,-1,1); ang=np.arccos(tr); s=np.sin(ang); k=np.where(s>1e-9,ang/np.maximum(s,1e-12),1.0)
    er=0.5*np.stack([Re[:,2,1]-Re[:,1,2],Re[:,0,2]-Re[:,2,0],Re[:,1,0]-Re[:,0,1]],axis=1); return er*k[:,None]
def err(T,Tt):
    ep=(Tt[:3,3]-T[:,:3,3])/1000.0; return np.concatenate([ep,rvec(Tt[:3,:3]@np.transpose(T[:,:3,:3],(0,2,1)))],axis=1)
def make_runner(ALPHA,A,D,OFF,LO,HI):
    F=lambda q:fkb(q,ALPHA,A,D,OFF)
    def jac(q,T0):
        N=q.shape[0]; h=1e-6; J=np.zeros((N,6,6))
        for j in range(6):
            dq=q.copy(); dq[:,j]+=h; Tp=F(dq)
            J[:,:3,j]=(Tp[:,:3,3]-T0[:,:3,3])/1000.0/h
            Rd=Tp[:,:3,:3]@np.transpose(T0[:,:3,:3],(0,2,1)); J[:,3:,j]=0.5*np.stack([Rd[:,2,1]-Rd[:,1,2],Rd[:,0,2]-Rd[:,2,0],Rd[:,1,0]-Rd[:,0,1]],axis=1)/h
        return J
    LAM=1e-2; CLIP=np.deg2rad(3.0)
    def run(Q0,Ts):
        n=len(Q0); q=Q0.copy(); alive=np.ones(n,bool); maxj=np.zeros(n)
        for k in range(1,len(Ts)):
            idx=np.where(alive)[0]
            if len(idx)==0: break
            qk=q[idx].copy(); prev=qk.copy()
            for it in range(10):
                T=F(qk); e=err(T,Ts[k])
                if (np.abs(e[:,:3]).max(axis=1)<1e-4).all() and (np.abs(e[:,3:]).max(axis=1)<1e-3).all(): break
                J=jac(qk,T); JT=np.transpose(J,(0,2,1)); dq=np.einsum('nij,nj->ni',JT,np.linalg.solve(J@JT+LAM**2*np.eye(6),e[:,:,None])[:,:,0])
                m=np.abs(dq).max(axis=1,keepdims=True); qk=qk+dq*np.minimum(1,CLIP/np.maximum(m,1e-12))
            e=err(F(qk),Ts[k]); conv=(np.abs(e[:,:3]).max(axis=1)<1e-4)&(np.abs(e[:,3:]).max(axis=1)<1e-3)
            inl=((qk>=LO-1e-9)&(qk<=HI+1e-9)).all(axis=1); jump=np.abs(qk-prev).max(axis=1)
            maxj[idx]=np.maximum(maxj[idx],jump); alive[idx[~((conv)&inl)]]=False; q[idx]=qk
        return alive&(maxj<=np.deg2rad(10))
    return run
Z=np.zeros(6); N=150
if which=='puma':
    os.environ['G19_SEED']='20270501'; import run_puma as M; P=M.P
    run=make_runner(P.ALPHA,P.A,P.D,Z,P.LO,P.HI); vec=P.in_limit_vectors; fk=P.fk; mk=M.make_poses; paths=M.ALL
    X=qmc.LatinHypercube(d=6,seed=20270501).random(N); mid=(P.LO+P.HI)/2; half=(P.HI-P.LO)/2; Q0=mid+(X*2-1)*0.8*half
    src=f'{HERE}/run_puma/puma_graph_results.csv'; items=list(enumerate(Q0)); kind='long'; okcol='ok'; outn='puma_graph_results.csv'
elif which in('ur180','ur360'):
    lim=which[2:]; os.environ['G19_SEED']='20270502'; sys.argv=['x',lim]
    if lim=='360': import run_arm2_full as M
    else: import run_arm2 as M
    U=M.U; L=np.deg2rad(float(lim)); run=make_runner(U.AL,U.A,U.D,Z,np.full(6,-L),np.full(6,L)); vec=M.lim_ik; fk=U.fk; mk=M.make_poses; paths=M.ALL
    X=qmc.LatinHypercube(d=6,seed=20270502).random(N); Q0=(X*2-1)*np.deg2rad(144.0)
    src=f'{HERE}/run_ur/'+('ur5e_graph_results_full360.csv' if lim=='360' else 'ur5e_graph_results_lim180.csv'); items=list(enumerate(Q0)); kind='long'; okcol='ok_d5'; outn=os.path.basename(src)
else:
    os.environ['G19_SEED']='20270503'; sys.argv=['x','360','100']; import task_paths as M; U=M.U
    L=np.deg2rad(360.); run=make_runner(U.AL,U.A,U.D,Z,np.full(6,-L),np.full(6,L)); vec=M.lim_ik; paths=M.PATHS
    from scipy.spatial.transform import Rotation
    r=np.random.default_rng(20270503); items=list(enumerate([(r.uniform(.30,.60),r.uniform(-.30,.30),r.uniform(.20,.45),r.uniform(-90,90)) for _ in range(100)]))
    src=f'{HERE}/run_task/task_paths_360.csv'; kind='wide'; outn='task_paths_360.csv'
out=f'{HERE}/run_exec_{which}'; os.makedirs(out,exist_ok=True)
def work(a):
    i,q0=a
    if which=='task':
        x,y,z,yaw=q0; R0=Rotation.from_euler('x',180,degrees=True).as_matrix()@Rotation.from_euler('z',yaw,degrees=True).as_matrix(); p0=np.array([x,y,z])*1000; T0=np.eye(4); T0[:3,:3]=R0; T0[:3,3]=p0
        L0=vec(T0); res={}
        if len(L0)==0: return res
        for pn in paths: res[pn]=run(L0,M.build(p0,R0,pn))
        return {(i,pn,k):bool(res[pn][k]) for pn in paths for k in range(len(L0))}
    T0=fk(q0); L0=vec(T0); res={}
    for pn in paths: res[pn]=run(L0,mk(T0,pn))
    return {(i,pn,k):bool(res[pn][k]) for pn in paths for k in range(len(L0))}
if __name__=='__main__':
    from multiprocessing import Pool
    import time; t=time.time()
    with Pool(2) as pool: R=pool.map(work,items,chunksize=2)
    ex={}
    for d in R: ex.update(d)
    df=pd.read_csv(src)
    if kind=='long':
        g=df[okcol].values.copy(); df[okcol]=[ex[(p,pa,b)] for p,pa,b in zip(df.pose,df.path,df.branch)]
    else:
        g=None
        for pn in paths: df[pn]=[ex[(p,pn,b)] for p,b in zip(df.pose,df.branch)]
    df.to_csv(f'{out}/{outn}',index=False)
    if kind=='long': print(which,'agreement with graph',round((g==df[okcol].values).mean(),4),'pairs',len(df),round(time.time()-t),'s')
    else: print(which,'done',len(df),round(time.time()-t),'s')
