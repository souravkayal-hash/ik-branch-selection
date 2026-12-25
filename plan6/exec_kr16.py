"""Exploratory executor-style outcome for the KR16-type arm on the PLAN2 confirmatory poses (150 poses, 8 paths).
Same executor as exec_irb120.py / exec_arms.py (seeded damped-least-squares IK, 0.1 mm / 1e-3 rad, joint limits, 10 deg jump),
using the modified-DH (Craig) model of rehab_reaching_study.py. Replaces ok_d5 of graph_results_long.csv in a copy.
Usage: python3 -I exec_kr16.py [outdir]"""
import os,sys,time
HERE=os.path.dirname(os.path.abspath(__file__)); CONF=os.path.join(os.path.dirname(HERE),'confirmatory')
sys.path[:0]=[os.path.join(CONF,'source'),CONF]
OUT=os.path.abspath(sys.argv[1]) if len(sys.argv)>1 else os.path.join(HERE,'results_executor_kr16')
import numpy as np,pandas as pd
import rehab_reaching_study as m, track2 as t2
os.chdir(CONF)
A,AL,D,OFF,LO,HI=m.A,m.ALPHA,m.D,m.OFFSET,m.LOWER,m.UPPER
def F(q):
    N=q.shape[0]; T=np.tile(np.eye(4),(N,1,1))
    for i in range(6):
        th=q[:,i]+OFF[i]; ct,st=np.cos(th),np.sin(th); ca,sa=np.cos(AL[i]),np.sin(AL[i])
        L=np.zeros((N,4,4)); L[:,0,0]=ct; L[:,0,1]=-st; L[:,0,3]=A[i]
        L[:,1,0]=st*ca; L[:,1,1]=ct*ca; L[:,1,2]=-sa; L[:,1,3]=-D[i]*sa
        L[:,2,0]=st*sa; L[:,2,1]=ct*sa; L[:,2,2]=ca; L[:,2,3]=D[i]*ca; L[:,3,3]=1
        T=T@L
    return T
def rvec(Re):
    tr=np.clip((np.trace(Re,axis1=1,axis2=2)-1)/2,-1,1); ang=np.arccos(tr); s=np.sin(ang); k=np.where(s>1e-9,ang/np.maximum(s,1e-12),1.0)
    er=0.5*np.stack([Re[:,2,1]-Re[:,1,2],Re[:,0,2]-Re[:,2,0],Re[:,1,0]-Re[:,0,1]],axis=1); return er*k[:,None]
def err(T,Tt):
    ep=(Tt[:3,3]-T[:,:3,3])/1000.0; return np.concatenate([ep,rvec(Tt[:3,:3]@np.transpose(T[:,:3,:3],(0,2,1)))],axis=1)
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
            mm=np.abs(dq).max(axis=1,keepdims=True); qk=qk+dq*np.minimum(1,CLIP/np.maximum(mm,1e-12))
        e=err(F(qk),Ts[k]); conv=(np.abs(e[:,:3]).max(axis=1)<1e-4)&(np.abs(e[:,3:]).max(axis=1)<1e-3)
        inl=((qk>=LO-1e-9)&(qk<=HI+1e-9)).all(axis=1); jump=np.abs(qk-prev).max(axis=1)
        maxj[idx]=np.maximum(maxj[idx],jump); alive[idx[~(conv&inl)]]=False; q[idx]=qk
    return alive&(maxj<=np.deg2rad(10))
ALL=t2.ALL
def poses(T0,p): return m.path_poses(T0,p)[1] if p in m.PATHS else t2.hard_poses(T0,p)
G=pd.read_csv('graph_results_long.csv'); C=pd.read_csv('confirm_configs.csv')
def work(i):
    row=C.iloc[i]; cid=row.configuration; T0=m.fk(np.deg2rad(row[[f'q{j}_deg' for j in range(1,7)]].values.astype(float)))
    res={}
    for p in ALL:
        s=G[(G.configuration==cid)&(G.path==p)]; Q=np.deg2rad(s[[f'q{j}_deg' for j in range(1,7)]].values)
        ok=run(Q,poses(T0,p)) if len(Q) else np.zeros(0,bool); res[p]=pd.Series(ok,index=s.index)
    return pd.concat(res.values())
if __name__=='__main__':
    from multiprocessing import Pool
    t=time.time()
    with Pool(2) as pool: R=pool.map(work,range(len(C)),chunksize=2)
    ex=pd.concat(R).sort_index(); g=G.ok_d5.values.copy(); G2=G.copy(); G2['ok_d5']=ex.loc[G.index].values.astype(bool)
    os.makedirs(OUT,exist_ok=True); G2.to_csv(f'{OUT}/graph_results_long_executor.csv',index=False)
    print('kr16 agreement with graph',round((g==G2.ok_d5.values).mean(),4),'pairs',len(G),round(time.time()-t),'s')
