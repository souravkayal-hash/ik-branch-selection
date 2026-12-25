"""Exploratory executor-style outcome for the IRB 120-type arm (not the layered graph).
For each start vector and each of the eight paths, waypoint-by-waypoint damped-least-squares IK is seeded from the previous joint state, as a Cartesian-path executor does. A chain succeeds if every waypoint converges (position < 0.1 mm, orientation < 1e-3 rad), every state stays inside the joint limits, and no joint moves more than the jump threshold between waypoints (10 deg; a 5 deg variant is also stored).
Same 150 poses and same eight paths as PLAN7 (seed 20270601). Usage: python3 -I exec_irb120.py <outdir> [npose]"""
import os,sys
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
out=sys.argv[1]; NP=int(sys.argv[2]) if len(sys.argv)>2 else 150
os.makedirs(out,exist_ok=True)
import numpy as np,pandas as pd
os.environ['G19_SEED']='20270601'; os.environ['NPOSE']=str(NP)
import run_irb120 as R
P=R.P; os.chdir(out)
ALPHA,A,D,OFF=P.ALPHA,P.A,P.D,P.OFF
def fkb(q):
    N=q.shape[0]; T=np.tile(np.eye(4),(N,1,1))
    for i in range(6):
        th=q[:,i]+OFF[i]; ct,st=np.cos(th),np.sin(th); ca,sa=np.cos(ALPHA[i]),np.sin(ALPHA[i])
        L=np.zeros((N,4,4)); L[:,0,0]=ct; L[:,0,1]=-st*ca; L[:,0,2]=st*sa; L[:,0,3]=A[i]*ct
        L[:,1,0]=st; L[:,1,1]=ct*ca; L[:,1,2]=-ct*sa; L[:,1,3]=A[i]*st; L[:,2,1]=sa; L[:,2,2]=ca; L[:,2,3]=D[i]; L[:,3,3]=1
        T=T@L
    return T
def err(T,Tt):
    ep=(Tt[:3,3]-T[:,:3,3])/1000.0
    Re=Tt[:3,:3]@np.transpose(T[:,:3,:3],(0,2,1)); # rotation error in base frame
    er=0.5*np.stack([Re[:,2,1]-Re[:,1,2],Re[:,0,2]-Re[:,2,0],Re[:,1,0]-Re[:,0,1]],axis=1)
    # use rotvec for accuracy
    tr=np.clip((np.trace(Re,axis1=1,axis2=2)-1)/2,-1,1); ang=np.arccos(tr); s=np.sin(ang); k=np.where(s>1e-9,ang/np.maximum(s,1e-12),1.0)
    return np.concatenate([ep,er*k[:,None]],axis=1)
def jac(q,T0):
    N=q.shape[0]; h=1e-6; J=np.zeros((N,6,6))
    for j in range(6):
        dq=q.copy(); dq[:,j]+=h; Tp=fkb(dq)
        dp=(Tp[:,:3,3]-T0[:,:3,3])/1000.0/h
        Rd=Tp[:,:3,:3]@np.transpose(T0[:,:3,:3],(0,2,1)); dr=0.5*np.stack([Rd[:,2,1]-Rd[:,1,2],Rd[:,0,2]-Rd[:,2,0],Rd[:,1,0]-Rd[:,0,1]],axis=1)/h
        J[:,:3,j]=dp; J[:,3:,j]=dr
    return J
LO,HI=P.LO,P.HI; LAM=1e-2; CLIP=np.deg2rad(3.0)
def run_chains(Q0,Ts):
    n=len(Q0); q=Q0.copy(); alive=np.ones(n,bool); maxj=np.zeros(n)
    for k in range(1,len(Ts)):
        idx=np.where(alive)[0]
        if len(idx)==0: break
        qk=q[idx].copy(); prev=qk.copy()
        for it in range(10):
            T=fkb(qk); e=err(T,Ts[k])
            if (np.abs(e[:,:3]).max(axis=1)<1e-4).all() and (np.abs(e[:,3:]).max(axis=1)<1e-3).all(): break
            J=jac(qk,T); JT=np.transpose(J,(0,2,1)); dq=np.einsum('nij,nj->ni',JT,np.linalg.solve(J@JT+LAM**2*np.eye(6),e[:,:,None])[:,:,0])
            m=np.abs(dq).max(axis=1,keepdims=True); dq=dq*np.minimum(1,CLIP/np.maximum(m,1e-12)); qk=qk+dq
        e=err(fkb(qk),Ts[k]); conv=(np.abs(e[:,:3]).max(axis=1)<1e-4)&(np.abs(e[:,3:]).max(axis=1)<1e-3)
        inl=((qk>=LO-1e-9)&(qk<=HI+1e-9)).all(axis=1); jump=np.abs(qk-prev).max(axis=1)
        okk=conv&inl; maxj[idx]=np.maximum(maxj[idx],jump); alive[idx[~okk]]=False; q[idx]=qk
    return alive,maxj
def work(a):
    i,q0=a; T0=P.fk(q0); L0=P.in_limit_vectors(T0); outr=[]
    mg=np.degrees(np.minimum(L0-P.LO,P.HI-L0)); mrg=mg.min(axis=1); mn=(np.minimum(L0-P.LO,P.HI-L0)/(P.HI-P.LO)).min(axis=1)
    met=[dict(margin=mrg[k],margin_norm=mn[k],cond=R.cond(s),principal=bool(np.abs(s).max()<=np.pi+1e-9)) for k,s in enumerate(L0)]
    for p in R.ALL:
        Ts=R.make_poses(T0,p); alive,maxj=run_chains(L0,Ts)
        ok10=alive&(maxj<=np.deg2rad(10)); ok5=alive&(maxj<=np.deg2rad(5))
        for k in range(len(L0)): outr.append(dict(pose=i,path=p,branch=k,n_vec=len(L0),ok=bool(ok10[k]),ok5=bool(ok5[k]),conv_only=bool(alive[k]),**met[k]))
    return outr
if __name__=='__main__':
    from multiprocessing import Pool
    from scipy.stats import qmc
    X=qmc.LatinHypercube(d=6,seed=20270601).random(150)[:NP]; mid=(P.LO+P.HI)/2; half=(P.HI-P.LO)/2; Q0=mid+(X*2-1)*0.8*half
    pd.DataFrame(np.degrees(Q0),columns=[f'q{j}_deg' for j in range(1,7)]).to_csv('irb120_configs.csv',index=False)
    import time; t=time.time()
    with Pool(2) as pool: res=pool.map(work,list(enumerate(Q0)),chunksize=1)
    pd.DataFrame([x for r in res for x in r]).to_csv('irb120_graph_results.csv',index=False); print('done',NP,round(time.time()-t),'s')
