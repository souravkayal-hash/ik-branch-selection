"""Closed-form IK enumeration for the G19 KR16-type chain (spherical wrist, planar 2R arm).
q1 from the azimuth of the wrist centre (two choices), q3 from the law of cosines (two choices), q2 from the
planar angle, wrist from a ZYZ decomposition (two choices). All 2*pi representations inside the limits are
expanded and every vector is checked by forward kinematics (1e-6 mm, 1e-9 rad), as in exact_ik.py."""
import os,sys
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[os.path.join(HERE,'source'),HERE]
import numpy as np, itertools
import rehab_reaching_study as m
TWO=2*np.pi
def wrap(a): return np.remainder(a+np.pi,TWO)-np.pi
def _wc0(q2,q3):
    q=np.zeros(6); q[1]=q2; q[2]=q3; T=m.fk(q); return T[:3,3]-T[:3,2]*m.D[5]
S=np.array([260.,0.,675.])
# calibration of r^2(q3) = P + Q cos q3 + Rr sin q3 (independent of q2)
_q3s=np.array([0.,1.,2.,3.,4.,5.]); _r2=np.array([np.sum((_wc0(0.,t)-S)**2) for t in _q3s])
_X=np.c_[np.ones(6),np.cos(_q3s),np.sin(_q3s)]; P_,Q_,R_=np.linalg.lstsq(_X,_r2,rcond=None)[0]
def _phi(v): return np.arctan2(v[2],v[0])
# direction of q2 in the (x,z) plane
_s=1.0 if abs(wrap(_phi(_wc0(0.3,0.5)-S)-_phi(_wc0(0.,0.5)-S)-0.3))<1e-9 else -1.0
RX=lambda a: np.array([[1,0,0],[0,np.cos(a),-np.sin(a)],[0,np.sin(a),np.cos(a)]])
Rx180=np.diag([1.,-1.,-1.])
def reps(theta,lo,hi): return [theta+TWO*k for k in range(-3,4) if lo-1e-9<=theta+TWO*k<=hi+1e-9]
def enumerate_ik_fast(T,check=True):
    pc=T[:3,3]-T[:3,2]*m.D[5]; Rt=T[:3,:3]; out=[]; bid=0
    th=np.arctan2(pc[1],pc[0]); rho=np.hypot(pc[0],pc[1])
    for q1,u in ((wrap(-th),rho),(wrap(-th+np.pi),-rho)):
        d=np.array([u-S[0],0.,pc[2]-S[2]]); r2=d@d
        A=np.hypot(Q_,R_); c=(r2-P_)/A
        if abs(c)>1+1e-12: continue
        c=np.clip(c,-1,1); base=np.arctan2(R_,Q_)
        for q3 in (wrap(base+np.arccos(c)),wrap(base-np.arccos(c))):
            q2=wrap(_s*(_phi(d)-_phi(_wc0(0.,q3)-S)))
            R03=np.eye(3)
            for i,qi in enumerate((q1,q2,q3)): R03=R03@m.dh_modified(m.A[i],m.ALPHA[i],m.D[i],qi+m.OFFSET[i])[:3,:3]
            Rw=R03.T@Rt
            Mz=RX(np.pi/2).T@Rw@Rx180
            b=np.arctan2(np.hypot(Mz[0,2],Mz[1,2]),Mz[2,2]); wr=[]
            if abs(np.sin(b))<1e-9:   # wrist singularity: one representative
                wr.append((np.arctan2(Mz[1,0],Mz[0,0]),b,0.0))
            else:
                wr.append((np.arctan2(Mz[1,2],Mz[0,2]),b,np.arctan2(Mz[2,1],-Mz[2,0])))
                wr.append((np.arctan2(-Mz[1,2],-Mz[0,2]),-b,np.arctan2(-Mz[2,1],Mz[2,0])))
            for al,be,ga in wr:
                q4,q5,q6=al,be,wrap(-ga-np.pi/2)
                found=False
                for a1,a2,a3 in itertools.product(reps(q1,m.LOWER[0],m.UPPER[0]),reps(q2,m.LOWER[1],m.UPPER[1]),reps(q3,m.LOWER[2],m.UPPER[2])):
                    for a4,a5,a6 in itertools.product(reps(wrap(q4),m.LOWER[3],m.UPPER[3]),reps(wrap(q5),m.LOWER[4],m.UPPER[4]),reps(q6,m.LOWER[5],m.UPPER[5])):
                        q=np.array([a1,a2,a3,a4,a5,a6]); ep,er=m.pose_error(T,m.fk(q))
                        if np.linalg.norm(ep)<1e-6 and np.linalg.norm(er)<1e-9:
                            out.append(dict(branch=bid,q=q,arm=np.array([q1,q2,q3]),wrist=np.array([wrap(q4),wrap(q5),q6]))); found=True
                if found: bid+=1
    return out
if __name__=='__main__':
    import pickle,time
    X=pickle.load(open(os.path.join(HERE,'exact_solutions.pkl'),'rb')); import pandas as pd
    C=pd.read_csv(os.path.join(HERE,'confirm_configs.csv'))
    bad=0; nb=0; nv=0; t=time.time()
    for k,v in X.items():
        s=enumerate_ik_fast(m.fk(v['q0'])); ref=v['sols']
        okv=len(s)==len(ref) and all(any(np.linalg.norm(a['q']-b['q'])<1e-6 for b in s) for a in ref)
        okb=len({x['branch'] for x in s})==len({x['branch'] for x in ref})
        if not(okv and okb): bad+=1; print('MISMATCH',k,len(s),len(ref),len({x['branch'] for x in s}),len({x['branch'] for x in ref}))
        nb+=len({x['branch'] for x in s}); nv+=len(s)
    print('poses',len(X),'mismatches',bad,'branches',nb,'vectors',nv,'time/pose',(time.time()-t)/len(X))
