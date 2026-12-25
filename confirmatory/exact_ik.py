import os,sys
HERE=os.path.dirname(os.path.abspath(__file__))
sys.path[:0]=[os.path.join(HERE,'source'),HERE]
os.chdir(HERE)
"""Exact (multistart-root, not restart-limited) IK branch enumeration for the G19 KR16-type chain.
Spherical wrist => wrist centre depends on q1..q3 only. Enumerate all roots mod 2pi of the 3-DOF
position problem, then all wrist solutions, then expand 2pi representations inside joint limits."""
import sys, itertools, numpy as np

import rehab_reaching_study as m
from scipy.optimize import least_squares
from scipy.spatial.transform import Rotation
TWO=2*np.pi
def wrap(a): return np.remainder(a+np.pi,TWO)-np.pi
def wc_of(q3):
    q=np.zeros(6); q[:3]=q3; T=m.fk(q); return T[:3,3]-T[:3,2]*m.D[5]
def dedup(roots,tol=1e-6):
    out=[]
    for r in roots:
        if not any(np.linalg.norm(wrap(r-o))<tol for o in out): out.append(r)
    return out
def arm_roots(pc,n=8):
    g=np.linspace(-np.pi,np.pi,n,endpoint=False)+np.pi/n
    roots=[]
    for s in itertools.product(g,g,g):
        r=least_squares(lambda x:wc_of(x)-pc,np.array(s),method='lm',xtol=1e-14,ftol=1e-14,gtol=1e-14)
        if np.linalg.norm(r.fun)<1e-7: roots.append(wrap(r.x))
    return dedup(roots)
def wrist_roots(q3,Rt,n=4):
    g=np.linspace(-np.pi,np.pi,n,endpoint=False)+np.pi/n
    roots=[]
    def res(w):
        q=np.r_[q3,w]; return Rotation.from_matrix(Rt@m.fk(q)[:3,:3].T).as_rotvec()
    for s in itertools.product(g,g,g):
        r=least_squares(res,np.array(s),method='lm',xtol=1e-14,ftol=1e-14,gtol=1e-14)
        if np.linalg.norm(r.fun)<1e-9: roots.append(wrap(r.x))
    return dedup(roots)
def reps(theta,lo,hi):
    return [theta+TWO*k for k in range(-3,4) if lo-1e-9<=theta+TWO*k<=hi+1e-9]
def enumerate_ik(T,n_arm=8,n_wr=4):
    """returns list of dict(branch_id, q (rad, in limits), geom=(arm root mod2pi, wrist root mod2pi))"""
    pc=T[:3,3]-T[:3,2]*m.D[5]; Rt=T[:3,:3]
    out=[]; bid=0
    for ar in arm_roots(pc,n_arm):
        # branch exists geometrically if some representation is within limits for q1..q3
        r1=reps(ar[0],m.LOWER[0],m.UPPER[0]); r2=reps(ar[1],m.LOWER[1],m.UPPER[1]); r3=reps(ar[2],m.LOWER[2],m.UPPER[2])
        wr=wrist_roots(ar,Rt,n_wr)
        for w in wr:
            geo_in_limits=False
            for a1,a2,a3 in itertools.product(r1,r2,r3):
                r4=reps(w[0],m.LOWER[3],m.UPPER[3]); r5=reps(w[1],m.LOWER[4],m.UPPER[4]); r6=reps(w[2],m.LOWER[5],m.UPPER[5])
                for a4,a5,a6 in itertools.product(r4,r5,r6):
                    q=np.array([a1,a2,a3,a4,a5,a6])
                    ep,er=m.pose_error(T,m.fk(q))
                    if np.linalg.norm(ep)<1e-6 and np.linalg.norm(er)<1e-9:
                        out.append(dict(branch=bid,q=q,arm=ar,wrist=w)); geo_in_limits=True
            if geo_in_limits: bid+=1
    return out
if __name__=='__main__':
    import time,pandas as pd
    C=pd.read_csv('G19_Initial_Configurations_Full_Precision.csv')
    row=C.iloc[0]; q0=np.deg2rad(row[[f'q{j}_deg' for j in range(1,7)]].values.astype(float)); T=m.fk(q0)
    t=time.time(); s=enumerate_ik(T); print(row.configuration,len(s),'solutions',len({x['branch'] for x in s}),'branches',time.time()-t,'s')
    print('contains generating q?',any(np.linalg.norm(x['q']-q0)<1e-6 for x in s))
