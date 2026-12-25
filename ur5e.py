"""UR5e-type six-axis arm (standard DH, public datasheet values), closed-form IK, mod 2*pi.
Wrist is NOT spherical (offsets d4, d5). Joint limits +-360 deg on every joint (datasheet)."""
import numpy as np, itertools
A=np.array([0,-425.0,-392.2,0,0,0]); D=np.array([162.5,0,0,133.3,99.7,99.6]); AL=np.array([np.pi/2,0,0,np.pi/2,-np.pi/2,0])
LOWER=np.deg2rad([-360]*6); UPPER=np.deg2rad([360]*6)
TWO=2*np.pi
def wrap(a): return np.remainder(np.asarray(a)+np.pi,TWO)-np.pi
def dh(a,al,d,th):
    ca,sa,ct,st=np.cos(al),np.sin(al),np.cos(th),np.sin(th)
    return np.array([[ct,-st*ca,st*sa,a*ct],[st,ct*ca,-ct*sa,a*st],[0,sa,ca,d],[0,0,0,1.]])
def fk(q):
    T=np.eye(4)
    for i in range(6): T=T@dh(A[i],AL[i],D[i],q[i])
    return T
def perr(T1,T2):
    ep=np.linalg.norm(T1[:3,3]-T2[:3,3]); R=T1[:3,:3].T@T2[:3,:3]
    er=np.arctan2(np.linalg.norm(np.array([R[2,1]-R[1,2],R[0,2]-R[2,0],R[1,0]-R[0,1]])/2),(np.trace(R)-1)/2); return ep,er
def _res(q,T):
    Tc=fk(q); R=T[:3,:3]@Tc[:3,:3].T
    w=np.array([R[2,1]-R[1,2],R[0,2]-R[2,0],R[1,0]-R[0,1]])/2
    return np.r_[T[:3,3]-Tc[:3,3],100.0*w]
def polish(q,T,it=4):
    for _ in range(it):
        r=_res(q,T)
        if np.linalg.norm(r)<1e-11: break
        J=np.zeros((6,6)); h=1e-7
        for j in range(6):
            dq=np.zeros(6); dq[j]=h; J[:,j]=(_res(q+dq,T)-_res(q-dq,T))/(2*h)
        try: q=q-np.linalg.solve(J,r)
        except np.linalg.LinAlgError: break
    return q
def ik_all(T,tol_mm=1e-6,tol_rad=1e-9):
    """all IK solutions modulo 2*pi (angles wrapped to (-pi,pi]); returns array (n,6)."""
    sols=[]; p06=T[:3,3]; p05=T@np.array([0,0,-D[5],1.0]); p05=p05[:3]
    r=np.hypot(p05[0],p05[1])
    if r<abs(D[3])-1e-9: return np.zeros((0,6))
    for s1 in (1,-1):
        th1=np.arctan2(p05[1],p05[0])+s1*np.arccos(np.clip(D[3]/r,-1,1))+np.pi/2
        c5=(p06[0]*np.sin(th1)-p06[1]*np.cos(th1)-D[3])/D[5]
        if abs(c5)>1+1e-9: continue
        for s5 in (1,-1):
            th5=s5*np.arccos(np.clip(c5,-1,1))
            T01=dh(A[0],AL[0],D[0],th1); T16=np.linalg.inv(T01)@T; T61=np.linalg.inv(T16)
            if abs(np.sin(th5))<1e-9: th6=0.0
            else: th6=np.arctan2(-T61[1,2]/np.sin(th5),T61[0,2]/np.sin(th5))
            T45=dh(A[4],AL[4],D[4],th5); T56=dh(A[5],AL[5],D[5],th6)
            T14=T01.T@np.eye(4)  # placeholder to keep shapes explicit
            T14=np.linalg.inv(T01)@T@np.linalg.inv(T45@T56)
            p13=T14@np.array([0,-D[3],0,1.0]); p13=p13[:3]; L=np.linalg.norm(p13)
            c3=(L*L-A[1]**2-A[2]**2)/(2*A[1]*A[2])
            if abs(c3)>1+1e-9: continue
            for s3 in (1,-1):
                th3=s3*np.arccos(np.clip(c3,-1,1))
                th2=np.arctan2(-p13[1],-p13[0])-np.arctan2(abs(A[2])*np.sin(th3),abs(A[1])+abs(A[2])*np.cos(th3))
                T12=dh(A[1],AL[1],D[1],th2); T23=dh(A[2],AL[2],D[2],th3)
                T34=np.linalg.inv(T12@T23)@np.linalg.inv(T01)@T14@np.eye(4)
                T34=np.linalg.inv(T01@T12@T23)@T@np.linalg.inv(T45@T56)
                th4=np.arctan2(T34[1,0],T34[0,0])
                q=np.array([th1,th2,th3,th4,th5,th6]); ep,er=perr(T,fk(wrap(q)))
                if ep<1e-3 and er<1e-5: q=polish(q,T)
                q=wrap(q); ep,er=perr(T,fk(q))
                if ep<tol_mm and er<tol_rad and not any(np.linalg.norm(wrap(q-s))<1e-6 for s in sols): sols.append(q)
    return np.array(sols).reshape(-1,6)
if __name__=='__main__':
    rng=np.random.default_rng(1); miss=0; mx=0; tot=0
    for _ in range(3000):
        q0=wrap(rng.uniform(-np.pi,np.pi,6)*0.8); T=fk(q0); S=ik_all(T)
        if not any(np.linalg.norm(wrap(q0-s))<1e-6 for s in S): miss+=1
        mx=max(mx,len(S)); tot+=len(S)
    print('poses 3000 generating solution missed in',miss,'max solutions',mx,'mean',tot/3000)
