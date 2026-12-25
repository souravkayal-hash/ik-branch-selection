"""ABB IRB 120-type arm (fourth arm). Standard DH with joint offsets as published in the ARTE toolbox (arvc.umh.es, checked 19 Dec 2026) and a second source (drader.github.io IRB120 note); link dimensions 290, 270, 70, 302, 72 mm agree with ABB's product presentation.
a=[0,270,70,0,0,0] mm, d=[290,0,0,302,0,72] mm, alpha=[-90,0,-90,90,-90,0] deg, theta offsets [0,-90,0,0,0,180] deg. Limits (ABB product specification, deg): q1 +-165, q2 +-110, q3 -110..+70, q4 +-160, q5 +-120, q6 +-400.
Closed-form IK: wrist centre depends on q1..q3 only; wc(q1,q2,q3)=Rz(q1) Ry(s*q2) w(q3), w(q3)=wc(0,0,q3) (s calibrated); q1 from the constant y-offset, q3 from |wc|^2, q2 planar; wrist ZYZ."""
import numpy as np
ALPHA=np.array([-np.pi/2,0,-np.pi/2,np.pi/2,-np.pi/2,0]); A=np.array([0,270.,70.,0,0,0]); D=np.array([290.,0,0,302.,0,72.]); OFF=np.array([0,-np.pi/2,0,0,0,np.pi])
# Joint limits as published in the Corke Robotics Toolbox PUMA 560 model (standard DH, deg)
LO=np.deg2rad([-165,-110,-110,-160,-120,-400.]); HI=np.deg2rad([165,110,70,160,120,400.])
def rx(a): c,s=np.cos(a),np.sin(a); return np.array([[1,0,0],[0,c,-s],[0,s,c]])
def rz(a): c,s=np.cos(a),np.sin(a); return np.array([[c,-s,0],[s,c,0],[0,0,1]])
def ry(a): c,s=np.cos(a),np.sin(a); return np.array([[c,0,s],[0,1,0],[-s,0,c]])
def link(i,th):   # standard DH: Rz(th) Tz(d) Tx(a) Rx(alpha)
    th=th+OFF[i]; ct,st,ca,sa=np.cos(th),np.sin(th),np.cos(ALPHA[i]),np.sin(ALPHA[i])
    return np.array([[ct,-st*ca,st*sa,A[i]*ct],[st,ct*ca,-ct*sa,A[i]*st],[0,sa,ca,D[i]],[0,0,0,1]])
def fk(q,upto=6):
    T=np.eye(4)
    for i in range(upto): T=T@link(i,q[i])
    return T
_BASE=np.array([0,0,290.])
def wc(q): return fk(q,4)[:3,3]-_BASE
def wrap(x): return (np.asarray(x)+np.pi)%(2*np.pi)-np.pi
# calibration of the structure
_w0=lambda q3: wc(np.array([0,0,q3,0,0,0.]))
_s=None
def _calib():
    global _s
    q=np.array([0.3,0.5,-0.4,0,0,0.]); p=wc(q); w=_w0(q[2]); best=None
    for s in (1,-1):
        e=np.linalg.norm(rz(q[0])@ry(s*q[1])@w-p)
        if best is None or e<best[0]: best=(e,s)
    _s=best[1]; assert best[0]<1e-9,best
_calib()
# |w(q3)|^2 = K + P cos q3 + Q sin q3 (fit exactly from three samples)
_t=np.array([0.,1.,2.]); _M=np.c_[np.ones(3),np.cos(_t),np.sin(_t)]; _K,_P,_Q=np.linalg.solve(_M,[np.dot(_w0(t),_w0(t)) for t in _t])
_wy=_w0(0.)[1]
def arm_solutions(p):
    p=p-_BASE; out=[]; r2=np.dot(p,p); amp=np.hypot(_P,_Q)
    c=(r2-_K)/amp
    if abs(c)>1+1e-9: return out
    c=np.clip(c,-1,1); ph=np.arctan2(_Q,_P)
    q3s=[ph+np.arccos(c),ph-np.arccos(c)]
    h=np.hypot(p[0],p[1])
    if abs(_wy)>h+1e-9: return out
    q1s=[np.arctan2(p[1],p[0])-np.arcsin(np.clip(_wy/h,-1,1)) if False else None]
    # -px sin q1 + py cos q1 = wy  ->  h sin(phi-q1)=wy with phi=atan2(py,px)
    phi=np.arctan2(p[1],p[0]); a=np.arcsin(np.clip(_wy/h,-1,1)); q1s=[phi-a,phi-(np.pi-a)]
    for q1 in q1s:
        u=rz(-q1)@p
        for q3 in q3s:
            w=_w0(q3)
            # u = Ry(s q2) w : planar rotation in x-z
            th=np.arctan2(u[2],u[0])-np.arctan2(w[2],w[0])   # Ry(a) maps (x,z) by angle -a: find s*q2
            # Ry(a)w: x'=cos a wx+sin a wz ; z'=-sin a wx+cos a wz  => angle of (x',z') = angle(w) - a
            a_=-th; q2=_s*a_
            if np.linalg.norm(rz(q1)@ry(_s*q2)@w-p)<1e-6: out.append((wrap(q1),wrap(q2),wrap(q3)))
    return out
def ik_all(T,tol=1e-7):
    R=T[:3,:3]; p=T[:3,3]; sols=[]
    pw=p-R@np.array([0,0,D[5]])
    for q1,q2,q3 in arm_solutions(pw):
        q=np.array([q1,q2,q3,0,0,0.]); R03=fk(q,3)[:3,:3]; M=R03.T@R   # = Ry(q4)Rz(q5)Ry(q6)
        s5=np.hypot(M[0,2],M[1,2])   # M = Rz(q4) Ry(-q5) Rz(q6) = Rz(a) Ry(b) Rz(c), b=-q5
        if s5<1e-9:
            if M[2,2]<0: continue
            cand=[(0.0,0.0,np.arctan2(M[1,0],M[0,0]))]
        else:
            b=np.arctan2(s5,M[2,2]); cand=[(np.arctan2(M[1,2],M[0,2]),-b,np.arctan2(M[2,1],-M[2,0])),(np.arctan2(-M[1,2],-M[0,2]),b,np.arctan2(-M[2,1],M[2,0]))]
        for q4,q5,q6 in cand:
            qq=np.array([q1,q2,q3,wrap(q4),wrap(q5),wrap(q6-OFF[5])]); E=fk(qq)
            if np.linalg.norm(E[:3,3]-p)<tol*1e3 and np.linalg.norm(E[:3,:3]-R)<1e-6: sols.append(qq)
    return np.array(sols).reshape(-1,6)
def in_limit_vectors(T):
    """every 2pi representation of every branch inside the joint limits"""
    out=[]
    for s in ik_all(T):
        reps=[[x+2*np.pi*k for k in (-1,0,1) if LO[j]-1e-12<=x+2*np.pi*k<=HI[j]+1e-12] for j,x in enumerate(s)]
        if any(len(r)==0 for r in reps): continue
        g=np.array(np.meshgrid(*reps,indexing='ij')).reshape(6,-1).T; out.append(g)
    return np.vstack(out) if out else np.zeros((0,6))
if __name__=='__main__':
    rng=np.random.default_rng(1); ok=0; cnt=[]; bad=0
    for _ in range(2000):
        q=LO+(HI-LO)*rng.uniform(.1,.9,6); T=fk(q); S=ik_all(T); cnt.append(len(S))
        if any(np.linalg.norm(wrap(s-q))<1e-5 for s in S): ok+=1
        else: bad+=1
    print('generating solution recovered',ok,'of 2000; solution counts',np.bincount(cnt).tolist(),'mean',np.mean(cnt))
    print('s=',_s,'K,P,Q',_K,_P,_Q,'wy',_wy)
