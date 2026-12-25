"""Independent check of the IRB 120 closed-form IK: multistart least squares on random poses; every numerical solution must match a closed-form branch (mod 2pi) and the closed form must return 8 branches."""
import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, irb120 as P
from scipy.optimize import least_squares
from scipy.spatial.transform import Rotation
print('fk(0) position mm',np.round(P.fk(np.zeros(6))[:3,3],3),'(ABB drawing: x=302+72=374, z=290+270+70=630)')
rng=np.random.default_rng(5); agree=0; tot=0
for t in range(6):
    q=P.LO+(P.HI-P.LO)*rng.uniform(.2,.8,6); T=P.fk(q); S=P.ik_all(T)
    def res(x): E=P.fk(x); return np.r_[(E[:3,3]-T[:3,3])/10, Rotation.from_matrix(E[:3,:3]@T[:3,:3].T).as_rotvec()*10]
    found=[]
    for _ in range(300):
        r=least_squares(res,rng.uniform(-np.pi,np.pi,6),xtol=1e-12,ftol=1e-12)
        if np.linalg.norm(res(r.x))<1e-6:
            x=P.wrap(r.x)
            if not any(np.linalg.norm(P.wrap(x-f))<1e-4 for f in found): found.append(x)
    m=sum(any(np.linalg.norm(P.wrap(f-s))<1e-4 for s in S) for f in found); agree+=(m==len(found)==len(S)); tot+=1
    print(f'pose {t}: closed form {len(S)}, numerical {len(found)}, matched {m}')
print('poses with identical branch sets:',agree,'of',tot)
