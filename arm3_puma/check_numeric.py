"""Independent check: multistart least-squares enumeration (rotvec residual) vs the closed form, distinct solutions modulo 2pi, on 6 poses."""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np; from scipy.optimize import least_squares; from scipy.spatial.transform import Rotation as Rot
import puma as P
rng=np.random.default_rng(3)
def res(q,T):
    E=P.fk(q); return np.r_[(E[:3,3]-T[:3,3])/100, Rot.from_matrix(E[:3,:3].T@T[:3,:3]).as_rotvec()]
for k in range(6):
    q=P.LO+(P.HI-P.LO)*rng.uniform(.1,.9,6); T=P.fk(q); found=[]
    for s in range(400):
        r=least_squares(res,rng.uniform(-np.pi,np.pi,6),args=(T,),xtol=1e-12,ftol=1e-12,gtol=1e-12)
        if np.linalg.norm(r.fun)<1e-8:
            z=P.wrap(r.x)
            if not any(np.linalg.norm(P.wrap(z-f))<1e-5 for f in found): found.append(z)
    cf=P.ik_all(T); match=all(any(np.linalg.norm(P.wrap(c-f))<1e-5 for f in found) for c in cf)
    print(f'pose {k}: closed form {len(cf)}, numeric {len(found)}, closed-form set contained in numeric: {match}')
