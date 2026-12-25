import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, itertools, ur5e as U
from scipy.spatial.transform import Rotation
def RES(x,T):
    Tc=U.fk(x); return np.r_[T[:3,3]-Tc[:3,3],100*Rotation.from_matrix(T[:3,:3]@Tc[:3,:3].T).as_rotvec()]
from scipy.optimize import least_squares
rng=np.random.default_rng(5); g=np.linspace(-np.pi,np.pi,3,endpoint=False)+np.pi/3
seeds=list(itertools.product(g,repeat=6)); bad=0
for n in range(6):
    q0=U.wrap(rng.uniform(-np.pi,np.pi,6)*0.8); T=U.fk(q0); S=U.ik_all(T); found=[]
    for s in seeds:
        r=least_squares(lambda x:RES(x,T),np.array(s),method='lm',xtol=1e-14,ftol=1e-14,gtol=1e-14)
        if np.linalg.norm(r.fun)<1e-7:
            q=U.wrap(r.x)
            if not any(np.linalg.norm(U.wrap(q-f))<1e-5 for f in found): found.append(q)
    ok=all(any(np.linalg.norm(U.wrap(f-s))<1e-5 for s in S) for f in found)
    print(n,'analytic',len(S),'numeric',len(found),'numeric subset of analytic',ok,flush=True); bad+=(not ok)
print('bad',bad)
