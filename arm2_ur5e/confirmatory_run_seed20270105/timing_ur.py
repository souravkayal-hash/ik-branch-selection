import os,sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE); os.chdir(HERE)
LIM=sys.argv[1]; sys.argv=['x',LIM]
import time,numpy as np,run_arm2_full as M
if int(LIM)==180:
    import run_arm2 as M2; lim_ik=M2.lim_ik; good=M2.good
else: lim_ik=M.lim_ik; good=M.good
import ur5e as U
from scipy.stats import qmc
Q0=(qmc.LatinHypercube(d=6,seed=1).random(10)*2-1)*np.deg2rad(144.0); a=[];b=[];c=[]
for q0 in Q0:
    T0=U.fk(q0); t=time.perf_counter(); lim_ik(T0); a.append(time.perf_counter()-t)
    for p in ('long_x','big_circle'):
        P=M.make_poses(T0,p); t=time.perf_counter(); layers=[lim_ik(T) for T in P]; b.append(time.perf_counter()-t)
        t=time.perf_counter(); good(layers,5.0,100); c.append(time.perf_counter()-t)
print(f'UR5e-type +-{LIM}: one-shot start enumeration {np.mean(a)*1e3:.1f} ms; path-aware: enumeration {np.mean(b)*1e3:.0f} ms + graph {np.mean(c)*1e3:.0f} ms = {(np.mean(b)+np.mean(c))*1e3:.0f} ms per pose-path (n={len(b)})')
