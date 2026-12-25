"""EXPLORATORY add-on (not in PLAN2): two more one-shot rules on the confirmatory UR5e poses.
P4 = largest Yoshikawa manipulability sqrt(det(J J^T)) (orientation rows x100 mm); P5 = smallest joint-space distance to the centre of the range, ||q||_2.
Reuses the saved graph outcomes; vectors are recomputed (deterministic order)."""
import os,sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE); os.chdir(HERE)
LIM=sys.argv[1]; F=sys.argv[2]; sys.argv=['x',LIM]
import numpy as np,pandas as pd
from scipy.stats import qmc
from scipy.spatial.transform import Rotation
import ur5e as U, run_arm2_full as M
if int(LIM)==180:
    import run_arm2 as M2; lim_ik=M2.lim_ik
else: lim_ik=M.lim_ik
def jac(q):
    J=np.zeros((6,6)); h=1e-6
    for j in range(6):
        dq=np.zeros(6); dq[j]=h; Tp=U.fk(q+dq); Tm=U.fk(q-dq)
        J[:3,j]=(Tp[:3,3]-Tm[:3,3])/(2*h); R=Tp[:3,:3]@Tm[:3,:3].T; J[3:,j]=100*Rotation.from_matrix(R).as_rotvec()/(2*h)
    return J
X=qmc.LatinHypercube(d=6,seed=20270105).random(150); Q0=(X*2-1)*np.deg2rad(144.0)
R=pd.read_csv(F,usecols=['pose','path','branch','margin','cond','ok_d5'])
ALL=['forward','lateral','circular','long_x','long_y','long_z','big_circle','reorient']
S=R.pivot_table(index=['pose','branch'],columns='path',values='ok_d5',aggfunc='max').astype(float); S['score']=S[ALL].mean(axis=1)
S=S.join(R.groupby(['pose','branch']).agg(margin=('margin','first'),cond=('cond','first')))
rows=[]
for i,q0 in enumerate(Q0):
    L=lim_ik(U.fk(q0)); g=S.loc[i]; assert len(L)==len(g)
    man=np.array([np.sqrt(abs(np.linalg.det(jac(q)@jac(q).T))) for q in L]); l2=np.linalg.norm(L,axis=1)
    sc=g.score.values
    pr=np.abs(L).max(axis=1)<=np.pi+1e-9
    rows.append(dict(RANDOM=sc.mean(),RANDOM_PRINCIPAL=sc[pr].mean(),P2=sc[g.margin.values.argmax()],P3=sc[g.cond.values.argmin()],P4=sc[man.argmax()],P5=sc[l2.argmin()],ORACLE=sc.max()))
D=pd.DataFrame(rows); rng=np.random.default_rng(3)
def ci(x): return np.percentile([x[rng.integers(0,len(x),len(x))].mean() for _ in range(20000)],[2.5,97.5])*100
print('limits',LIM,(D.mean()*100).round(1).to_dict())
for a in ('RANDOM_PRINCIPAL','P2','P3','P4','P5'):
    x=(D[a]-D.RANDOM).values; l,h=ci(x); print(f'  {a}-RANDOM {x.mean()*100:+.2f} [{l:+.2f},{h:+.2f}]  share of oracle gain {x.mean()/(D.ORACLE-D.RANDOM).mean()*100:.0f}%')
if 'RANDOM_PRINCIPAL' in D:
    print('  against the principal-representation random baseline:')
    for a in ('P2','P3','P4','P5'):
        x=(D[a]-D.RANDOM_PRINCIPAL).values; l,h=ci(x); print(f'  {a}-RANDOM_PRINCIPAL {x.mean()*100:+.2f} [{l:+.2f},{h:+.2f}]')
    x=((D.ORACLE-D.RANDOM_PRINCIPAL)).values; print(f'  oracle gain over RANDOM_PRINCIPAL {x.mean()*100:.1f}')
