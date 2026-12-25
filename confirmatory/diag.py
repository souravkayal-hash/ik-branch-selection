import os,sys
HERE=os.path.dirname(os.path.abspath(__file__))
sys.path[:0]=[os.path.join(HERE,'source'),HERE]
os.chdir(HERE)
import sys,pickle,numpy as np,pandas as pd

import rehab_reaching_study as m, exact_ik as E
ex=pickle.load(open('exact_solutions.pkl','rb')); F=pickle.load(open('failures.pkl','rb'))
V=pd.read_csv('vector_results.csv')
Bc=V.sort_values('margin_deg',ascending=False).groupby(['configuration','branch']).head(1)
keep={(r.configuration,r.vec) for r in Bc.itertuples()}
def full_roots(T):
    pc=T[:3,3]-T[:3,2]*m.D[5]; Rt=T[:3,:3]; out=[]
    for ar in E.arm_roots(pc,8):
        for w in E.wrist_roots(ar,Rt,4): out.append(np.r_[ar,w])
    return out
rows=[]
for f in F:
    if (f['configuration'],f['vec']) not in keep: continue
    d=ex[f['configuration']]; T0=m.fk(d['q0']); _,poses=m.path_poses(T0,f['path'])
    Tf=poses[f['solved']]; ql=np.array(f['qlast'])
    roots=full_roots(Tf)
    if not roots: rows.append({**{k:f[k] for k in ['configuration','branch','path','solved','margin_last_deg','limit_joint','cond_last','sigma_min_last']},'class':'no_solution_at_pose','dmin_deg':np.nan}); continue
    dd=[np.linalg.norm(np.rad2deg(E.wrap(ql-r))) for r in roots]; k=int(np.argmin(dd)); dmin=dd[k]
    # in-limit representation of nearest root close to last q?
    r=roots[k]; inlim=False
    import itertools
    reps=[E.reps(r[j],m.LOWER[j],m.UPPER[j]) for j in range(6)]
    for q in itertools.product(*reps):
        q=np.array(q)
        if np.linalg.norm(np.rad2deg(q-ql))<15 : inlim=True
    if dmin<15 and inlim: cls='solver_artefact_continuable'
    elif dmin<15: cls='branch_exits_joint_limits'
    else: cls='branch_lost_singular_or_boundary'
    rows.append({**{k2:f[k2] for k2 in ['configuration','branch','path','solved','margin_last_deg','limit_joint','cond_last','sigma_min_last']},'class':cls,'dmin_deg':dmin})
D=pd.DataFrame(rows); D.to_csv('failure_diagnosis_branch_level.csv',index=False)
print(len(D),'branch-level failed path tests')
print(D['class'].value_counts())
print('failure at first step (solved==1):',(D.solved==1).sum())
print(D.groupby('class')[['margin_last_deg','cond_last','sigma_min_last','dmin_deg']].median())
print(D.groupby('path')['class'].value_counts())
