import os,sys
HERE=os.path.dirname(os.path.abspath(__file__))
sys.path[:0]=[os.path.join(HERE,'source'),HERE]
os.chdir(HERE)
import sys,pickle,numpy as np,pandas as pd

import rehab_reaching_study as m
ex=pickle.load(open('exact_solutions.pkl','rb'))
R=pd.read_csv('standalone_replay_outputs/restart_and_path_results.csv')
I=R[(R.restart>=0)&(R.initial_ik_success==True)]
wrap=lambda a:np.remainder(a+np.pi,2*np.pi)-np.pi
rows=[];unm=0
for cid,d in ex.items():
    sols=d['sols']; nb=len({s['branch'] for s in sols}); nv=len(sols)
    g=I[I.configuration==cid]; hitb=set(); hitv=set(); classes=g.bounded_solution_class.nunique()
    cls_branch={}
    for _,r in g.iterrows():
        q=np.deg2rad(r[[f'q{j}_deg' for j in range(1,7)]].values.astype(float))
        # nearest exact vector (plain distance, in-limits) and nearest branch (mod 2pi)
        dv=[np.linalg.norm(np.rad2deg(q-s['q'])) for s in sols]; k=int(np.argmin(dv))
        dm=[np.linalg.norm(np.rad2deg(wrap(q-s['q']))) for s in sols]; km=int(np.argmin(dm))
        if dm[km]>1.0: unm+=1; continue
        hitv.add(k) if dv[k]<1.0 else None
        hitb.add(sols[km]['branch']); cls_branch[int(r.bounded_solution_class)]=sols[km]['branch']
    rows.append(dict(configuration=cid,true_branches=nb,true_vectors=nv,restart_classes=classes,distinct_branches_found=len(hitb),
        vectors_found=len(hitv),dup_classes=classes-len(set(cls_branch.values()))))
D=pd.DataFrame(rows); D.to_csv('restart_vs_exact.csv',index=False)
print(D.to_string(index=False))
print('TOTAL true branches',D.true_branches.sum(),'true vectors',D.true_vectors.sum(),'restart classes',D.restart_classes.sum(),
      'branches found',D.distinct_branches_found.sum(),'duplicate classes',D.dup_classes.sum(),'unmatched solutions',unm)
print('branch recall',D.distinct_branches_found.sum()/D.true_branches.sum(),'vector recall',D.vectors_found.sum()/D.true_vectors.sum())
print('configs where restarts missed >=1 branch:',(D.distinct_branches_found<D.true_branches).sum())
