import os,sys
HERE=os.path.dirname(os.path.abspath(__file__))
sys.path[:0]=[os.path.join(HERE,'source'),HERE]
os.chdir(HERE)
import sys,pickle,numpy as np,pandas as pd,time

import rehab_reaching_study as m
ex=pickle.load(open('exact_solutions.pkl','rb'))
rows=[];fails=[]
t0=time.time()
for cid,d in ex.items():
    T0=m.fk(d['q0'])
    for vi,s in enumerate(d['sols']):
        q=s['q']; cond,smin=m.condition_metrics(q)
        base=dict(configuration=cid,vec=vi,branch=s['branch'],margin_deg=float(m.joint_limit_margin(q)),cond=float(cond),sigma_min=float(smin),
                  is_generator=bool(np.linalg.norm(q-d['q0'])<1e-6),**{f'q{j+1}_deg':float(np.rad2deg(q[j])) for j in range(6)})
        for path in m.PATHS:
            _,poses=m.path_poses(T0,path)
            qs,ok,solved,nit,reason=m.solve_path(q,poses)
            base[f'{path}_ok']=int(ok); base[f'{path}_solved']=int(solved)
            if not ok:
                qlast=qs[-1]; cl,sl=m.condition_metrics(qlast)
                fails.append(dict(configuration=cid,vec=vi,branch=s['branch'],path=path,solved=int(solved),
                    margin_last_deg=float(m.joint_limit_margin(qlast)),limit_joint=int(np.argmin(np.minimum(qlast-m.LOWER,m.UPPER-qlast)))+1,
                    cond_last=float(cl),sigma_min_last=float(sl),qlast=qlast.tolist(),target_pose_index=int(solved)))
        rows.append(base)
    print(cid,len(d['sols']),f'{time.time()-t0:.0f}s',flush=True)
pd.DataFrame(rows).to_csv('vector_results.csv',index=False)
pickle.dump(fails,open('failures.pkl','wb'))
print('vectors',len(rows),'failed path tests',len(fails))
