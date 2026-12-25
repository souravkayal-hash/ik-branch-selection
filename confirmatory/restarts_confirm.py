import os,sys
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[os.path.join(HERE,'source'),HERE]; os.chdir(HERE)
import pickle,numpy as np,pandas as pd
import rehab_reaching_study as m
ex=pickle.load(open('exact_solutions.pkl','rb')); wrap=lambda a:np.remainder(a+np.pi,2*np.pi)-np.pi
rng=np.random.default_rng(20261221); margin=0.10*(m.UPPER-m.LOWER); rows=[]
for cid,d in ex.items():
    q_ref=d['q0']; T0=m.fk(q_ref); cands=[]; succ=0; hit=set(); vec=set(); sols=d['sols']
    for r in range(20):
        seed=q_ref.copy() if r==0 else rng.uniform(m.LOWER+margin,m.UPPER-margin)
        q,ok,it,why=m.ik_dls(T0,seed)
        if not ok: continue
        succ+=1
        dd=[np.linalg.norm(np.rad2deg(q-x)) for x in cands]
        if not dd or min(dd)>=0.5: cands.append(q.copy())
        dm=[np.linalg.norm(np.rad2deg(wrap(q-s['q']))) for s in sols]; k=int(np.argmin(dm))
        if dm[k]<1.0: hit.add(sols[k]['branch'])
    rows.append(dict(configuration=cid,true_branches=len({s['branch'] for s in sols}),true_vectors=len(sols),successes=succ,restart_classes=len(cands),branches_found=len(hit)))
D=pd.DataFrame(rows); D['dup_classes']=D.restart_classes-D.branches_found; D.to_csv('restart_vs_exact.csv',index=False)
print('random-restart successes (excl. restart 0):',int(D.successes.sum()-len(D)),'of',19*len(D))
print('true branches',D.true_branches.sum(),'found',D.branches_found.sum(),'recall',round(D.branches_found.sum()/D.true_branches.sum(),3),
      'classes',D.restart_classes.sum(),'duplicate classes',D.dup_classes.sum(),'poses missing >=1 branch',int((D.branches_found<D.true_branches).sum()))
