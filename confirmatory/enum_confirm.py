import os,sys
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[os.path.join(HERE,'source'),HERE]; os.chdir(HERE)
import pickle,numpy as np,pandas as pd
from multiprocessing import Pool
import exact_ik as E, rehab_reaching_study as m
C=pd.read_csv('confirm_configs.csv')
def work(i):
    row=C.iloc[i]; q0=np.deg2rad(row[[f'q{j}_deg' for j in range(1,7)]].values.astype(float)); s=E.enumerate_ik(m.fk(q0))
    return row.configuration,dict(q0=q0,sols=s)
if __name__=='__main__':
    with Pool(2) as p: res=dict(p.map(work,range(len(C)),chunksize=5))
    res={k:res[k] for k in C.configuration}
    bad=[k for k,v in res.items() if not any(np.linalg.norm(x['q']-v['q0'])<1e-6 for x in v['sols'])]
    print('poses',len(res),'branches',sum(len({x['branch'] for x in v['sols']}) for v in res.values()),'vectors',sum(len(v['sols']) for v in res.values()),'generator missing in',bad)
    pickle.dump(res,open('exact_solutions.pkl','wb'))
