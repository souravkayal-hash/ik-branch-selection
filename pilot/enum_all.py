import os,sys
HERE=os.path.dirname(os.path.abspath(__file__))
sys.path[:0]=[os.path.join(HERE,'source'),HERE]
os.chdir(HERE)
import sys,pickle,numpy as np,pandas as pd

import exact_ik as E, rehab_reaching_study as m
C=pd.read_csv('G19_Initial_Configurations_Full_Precision.csv')
order=['P11','P13','P15','P17','P20','P22']+[f'N{i:02d}' for i in range(1,25)]
C=C.set_index('configuration').loc[order]
res={}
for cid,row in C.iterrows():
    q0=np.deg2rad(row[[f'q{j}_deg' for j in range(1,7)]].values.astype(float)); T=m.fk(q0)
    s=E.enumerate_ik(T); res[cid]=dict(q0=q0,sols=s)
    print(cid,len(s),'vectors',len({x['branch'] for x in s}),'branches; has generator:',any(np.linalg.norm(x['q']-q0)<1e-6 for x in s),flush=True)
pickle.dump(res,open('exact_solutions.pkl','wb'))
# completeness check with denser seeding on 6 configs
for cid in ['P13','N03','N07','N12','N18','N22']:
    q0=res[cid]['q0']; s2=E.enumerate_ik(m.fk(q0),n_arm=12,n_wr=6)
    print('dense',cid,len(s2),'vs',len(res[cid]['sols']))
