"""Writes the inputs for the MoveIt 2 run: targets_150.csv (PLAN2 poses) and paths_q0.csv (six task-style path variants, 101 waypoints).
Poses are in metres and xyzw quaternions, frame base_link, tip tcp (kr16_type.urdf). Usage: python3 -I gen_targets.py"""
import os,sys
HERE=os.path.dirname(os.path.abspath(__file__)); FIN=os.path.dirname(os.path.dirname(HERE)); CONF=os.path.join(FIN,'confirmatory')
sys.path[:0]=[os.path.join(CONF,'source'),CONF]
import numpy as np,pandas as pd
from scipy.spatial.transform import Rotation as R
import rehab_reaching_study as m
os.chdir(HERE)
def row(T): q=R.from_matrix(T[:3,:3]).as_quat(); p=T[:3,3]/1000; return list(p)+list(q)
C=pd.read_csv(f'{CONF}/confirm_configs.csv'); qc=[f'q{j}_deg' for j in range(1,7)]
rows=[]
for _,r in C.iterrows():
    q=np.deg2rad(r[qc].values.astype(float)); rows.append([r.configuration]+list(r[qc].values.astype(float))+row(m.fk(q)))
pd.DataFrame(rows,columns=['configuration']+qc+['x','y','z','qx','qy','qz','qw']).to_csv('targets_150.csv',index=False)
S={'cubic':lambda u:3*u**2-2*u**3,'quintic':lambda u:10*u**3-15*u**4+6*u**5}
def off(p,sc):
    s=S[sc](np.linspace(0,1,101))
    if p=='forward': return np.stack([80*s,0*s,40*s],1)
    if p=='lateral': return np.stack([0*s,70*s,25*s],1)
    th=2*np.pi*s; return np.stack([-40+40*np.cos(th),40*np.sin(th),0*s],1)
T0=m.fk(np.deg2rad([0,-80,80,0,45,0])); out=[]
for p in ('forward','lateral','circular'):
    for sc in ('cubic','quintic'):
        for k,o in enumerate(off(p,sc)):
            T=T0.copy(); T[:3,3]+=o; out.append([p,sc,k]+row(T))
pd.DataFrame(out,columns=['path','scale','k','x','y','z','qx','qy','qz','qw']).to_csv('paths_q0.csv',index=False)
print(len(rows),'poses;',len(out),'path rows')
