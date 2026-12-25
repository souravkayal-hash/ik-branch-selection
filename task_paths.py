"""EXPLORATORY (not in any plan): task-shaped paths for a UR5e-type arm in a pick-and-place cell.
Task poses: tool pointing down, position in a box in front of the base (x 0.30-0.60 m, y -0.30..0.30, z 0.20-0.45), yaw uniform in +-90 deg. Seed 20270201.
Paths (101 waypoints): descend 150 mm along the tool axis; transfer +x 300 mm; transfer +y 300 mm; arc of radius 100 mm in the horizontal plane; yaw turn of 90 deg about the tool axis.
Outcome: unwrapped vector graph, 5 deg step. Settings: LIM 360 (all 2pi vectors) or 180."""
import os,sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE); os.chdir(HERE)
LIM=sys.argv[1]; NP=int(sys.argv[2]); sys.argv=['x',LIM]
import numpy as np,pandas as pd
from multiprocessing import Pool
from scipy.spatial.transform import Rotation
import ur5e as U, run_arm2_full as M
if int(LIM)==180:
    import run_arm2 as M2; lim_ik=M2.lim_ik; good=M2.good; cond=M2.cond
else: lim_ik=M.lim_ik; good=M.good; cond=M.cond
PATHS=['descend','transfer_x','transfer_y','arc','yaw_turn']
def build(p0,R0,kind):
    out=[]
    for u in np.linspace(0,1,101):
        T=np.eye(4); T[:3,:3]=R0; pos=p0.copy()
        if kind=='descend': pos=p0+R0[:,2]*150*u
        elif kind=='transfer_x': pos=p0+np.array([300*u,0,0])
        elif kind=='transfer_y': pos=p0+np.array([0,300*u,0])
        elif kind=='arc': pos=p0+np.array([100*(np.cos(2*np.pi*u)-1),100*np.sin(2*np.pi*u),0])
        elif kind=='yaw_turn': T[:3,:3]=R0@Rotation.from_euler('z',90*u,degrees=True).as_matrix()
        T[:3,3]=pos; out.append(T)
    return out
def work(a):
    i,(x,y,z,yaw)=a; R0=Rotation.from_euler('x',180,degrees=True).as_matrix()@Rotation.from_euler('z',yaw,degrees=True).as_matrix()
    p0=np.array([x,y,z])*1000; T0=np.eye(4); T0[:3,:3]=R0; T0[:3,3]=p0; L0=lim_ik(T0)
    if len(L0)==0: return []
    met=[(LIM_f-np.degrees(np.abs(s).max()),cond(s),bool(np.abs(s).max()<=np.pi+1e-9)) for s in L0 for LIM_f in [float(LIM)]]
    S=np.zeros((len(L0),len(PATHS)),bool)
    for k,pn in enumerate(PATHS):
        layers=[lim_ik(T) for T in build(p0,R0,pn)]; S[:,k]=good(layers,5.0,100)
    return [dict(pose=i,branch=j,margin=met[j][0],cond=met[j][1],principal=met[j][2],**{pn:bool(S[j,k]) for k,pn in enumerate(PATHS)}) for j in range(len(L0))]
if __name__=='__main__':
    rng=np.random.default_rng(int(os.environ.get('G19_SEED',20270402))); P=[(rng.uniform(.30,.60),rng.uniform(-.30,.30),rng.uniform(.20,.45),rng.uniform(-90,90)) for _ in range(NP)]
    with Pool(2) as pool: R=pool.map(work,list(enumerate(P)),chunksize=2)
    df=pd.DataFrame([r for x in R for r in x]); df.to_csv(f'task_paths_{LIM}.csv',index=False)
    df['score']=df[PATHS].mean(axis=1); rows=[]
    for p,g in df.groupby('pose'):
        sc=g.score.values; pr=g.principal.values
        rows.append(dict(RANDOM=sc.mean(),RANDOM_PRINCIPAL=sc[pr].mean() if pr.any() else np.nan,P2=sc[g.margin.values.argmax()],P3=sc[g.cond.values.argmin()],ORACLE=sc.max(),**{pn:g[pn].max() for pn in PATHS}))
    D=pd.DataFrame(rows); rng=np.random.default_rng(1)
    def ci(x): return np.percentile([x[rng.integers(0,len(x),len(x))].mean() for _ in range(20000)],[2.5,97.5])*100
    print('limits',LIM,'poses with IK',len(D),'of',NP,'feasible pose-path pairs',int(sum(D[pn].sum() for pn in PATHS)),'of',len(D)*5)
    print((D[['RANDOM','RANDOM_PRINCIPAL','P2','P3','ORACLE']].mean()*100).round(1).to_dict())
    for a,b in (('P2','RANDOM'),('P3','RANDOM'),('P2','RANDOM_PRINCIPAL'),('P3','RANDOM_PRINCIPAL'),('P3','P2'),('ORACLE','P2')):
        x=(D[a]-D[b]).dropna().values; l,h=ci(x); print(f'  {a}-{b}: {x.mean()*100:+.2f} [{l:+.2f},{h:+.2f}]')
