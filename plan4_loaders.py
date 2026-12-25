"""PLAN4 (exploratory). Practical start rules HOME and CURRENT on existing graph data. No new graph runs."""
import os,sys
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.dirname(HERE)
import numpy as np,pandas as pd
from scipy.stats import qmc
D=np.pi/180; rng0=np.random.default_rng(1)
HOME={'KR16':np.array([0,-90,90,0,0,0])*D,'UR5e':np.array([0,-90,0,-90,0,0])*D,'PUMA':np.array([0,90,-90,0,0,0])*D}
def cur_draws(lo,hi,n=500):
    a=np.maximum(lo,-np.pi); b=np.minimum(hi,np.pi); m=(a+b)/2; h=(b-a)/2*0.8
    return m+(rng0.random((n,6))*2-1)*h
def score(poses,home,lo,hi):
    rows=[]
    for P in poses:
        Q,ok,mg,cd,pr=P['Q'],P['ok'],P['margin'],P['cond'],P['principal']
        sc=ok.mean(axis=1)
        if len(sc)==0: continue
        cur=cur_draws(lo,hi)
        d=((Q[None,:,:]-cur[:,None,:])**2).sum(axis=2); cs=sc[d.argmin(axis=1)].mean()
        h=sc[((Q-home)**2).sum(axis=1).argmin()]
        cdv=np.where(np.isnan(cd),np.inf,cd)
        rows.append(dict(RANDOM=sc.mean(),RANDOM_PRINCIPAL=sc[pr].mean() if pr.any() else np.nan,HOME=h,CURRENT=cs,P2=sc[mg.argmax()],P3=sc[cdv.argmin()],ORACLE=sc.max()))
    return pd.DataFrame(rows)
def report(name,df):
    rg=np.random.default_rng(2)
    def ci(x):
        x=np.asarray(x); return np.percentile([x[rg.integers(0,len(x),len(x))].mean() for _ in range(20000)],[2.5,97.5])*100
    print(f'\n== {name}: poses {len(df)}'); print((df.mean()*100).round(1).to_dict())
    for a,b in (('HOME','RANDOM_PRINCIPAL'),('CURRENT','RANDOM_PRINCIPAL'),('P2','RANDOM_PRINCIPAL'),('P2','HOME'),('P2','CURRENT'),('P3','CURRENT'),('ORACLE','CURRENT')):
        x=(df[a]-df[b]).dropna().values; l,h=ci(x); print(f'  {a}-{b}: {x.mean()*100:+.2f} [{l:+.2f},{h:+.2f}]')
def from_csv(df,Qs,pathcols,okcol=None,long=True):
    poses=[]
    for i,g in df.groupby('pose'):
        if long:
            br=sorted(g.branch.unique()); n=len(br); ok=np.zeros((n,len(pathcols)),bool)
            for k,p in enumerate(pathcols): s=g[g.path==p].sort_values('branch'); ok[:,k]=s[okcol].values
            m=g[g.path==pathcols[0]].sort_values('branch')
        else:
            m=g.sort_values('branch'); ok=m[pathcols].values.astype(bool)
        Q=Qs[i]; assert len(Q)==len(m),(i,len(Q),len(m))
        poses.append(dict(Q=Q,ok=ok,margin=m.margin.values,cond=m.cond.values,principal=(np.abs(Q).max(axis=1)<=np.pi+1e-9)))
    return poses
ALL=['forward','lateral','circular','long_x','long_y','long_z','big_circle','reorient']
if __name__=='__main__':
    which=sys.argv[1]
    if which=='kr16':
        g=pd.read_csv(f'{ROOT}/confirmatory/graph_results_long.csv'); v=pd.read_csv(f'{ROOT}/confirmatory/vector_results.csv')
        qc=[f'q{j}_deg' for j in range(1,7)]; poses=[]
        for c,gg in g.groupby('configuration'):
            vv=v[v.configuration==c]; Q=np.round(gg[qc].drop_duplicates().values,6)
            key={tuple(np.round(r[qc].values.astype(float),6)):(r.margin_deg,r.cond) for _,r in vv.iterrows()}
            ok=np.zeros((len(Q),8),bool); mg=np.zeros(len(Q)); cd=np.zeros(len(Q))
            gq=gg.copy(); gq['k']=[tuple(np.round(r,6)) for r in gq[qc].values.astype(float)]
            idx={tuple(q):i for i,q in enumerate(Q)}
            for _,r in gq.iterrows(): ok[idx[r.k],ALL.index(r.path)]=r.ok_d5
            for q,i in idx.items(): mg[i],cd[i]=key[q]
            Qr=Q*D; poses.append(dict(Q=Qr,ok=ok,margin=mg,cond=cd,principal=np.abs(Qr).max(axis=1)<=np.pi+1e-9))
        lo=np.array([-185,-155,-130,-350,-130,-350])*D; hi=np.array([185,35,154,350,130,350])*D
        report('KR16 (graph d=5, vector level)',score(poses,HOME['KR16'],lo,hi))
    if which=='puma':
        sys.path.insert(0,f'{ROOT}/arm3_puma'); import puma as P
        for tag,d in (('PUMA exploratory seed 20270301',f'{ROOT}/arm3_puma'),('PUMA PLAN3 seed 20270401',f'{ROOT}/plan3/confirmatory_run_seeds20270401_20270402')):
            cfg=pd.read_csv(f'{d}/puma_configs.csv').values*D; df=pd.read_csv(f'{d}/puma_graph_results.csv')
            Qs={i:P.in_limit_vectors(P.fk(q)) for i,q in enumerate(cfg)}
            report(tag,score(from_csv(df,Qs,ALL,'ok'),HOME['PUMA'],P.LO,P.HI))
    if which in ('ur360','ur180'):
        lim=which[2:]; sys.path.insert(0,f'{ROOT}/arm2_ur5e/confirmatory_run_seed20270105'); sys.path.insert(0,f'{ROOT}/arm2_ur5e')
        sys.argv=['x',lim]; mod='run_arm2_full' if lim=='360' else 'run_arm2'; import importlib; M=importlib.import_module(mod); import ur5e as U
        X=qmc.LatinHypercube(d=6,seed=20270105).random(150); Q0=(X*2-1)*np.deg2rad(144.0)
        Qs={i:M.lim_ik(U.fk(q)) for i,q in enumerate(Q0)}
        f='ur5e_graph_results_full360.csv' if lim=='360' else 'ur5e_graph_results_lim180.csv'
        df=pd.read_csv(f'{ROOT}/arm2_ur5e/confirmatory_run_seed20270105/{f}')
        L=np.deg2rad(float(lim)); lo=np.full(6,-L); hi=np.full(6,L)
        poses=from_csv(df.rename(columns={'ok_d5':'ok'}),Qs,ALL,'ok')
        report(f'UR5e confirmatory seed 20270105 +-{lim}',score(poses,HOME['UR5e'],lo,hi))
    if which=='task':
        sys.path.insert(0,f'{ROOT}/plan3'); sys.argv=['x','360']; import run_arm2_full as M
        from scipy.spatial.transform import Rotation
        r=np.random.default_rng(20270402); Pp=[(r.uniform(.30,.60),r.uniform(-.30,.30),r.uniform(.20,.45),r.uniform(-90,90)) for _ in range(100)]
        Qs={}
        for i,(x,y,z,yaw) in enumerate(Pp):
            R0=Rotation.from_euler('x',180,degrees=True).as_matrix()@Rotation.from_euler('z',yaw,degrees=True).as_matrix(); T0=np.eye(4); T0[:3,:3]=R0; T0[:3,3]=np.array([x,y,z])*1000; Qs[i]=M.lim_ik(T0)
        df=pd.read_csv(f'{ROOT}/plan3/confirmatory_run_seeds20270401_20270402/task_paths_360.csv'); L=np.deg2rad(360)
        pc=['descend','transfer_x','transfer_y','arc','yaw_turn']
        report('Task cell seed 20270402 +-360',score(from_csv(df,Qs,pc,None,long=False),HOME['UR5e'],np.full(6,-L),np.full(6,L)))
