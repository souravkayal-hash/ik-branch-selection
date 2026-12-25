"""Exploratory: Stage-1 style KR16 task paths (fixed tool orientation) in the G19 KR16-type model.
Geometry from the Stage-1 description and records: forward (+80,0,+40) mm; lateral (0,+70,+25) mm; planar circle r=40 mm in base XY starting at its edge with centre at (-40,0) from the start (as in the Stage-1 joint records).
Cubic and quintic time scaling set the waypoint spacing (101 waypoints). Graph step 5 deg, unwrapped, as in the main analysis.
Part A: the Stage-1 initial configuration [0,-80,80,0,45,0]. Part B: the 150 PLAN2 KR16-type poses, rules as in Section 3.4.
Usage: python3 -I kr16_stage1_paths.py   (optional environment: G19_LATERAL_DY in mm, default 70; G19_A4 in mm, default the model value -35)"""
import os,sys
HERE=os.path.dirname(os.path.abspath(__file__)); CONF=os.path.join(os.path.dirname(HERE),'confirmatory')
sys.path[:0]=[os.path.join(CONF,'source'),CONF]
import numpy as np,pandas as pd
sys.path.insert(0,HERE)
import rehab_reaching_study as _m0
if os.environ.get('G19_A4'): _m0.A[3]=float(os.environ['G19_A4'])   # sensitivity option: link offset a4 in mm (default: the manuscript model, -35)
import fast_ik as F, rehab_reaching_study as m
import graph_search as GS
os.chdir(HERE)
import plan4_loaders as L
D=L.D; HOME=L.HOME['KR16']
S={'cubic':lambda u:3*u**2-2*u**3,'quintic':lambda u:10*u**3-15*u**4+6*u**5}
def offsets(path,sc):
    s=S[sc](np.linspace(0,1,101))
    if path=='forward': return np.stack([80*s,0*s,40*s],1)
    if path=='lateral': return np.stack([0*s,float(os.environ.get('G19_LATERAL_DY','70'))*s,25*s],1)
    th=2*np.pi*s; return np.stack([-40+40*np.cos(th),40*np.sin(th),0*s],1)
COMBOS=[(p,c) for p in ('forward','lateral','circular') for c in ('cubic','quintic')]
def poses(T0,p,sc):
    out=[]
    for o in offsets(p,sc):
        T=T0.copy(); T[:3,3]=T0[:3,3]+o; out.append(T)
    return out
def graph_ok(T0,p,sc,delta=5.0):
    layers=[np.array([np.degrees(s['q']) for s in F.enumerate_ik_fast(T)]).reshape(-1,6) for T in poses(T0,p,sc)]
    return layers[0],GS.good_sets(layers,delta,[None])[None]
if __name__=='__main__':
    v=pd.read_csv(f'{CONF}/vector_results.csv'); C=pd.read_csv(f'{CONF}/confirm_configs.csv'); qc=[f'q{j}_deg' for j in range(1,7)]
    print('== Part A: Stage-1 initial configuration in the G19 KR16-type model (a4 = -35 mm)')
    q0=np.deg2rad([0,-80,80,0,45,0]); T0=m.fk(q0); print('TCP',T0[:3,3].round(2))
    for p,sc in COMBOS:
        L0,ok=graph_ok(T0,p,sc); print(f'{p}-{sc}: {len(L0)} vectors at the start, {int(ok.sum())} graph-feasible')
    print('\n== Part B: 150 PLAN2 poses, Stage-1 style paths')
    rows=[]; 
    for i in range(len(C)):
        row=C.iloc[i]; cid=row.configuration; T0=m.fk(np.deg2rad(row[qc].values.astype(float)))
        vv=v[v.configuration==cid]; key={tuple(np.round(r[qc].values.astype(float),6)):(r.margin_deg,r.cond) for _,r in vv.iterrows()}
        res=[graph_ok(T0,p,sc) for p,sc in COMBOS]; L0=res[0][0]
        if len(L0)<2: continue
        Q=np.round(L0,6); mg=np.array([key[tuple(q)][0] for q in Q]); cd=np.array([key[tuple(q)][1] for q in Q])
        ok=np.stack([r[1] for r in res],1); Qr=Q*D; pr=np.abs(Qr).max(axis=1)<=np.pi+1e-9
        sc_=ok.mean(axis=1)
        if mg.max()<=0 or not pr.any(): continue
        d=((Qr-HOME)**2).sum(axis=1); keep=mg>=0.8*mg.max(); cdv=np.where(np.isnan(cd),np.inf,cd)
        rows.append(dict(RP=sc_[pr].mean(),P2=sc_[mg.argmax()],P3=sc_[cdv.argmin()],HOME=sc_[d.argmin()],MH=sc_[np.where(keep,d,np.inf).argmin()],ORACLE=sc_.max(),n_feas=ok.any(axis=0).sum()))
    df=pd.DataFrame(rows); print('poses',len(df)); print((df.drop(columns='n_feas').mean()*100).round(1).to_dict(),'mean feasible path-combos per pose',df.n_feas.mean().round(2),'of 6')
    rg=np.random.default_rng(11)
    def stat(x):
        x=np.asarray(x); bs=np.percentile([x[rg.integers(0,len(x),len(x))].mean() for _ in range(10000)],[2.5,97.5])*100
        s=rg.choice([-1,1],size=(20000,len(x))); p=(np.abs((s*x).mean(axis=1))>=abs(x.mean())-1e-12).mean(); return f'{x.mean()*100:+.2f} [{bs[0]:+.2f},{bs[1]:+.2f}] p={p:.4f}'
    for a,b in (('MH','RP'),('P2','RP'),('HOME','RP'),('P3','RP'),('MH','HOME'),('MH','P2')): print(f'  {a}-{b}: {stat(df[a]-df[b])}')
    print(f'  share of oracle gain recovered by MH: {(df.MH-df.RP).mean()/(df.ORACLE-df.RP).mean()*100:.0f}%')
