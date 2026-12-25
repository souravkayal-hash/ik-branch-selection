"""Exploratory: KR16-type arm, graph outcome (PLAN2 data) vs executor outcome, with the hybrid rule MH (tau 0.8). Usage: python3 -I kr16_exec_analysis.py"""
import os,sys
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import numpy as np,pandas as pd
import plan4_loaders as L
ROOT=L.ROOT; D=L.D; ALL=L.ALL
v=pd.read_csv(f'{ROOT}/confirmatory/vector_results.csv'); qc=[f'q{j}_deg' for j in range(1,7)]
def build(g):
    poses=[]
    for c,gg in g.groupby('configuration'):
        vv=v[v.configuration==c]; Q=np.round(gg[qc].drop_duplicates().values,6)
        key={tuple(np.round(r[qc].values.astype(float),6)):(r.margin_deg,r.cond) for _,r in vv.iterrows()}
        ok=np.zeros((len(Q),8),bool); mg=np.zeros(len(Q)); cd=np.zeros(len(Q))
        idx={tuple(q):i for i,q in enumerate(Q)}
        for r,k in zip(gg.itertuples(),[tuple(np.round(x,6)) for x in gg[qc].values.astype(float)]): ok[idx[k],ALL.index(r.path)]=r.ok_d5
        for q,i in idx.items(): mg[i],cd[i]=key[q]
        Qr=Q*D; poses.append(dict(Q=Qr,ok=ok,margin=mg,cond=cd,principal=np.abs(Qr).max(axis=1)<=np.pi+1e-9))
    return poses
home=L.HOME['KR16']
def scores(poses):
    rows=[]
    for P in poses:
        Q,ok,mg,cd,pr=P['Q'],P['ok'],P['margin'],P['cond'],P['principal']; sc=ok.mean(axis=1)
        if len(sc)<2 or mg.max()<=0 or not pr.any(): continue
        d=((Q-home)**2).sum(axis=1); keep=mg>=0.8*mg.max(); cdv=np.where(np.isnan(cd),np.inf,cd)
        rows.append(dict(RP=sc[pr].mean(),P2=sc[mg.argmax()],P3=sc[cdv.argmin()],HOME=sc[d.argmin()],MH=sc[np.where(keep,d,np.inf).argmin()],ORACLE=sc.max()))
    return pd.DataFrame(rows)
rg=np.random.default_rng(7)
def stat(x):
    x=np.asarray(x); bs=np.percentile([x[rg.integers(0,len(x),len(x))].mean() for _ in range(10000)],[2.5,97.5])*100
    s=rg.choice([-1,1],size=(20000,len(x))); p=(np.abs((s*x).mean(axis=1))>=abs(x.mean())-1e-12).mean()
    return f'{x.mean()*100:+.2f} [{bs[0]:+.2f},{bs[1]:+.2f}] p={p:.4f}'
for name,f in (('graph (PLAN2 data)',f'{ROOT}/confirmatory/graph_results_long.csv'),('executor',os.path.join(HERE,'results_executor_kr16/graph_results_long_executor.csv'))):
    df=scores(build(pd.read_csv(f))); print(f'\n== KR16-type, {name}: poses {len(df)}'); print((df.mean()*100).round(1).to_dict())
    for a,b in (('MH','RP'),('P2','RP'),('HOME','RP'),('P3','RP'),('MH','HOME'),('MH','P2')): print(f'  {a}-{b}: {stat(df[a]-df[b])}')
    print(f'  share of oracle gain recovered by MH: {(df.MH-df.RP).mean()/(df.ORACLE-df.RP).mean()*100:.0f}%')
