import os,sys
HERE=os.path.dirname(os.path.abspath(__file__))
sys.path[:0]=[os.path.join(HERE,'source'),HERE]
os.chdir(HERE)
import numpy as np,pandas as pd,sys
from scipy.stats import binomtest
rng=np.random.default_rng(20261216)
V1=pd.read_csv('vector_results.csv'); V2=pd.read_csv('vector_results_solver2.csv')
V=V1[['configuration','vec','branch','margin_deg','cond','sigma_min','is_generator']].merge(V2,on=['configuration','vec','branch'])
V['gen_branch']=V.configuration.map(V[V.is_generator].set_index('configuration').branch); V['in_gen_branch']=V.branch==V.gen_branch
ORIG=['forward','lateral','circular']; HARD=['long_x','long_y','long_z','big_circle','reorient']
# solver agreement on original paths (vector level)
for p in ORIG:
    a=V1[f'{p}_ok'].values; b=V[f'{p}_ok'].values
    print(f'{p}: DLS completes {a.mean():.3f}, Newton {b.mean():.3f}; DLS=0&Newton=1: {int(((a==0)&(b==1)).sum())}, DLS=1&Newton=0: {int(((a==1)&(b==0)).sum())}')
print('Newton failure reasons (orig3):',pd.concat([V[f'{p}_why'] for p in ORIG]).value_counts().to_dict())
print('Newton failure reasons (hard5):',pd.concat([V[f'{p}_why'] for p in HARD]).value_counts().to_dict())
def analyse(paths,label,level):
    D=V.copy(); D['score']=D[[f'{p}_ok' for p in paths]].sum(axis=1)
    if level=='branch': D=D.sort_values('margin_deg',ascending=False).groupby(['configuration','branch']).head(1)
    # path-config pairs that are feasible for at least one branch (else no policy can matter)
    feas=D.groupby('configuration')[[f'{p}_ok' for p in paths]].max()
    print(f'\n##### {label} | {level} level | {len(D)} candidates | paths {paths}')
    print('  config-path pairs with NO completing candidate (path infeasible for every branch):',int((feas==0).sum().sum()),'of',feas.size)
    res={}
    def pick(g,r):
        if r=='G': return (g[g.is_generator] if g.is_generator.any() else g[g.in_gen_branch]).sort_values('margin_deg',ascending=False).iloc[0].score
        if r=='P2': return g.sort_values('margin_deg',ascending=False).iloc[0].score
        if r=='P3': return g.sort_values(['cond','margin_deg'],ascending=[True,False]).iloc[0].score
        if r=='ORACLE': return g.score.max()
        if r=='RANDOM': return g.score.mean()
    for r in ['G','P2','P3','ORACLE','RANDOM']: res[r]=D.groupby('configuration').apply(lambda g:pick(g,r),include_groups=False)
    S=pd.DataFrame(res); n=len(paths)
    for k in S: print(f'  {k:7s} {S[k].mean()/n*100:5.1f}%  (mean {S[k].mean():.2f}/{n} paths per config)')
    for a,b in [('P2','RANDOM'),('P3','RANDOM'),('G','RANDOM'),('P2','P3'),('P2','G')]:
        d=(S[a]-S[b]); w=int((d>1e-9).sum()); l=int((d<-1e-9).sum()); x=d.values
        f=rng.choice([-1,1],size=(100000,len(x))); pp=(np.abs((f*x).mean(axis=1))>=abs(x.mean())-1e-12).mean()
        sp=binomtest(w,w+l,.5).pvalue if w+l else 1.0
        print(f'    {a}-{b}: {d.mean():+.3f} paths/cfg, W{w}/L{l}/T{30-w-l}, sign p={sp:.3f}, perm p={pp:.3f}')
    def strat(col,n=1500):
        def stat(d):
            tot=den=0
            for c,g in d.groupby('configuration'):
                x=g[col].values; z=g.score.values
                if len(g)<2 or np.ptp(z)==0 or np.ptp(x)==0: continue
                dx=np.sign(x[:,None]-x[None,:]); dz=np.sign(z[:,None]-z[None,:]); iu=np.triu_indices(len(g),1)
                tot+=(dx*dz)[iu].sum(); den+=np.sqrt((dx[iu]**2).sum()*(dz[iu]**2).sum())
            return tot/den if den else np.nan
        obs=stat(D); cnt=0
        for _ in range(n):
            dd=D.copy(); dd['score']=dd.groupby('configuration').score.transform(lambda s:rng.permutation(s.values))
            if abs(stat(dd))>=abs(obs)-1e-12: cnt+=1
        return obs,(cnt+1)/(n+1)
    for col in ['margin_deg','cond','sigma_min']:
        o,p=strat(col); print(f'    within-config Kendall {col:10s} tau={o:+.3f} p={p:.4f}')
    return S
out={}
for lvl in ['branch','vector']:
    out[('orig',lvl)]=analyse(ORIG,'Solver 2 (Newton continuation), original 3 paths',lvl)
    out[('all8',lvl)]=analyse(ORIG+HARD,'Solver 2, all 8 paths',lvl)
    out[('hard',lvl)]=analyse(HARD,'Solver 2, 5 harder paths only',lvl)
for k,S in out.items(): S.to_csv(f'policy_scores_solver2_{k[0]}_{k[1]}.csv')
