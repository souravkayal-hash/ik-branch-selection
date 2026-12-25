import os,sys
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[HERE]; os.chdir(HERE)
import numpy as np,pandas as pd
from scipy.stats import binomtest
V1=pd.read_csv('vector_results.csv'); V2=pd.read_csv('vector_results_solver2.csv')
V=V1[['configuration','vec','branch','margin_deg','cond','sigma_min','is_generator']+[f'{p}_ok' for p in ['forward','lateral','circular']]].rename(columns={f'{p}_ok':f'{p}_dls' for p in ['forward','lateral','circular']}).merge(V2,on=['configuration','vec','branch'])
V['gen_branch']=V.configuration.map(V[V.is_generator].set_index('configuration').branch); V['in_gen_branch']=V.branch==V.gen_branch
ALL8=['forward','lateral','circular','long_x','long_y','long_z','big_circle','reorient']; ORIG=ALL8[:3]
rng=np.random.default_rng(20261218)
cfgs=list(V.configuration.unique()); print('poses',len(cfgs),'branches',V.groupby('configuration').branch.nunique().sum(),'vectors',len(V))
def canon(D): return D.sort_values('margin_deg',ascending=False).groupby(['configuration','branch']).head(1)
def outcomes(D,cols,n):
    D=D.copy(); D['score']=D[cols].sum(axis=1)/n; res={}
    for r in ['G','P2','P3','ORACLE','RANDOM']:
        out={}
        for c,g in D.groupby('configuration'):
            if r=='G': x=(g[g.is_generator] if g.is_generator.any() else g[g.in_gen_branch]).sort_values('margin_deg',ascending=False).iloc[0].score
            elif r=='P2': x=g.sort_values('margin_deg',ascending=False).iloc[0].score
            elif r=='P3': x=g.sort_values(['cond','margin_deg'],ascending=[True,False]).iloc[0].score
            elif r=='ORACLE': x=g.score.max()
            else: x=g.score.mean()
            out[c]=x
        res[r]=pd.Series(out)
    return pd.DataFrame(res).loc[cfgs]
def ptest(d,n=200000):
    d=np.asarray(d); obs=abs(d.mean()); cnt=0
    for _ in range(n//20000):
        f=rng.choice([-1,1],size=(20000,len(d))); cnt+=(np.abs((f*d).mean(axis=1))>=obs-1e-12).sum()
    return (cnt+1)/(n+1)
def boot(d,n=20000):
    d=np.asarray(d); idx=rng.integers(0,len(d),size=(n,len(d))); m_=d[idx].mean(axis=1); return np.percentile(m_,[2.5,97.5])
S=outcomes(canon(V),[f'{p}_ok' for p in ALL8],8)
print('\n=== PRIMARY: branch level, 8 paths, Newton solver')
for k in S: print(f'  {k:7s} {S[k].mean()*100:5.1f}%')
d=S.P2-S.RANDOM; p=ptest(d); lo,hi=boot(d)
print(f'  PRIMARY P2-RANDOM: mean diff {d.mean():+.4f} (fraction of 8 paths) = {d.mean()*8:+.3f} paths/pose; 95% bootstrap CI [{lo:+.4f}, {hi:+.4f}]; sign-flip p = {p:.4f}; wins {(d>1e-9).sum()} losses {(d<-1e-9).sum()} ties {(d.abs()<=1e-9).sum()}')
print('  => primary hypothesis', 'SUPPORTED (p<0.05, positive)' if (p<0.05 and d.mean()>0) else 'NOT supported')
print('\n=== SECONDARY (Holm across 4)')
sec=[('P3','RANDOM'),('G','RANDOM'),('P2','P3'),('P2','G')]; ps=[]
for a,b in sec:
    dd=S[a]-S[b]; pp=ptest(dd); ps.append(pp); print(f'  {a}-{b}: {dd.mean():+.4f} ({dd.mean()*8:+.3f} paths/pose), p={pp:.4f}, W{(dd>1e-9).sum()}/L{(dd<-1e-9).sum()}')
order=np.argsort(ps); adj=np.empty(4); run=0
for r,i in enumerate(order): run=max(run,(4-r)*ps[i]); adj[i]=min(run,1)
print('  Holm-adjusted p:',dict(zip([f'{a}-{b}' for a,b in sec],adj.round(4))))
print('  ORACLE-RANDOM headroom:',round((S.ORACLE-S.RANDOM).mean()*8,3),'paths/pose; poses where oracle>random:',int(((S.ORACLE-S.RANDOM)>1e-9).sum()))
print('\n=== EXPLORATORY')
Sv=outcomes(V,[f'{p}_ok' for p in ALL8],8); dv=Sv.P2-Sv.RANDOM
print(f'  vector level P2-RANDOM: {dv.mean()*8:+.3f} paths/pose, p={ptest(dv,100000):.4f}, W{(dv>1e-9).sum()}/L{(dv<-1e-9).sum()}')
S3=outcomes(canon(V),[f'{p}_dls' for p in ORIG],3); d3=S3.P2-S3.RANDOM
print(f'  DLS solver, 3 original paths, branch level: P2 {S3.P2.mean()*100:.1f}% RANDOM {S3.RANDOM.mean()*100:.1f}% ORACLE {S3.ORACLE.mean()*100:.1f}%; P2-RANDOM {d3.mean()*3:+.3f} paths/pose p={ptest(d3,100000):.4f}')
def tau_perm(D,col,n=2000):
    D=D.copy(); D['score']=D[[f'{p}_ok' for p in ALL8]].sum(axis=1)
    groups=[(g[col].values,g.score.values) for _,g in D.groupby('configuration') if len(g)>1]
    def stat(zs):
        tot=den=0
        for (x,_),z in zip(groups,zs):
            if np.ptp(z)==0 or np.ptp(x)==0: continue
            dx=np.sign(x[:,None]-x[None,:]); dz=np.sign(z[:,None]-z[None,:]); iu=np.triu_indices(len(x),1)
            tot+=(dx*dz)[iu].sum(); den+=np.sqrt((dx[iu]**2).sum()*(dz[iu]**2).sum())
        return tot/den if den else np.nan
    obs=stat([z for _,z in groups]); cnt=sum(abs(stat([rng.permutation(z) for _,z in groups]))>=abs(obs)-1e-12 for _ in range(n))
    return obs,(cnt+1)/(n+1)
for col in ['margin_deg','cond','sigma_min']:
    o,p=tau_perm(canon(V),col); print(f'  within-pose Kendall (branch level, 8 paths) {col:10s} tau={o:+.3f} p={p:.4f}')
S.to_csv('confirm_policy_scores_branch_8paths.csv'); Sv.to_csv('confirm_policy_scores_vector_8paths.csv')
print('\nfeasibility: (pose,path) pairs where no branch completes:',int((V.groupby('configuration')[[f'{p}_ok' for p in ALL8]].max()==0).sum().sum()),'of',len(cfgs)*8)
