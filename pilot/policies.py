import os,sys
HERE=os.path.dirname(os.path.abspath(__file__))
sys.path[:0]=[os.path.join(HERE,'source'),HERE]
os.chdir(HERE)
import numpy as np,pandas as pd
from scipy.stats import binomtest, kendalltau
rng=np.random.default_rng(20261216)
V=pd.read_csv('vector_results.csv'); PATHS=['forward','lateral','circular']
V['score']=V[[f'{p}_ok' for p in PATHS]].sum(axis=1)
V['gen_branch']=V.configuration.map(V[V.is_generator].set_index('configuration').branch)
V['in_gen_branch']=V.branch==V.gen_branch
# canonical vector per branch = max margin representation
Bc=V.sort_values('margin_deg',ascending=False).groupby(['configuration','branch']).head(1).copy()
Ball=V.copy()
cfgs=list(V.configuration.unique()); origin={c:('retained' if c.startswith('P') else 'LHS') for c in cfgs}
def pol(df,rule):
    out={}
    for c,g in df.groupby('configuration'):
        if rule=='G': r=(g[g.is_generator] if g.is_generator.any() else g[g.in_gen_branch]).sort_values('margin_deg',ascending=False).iloc[0]
        elif rule=='P2': r=g.sort_values(['margin_deg'],ascending=False).iloc[0]
        elif rule=='P3': r=g.sort_values(['cond','margin_deg'],ascending=[True,False]).iloc[0]
        elif rule=='ORACLE': r=g.sort_values('score',ascending=False).iloc[0]
        out[c]=r
    return out
def table(df,label):
    print(f'\n=== {label}: {len(df)} candidates over {df.configuration.nunique()} configs (mean {len(df)/30:.1f}/config)')
    res={}
    for rule in ['G','P2','P3','ORACLE']:
        sel=pol(df,rule); res[rule]=pd.Series({c:r.score for c,r in sel.items()})
    res['RANDOM']=df.groupby('configuration').score.mean()
    S=pd.DataFrame(res); 
    for k in S: print(f'{k:7s} mean completed paths {S[k].mean():.3f}/3  rate {S[k].mean()/3*100:.1f}%  (total {S[k].sum():.1f}/90)')
    # tests vs random: sign-flip permutation on paired differences
    def pperm(d,n=200000):
        d=d.values; obs=abs(d.mean()); f=rng.choice([-1,1],size=(n,len(d))); return (np.abs((f*d).mean(axis=1))>=obs-1e-12).mean()
    for a,b in [('P2','RANDOM'),('P3','RANDOM'),('G','RANDOM'),('P2','G'),('P2','P3'),('P3','G')]:
        d=S[a]-S[b]; w=(d>1e-9).sum(); l=(d<-1e-9).sum()
        sp=binomtest(w,w+l,0.5).pvalue if w+l>0 else 1.0
        print(f'  {a}-{b}: mean diff {d.mean():+.3f} paths/config, wins {w} losses {l} ties {30-w-l}; exact sign p={sp:.3f}; sign-flip perm p={pperm(d):.3f}')
    return S
S1=table(Bc,'BRANCH level (canonical max-margin vector per branch)')
S2=table(Ball,'VECTOR level (all in-limit joint vectors)')
S1.to_csv('policy_scores_branch.csv'); S2.to_csv('policy_scores_vector.csv')
# stratified (within-config) Kendall association, permutation test
def strat(df,col,y='score',n=5000):
    def stat(d):
        tot=0;den=0
        for c,g in d.groupby('configuration'):
            x=g[col].values; z=g[y].values
            if len(g)<2 or np.ptp(z)==0 or np.ptp(x)==0: continue
            dx=np.sign(x[:,None]-x[None,:]); dz=np.sign(z[:,None]-z[None,:]); iu=np.triu_indices(len(g),1)
            tot+=(dx*dz)[iu].sum(); den+=np.sqrt((dx[iu]**2).sum()*(dz[iu]**2).sum())
        return tot/den if den else np.nan
    obs=stat(d:=df.copy()); cnt=0; 
    groups=[g for _,g in df.groupby('configuration')]
    for _ in range(n):
        dd=df.copy(); dd[y]=dd.groupby('configuration')[y].transform(lambda s:rng.permutation(s.values)); 
        if abs(stat(dd))>=abs(obs)-1e-12: cnt+=1
    return obs,(cnt+1)/(n+1)
print('\n=== Within-configuration (stratified) Kendall tau-b vs completed paths (branch level)')
for col in ['margin_deg','cond','sigma_min']:
    o,p=strat(Bc,col,n=2000); print(f'  {col:10s} tau={o:+.3f}  perm p={p:.4f}')
print('=== same, all vectors')
for col in ['margin_deg','cond','sigma_min']:
    o,p=strat(Ball,col,n=1000); print(f'  {col:10s} tau={o:+.3f}  perm p={p:.4f}')
# pooled for contrast
from scipy.stats import spearmanr
print('\nPooled Spearman (branch level):',{c:round(spearmanr(Bc[c],Bc.score)[0],3) for c in ['margin_deg','cond','sigma_min']})
# by origin and misc
print('\nBranch-level score distribution',Bc.score.value_counts().sort_index().to_dict(),'; mean',Bc.score.mean())
print('Path success rates: branch-level by path',{p:round(Bc[f"{p}_ok"].mean(),3) for p in PATHS})
print('by origin (branch level, random baseline rate):',{o:round(Bc[Bc.configuration.map(origin)==o].score.mean()/3,3) for o in ['retained','LHS']})
print('generator branch score mean',Bc[Bc.in_gen_branch].score.mean(),'; non-generator',Bc[~Bc.in_gen_branch].score.mean())
