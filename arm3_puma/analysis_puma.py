import os,sys; HERE=os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
import numpy as np,pandas as pd
ALL=['forward','lateral','circular','long_x','long_y','long_z','big_circle','reorient']
R=pd.read_csv('puma_graph_results.csv'); nv=R.groupby('pose').n_vec.first(); print('poses',len(nv),'vectors per pose: mean',round(nv.mean(),2),'dist',nv.value_counts().sort_index().to_dict())
S=R.pivot_table(index=['pose','branch'],columns='path',values='ok',aggfunc='max').astype(float); S['score']=S[ALL].mean(axis=1)
S=S.join(R.groupby(['pose','branch']).agg(margin=('margin','first'),mn=('margin_norm','first'),cond=('cond','first'),pr=('principal','first'),gen=('gen','first')))
K50=R.pivot_table(index=['pose','branch'],columns='path',values='k50',aggfunc='max')
rows=[]
for p,g in S.groupby('pose'):
    sc=g.score.values; pr=g.pr.values.astype(bool)
    r=dict(RANDOM=sc.mean(),RANDOM_PRINCIPAL=sc[pr].mean() if pr.any() else np.nan,P2=sc[g.margin.values.argmax()],P2n=sc[g.mn.values.argmax()],P3=sc[g.cond.values.argmin()],G=sc[g.gen.values.astype(bool)].mean(),ORACLE=sc.max(),PATHAWARE_FULL=np.mean([g[a].max() for a in ALL]))
    k=K50.loc[p]; r['LOOK50']=np.mean([ (g.loc[k[a].values.astype(bool),a].mean() if k[a].any() else 0.0) for a in ALL]); rows.append(r)
D=pd.DataFrame(rows); feas=sum(S.groupby('pose')[a].max().sum() for a in ALL)
print('feasible pose-path pairs',int(feas),'of',len(D)*8); print((D.mean()*100).round(1).to_dict())
rng=np.random.default_rng(4)
def ci(x): return np.percentile([x[rng.integers(0,len(x),len(x))].mean() for _ in range(20000)],[2.5,97.5])*100
for a,b in (('P2','RANDOM'),('P2n','RANDOM'),('P3','RANDOM'),('P2','RANDOM_PRINCIPAL'),('P2n','RANDOM_PRINCIPAL'),('P3','RANDOM_PRINCIPAL'),('P3','P2'),('P2n','P2')):
    x=(D[a]-D[b]).dropna().values; l,h=ci(x); print(f'{a}-{b}: {x.mean()*100:+.2f} [{l:+.2f},{h:+.2f}] (n={len(x)})')
print('P2 share of oracle gain over RANDOM',round((D.P2-D.RANDOM).mean()/(D.ORACLE-D.RANDOM).mean()*100),'%; P3',round((D.P3-D.RANDOM).mean()/(D.ORACLE-D.RANDOM).mean()*100),'%')
