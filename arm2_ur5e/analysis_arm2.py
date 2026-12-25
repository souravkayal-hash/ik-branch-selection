import os; HERE=os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
import numpy as np,pandas as pd,sys
F=sys.argv[1] if len(sys.argv)>1 else 'ur5e_graph_results.csv'; print('FILE',F)
R=pd.read_csv(F); ALL=['forward','lateral','circular','long_x','long_y','long_z','big_circle','reorient']
nb=R.groupby('pose').n_branches.first(); print('poses',len(nb),'branch counts',nb.value_counts().sort_index().to_dict(),'mean',round(nb.mean(),2))
rng=np.random.default_rng(11)
def ci(x): return np.percentile([x[rng.integers(0,len(x),len(x))].mean() for _ in range(20000)],[2.5,97.5])*100
for d in (5,10):
    okc=f'ok_d{d}'; S=R.pivot_table(index=['pose','branch'],columns='path',values=okc,aggfunc='max').astype(float)
    S['score']=S[ALL].mean(axis=1); M=R.groupby(['pose','branch']).agg(margin=('margin','first'),cond=('cond','first'),gen=('gen','first')); S=S.join(M)
    feas=sum(S.groupby('pose')[p].max().sum() for p in ALL)
    rows=[]
    for p_,g in S.groupby('pose'):
        r=dict(RANDOM=g.score.mean(),P2=g.loc[g.margin.idxmax()].score,P3=g.loc[g.cond.idxmin()].score,G=g[g.gen].score.mean(),ORACLE_pose=g.score.max())
        r['PATHAWARE_FULL']=np.mean([g[p].max() for p in ALL])
        for K in (5,10,25,50):
            s=[]
            for p in ALL:
                lk=R[(R.pose==p_)&(R.path==p)&(R[f'k{K}_d{d}'])]; s.append(lk[okc].mean() if len(lk) else 0.0)
            r[f'LOOK{K}']=np.mean(s)
        rows.append(r)
    X=pd.DataFrame(rows); print(f'\n=== UR5e-type, delta {d} deg: feasible pose-path pairs {int(feas)}/{len(nb)*8}; mean completion over 8 paths (%)')
    print((X.mean()*100).round(1).to_string())
    for a,b in (('P2','RANDOM'),('P3','RANDOM'),('G','RANDOM'),('P3','P2')):
        x=(X[a]-X[b]).values; l,h=ci(x); print(f'{a}-{b}: {x.mean()*100:+.2f} points [{l:+.2f}, {h:+.2f}]  wins {int((x>1e-9).sum())} losses {int((x<-1e-9).sum())}')
    print(f'oracle-RANDOM {(X.ORACLE_pose-X.RANDOM).mean()*100:.1f} points; P3 share of pose oracle gain {(X.P3-X.RANDOM).mean()/(X.ORACLE_pose-X.RANDOM).mean()*100:.0f}%; P2 share {(X.P2-X.RANDOM).mean()/(X.ORACLE_pose-X.RANDOM).mean()*100:.0f}%')
