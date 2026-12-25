"""Sensitivity of the branch-level P2 rule to ties in the margin.
In 620 of 684 branches several in-limit vectors share the top margin (the minimum is set by a joint
that is the same in every 2*pi twin). This script reports P2 - RANDOM when ties are resolved in
different ways, and the expected value over ties. Run: python3 -I tie_sensitivity.py"""
import os
HERE=os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
import pandas as pd,numpy as np
A=pd.read_csv('vector_results.csv'); B=pd.read_csv('vector_results_solver2.csv')
P8=['forward','lateral','circular','long_x','long_y','long_z','big_circle','reorient']
M=A[['configuration','vec','branch','margin_deg']].merge(B.drop(columns='branch'),on=['configuration','vec'])
M['s']=M[[p+'_ok' for p in P8]].astype(bool).mean(axis=1); M['mr']=M.margin_deg.round(6)
T=M[M.mr==M.groupby(['configuration','branch'])['mr'].transform('max')]
cnt=T.groupby(['configuration','branch']).size()
bm=T.groupby(['configuration','branch']).agg(m=('mr','max'),**{c:('s',c) for c in ['min','mean','max','first','last']}).reset_index()
print('branches',len(cnt),'| with tied top-margin vectors',int((cnt>1).sum()),'| tied vectors differ in outcome',int(((T.groupby(['configuration','branch']).s.max()-T.groupby(['configuration','branch']).s.min())>1e-9).sum()))
def p2(col): return pd.Series({c:d[d.m==d.m.max()][col].mean() for c,d in bm.groupby('configuration')})
rng=np.random.default_rng(20261222)
for col,label in [('min','worst tied vector'),('last','last tied vector'),('first','first tied vector'),('max','best tied vector'),('mean','expected over ties')]:
    x=p2(col); r=bm.groupby('configuration')[col].mean(); d=(x-r).values
    ci=np.percentile([d[rng.integers(0,len(d),len(d))].mean() for _ in range(20000)],[2.5,97.5])*100
    print(f'{label:20s} P2 {x.mean()*100:5.2f}%  RANDOM {r.mean()*100:5.2f}%  diff {d.mean()*100:+.2f} points  95% CI [{ci[0]:+.2f}, {ci[1]:+.2f}]')
