import os
HERE=os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
import pandas as pd,numpy as np
A=pd.read_csv('vector_results.csv'); B=pd.read_csv('vector_results_solver2.csv')
P8=['forward','lateral','circular','long_x','long_y','long_z','big_circle','reorient']; P3=P8[:3]
A=A.set_index(['configuration','vec']); B=B.set_index(['configuration','vec']).loc[A.index]
print('vector-level tests, 3 original paths:',len(A)*3)
n2=0
for p in P3:
    a=A[p+'_ok'].astype(bool); b=B[p+'_ok'].astype(bool)
    print(f'{p}: Solver1 {a.mean()*100:.1f}%  Solver2 {b.mean()*100:.1f}%  S2 completes, S1 fails: {(b&~a).sum()}  S1 completes, S2 fails: {(a&~b).sum()}')
    n2+=(b&~a).sum()
print('S2 completes where S1 fails:',n2,'of',len(A)*3,f'({n2/(len(A)*3)*100:.1f}%)')
tot=len(B)*8; fails=0; nc=0; jl=0
for p in P8:
    ok=B[p+'_ok'].astype(bool); fails+=(~ok).sum(); w=B[p+'_why']; nc+=(w=='no_convergence').sum(); jl+=(w=='joint_limit_exit').sum()
print('Solver 2, all eight paths, vector level: tests',tot,'failed',fails,'non-convergence',nc,'joint-limit exits',jl)
# branch level: one vector per branch = largest margin
M=A[['branch','margin_deg']].reset_index().merge(B.drop(columns='branch').reset_index(),on=['configuration','vec'])
idx=M.groupby(['configuration','branch'])['margin_deg'].idxmax(); Bl=M.loc[idx]
print('branches',len(Bl))
pp=[]
for p in P8:
    pp.append(Bl[p+'_ok'].astype(bool).mean()*100); print(f'branch-level Solver 2 {p}: {pp[-1]:.1f}%  (pooled over branches)')
print(f'mean of pooled branch rates: {np.mean(pp):.1f}%')
S=pd.read_csv('confirm_policy_scores_branch_8paths.csv',index_col=0)
print('per-pose-averaged RANDOM (the paper\'s statistic):',f'{S.RANDOM.mean()*100:.1f}%')
