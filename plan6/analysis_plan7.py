"""Pre-specified analysis for PLAN7.md (fourth arm, ABB IRB 120-type). Usage: python3 -I analysis_plan7.py <folder with irb120_configs.csv and irb120_graph_results.csv>"""
import os,sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import numpy as np,pandas as pd
import irb120 as P
import plan4_loaders as B
D=np.pi/180; HOME=np.array([0,0,0,0,90,0])*D; TAU=0.8
F=sys.argv[1] if len(sys.argv)>1 else '.'
cfg=pd.read_csv(f'{F}/irb120_configs.csv').values*D; df=pd.read_csv(f'{F}/irb120_graph_results.csv')
Qs={i:P.in_limit_vectors(P.fk(q)) for i,q in enumerate(cfg)}
poses=B.from_csv(df,Qs,B.ALL,'ok'); rows=[]
for p in poses:
    Q,ok,mg,cd,pr=p['Q'],p['ok'],p['margin'],p['cond'],p['principal']; sc=ok.mean(axis=1)
    if len(sc)<2 or mg.max()<=0 or not pr.any(): continue
    d=((Q-HOME)**2).sum(axis=1); dd=np.where(mg>=TAU*mg.max(),d,np.inf); cdv=np.where(np.isnan(cd),np.inf,cd)
    rows.append(dict(RP=sc[pr].mean(),P2=sc[mg.argmax()],P3=sc[cdv.argmin()],HOME=sc[d.argmin()],MH=sc[dd.argmin()],ORACLE=sc.max(),RANDOM=sc.mean()))
R=pd.DataFrame(rows); print('poses',len(cfg),'analysed',len(R)); print('means %',(R.mean()*100).round(1).to_dict())
rng=np.random.default_rng(2027)
def perm_p(x,n=200000):
    s=rng.choice([-1,1],size=(n,len(x))); return ((np.abs((s*x).mean(axis=1))>=abs(x.mean())-1e-15).sum()+1)/(n+1)
def ci(x): return np.percentile([x[rng.integers(0,len(x),len(x))].mean() for _ in range(20000)],[2.5,97.5])*100
d=lambda a,b:(R[a]-R[b]).values
x=d('MH','RP'); l,h=ci(x); print(f'\nPRIMARY MH - RANDOM_PRINCIPAL: {x.mean()*100:+.2f} [{l:+.2f},{h:+.2f}] p={perm_p(x):.4f}')
sec=[(n,d(a,'RP')) for n,a in (('S1 P2 - RANDOM_PRINCIPAL','P2'),('S2 HOME - RANDOM_PRINCIPAL','HOME'),('S3 P3 - RANDOM_PRINCIPAL','P3'))]
res=[(n,x.mean()*100,*ci(x),perm_p(x)) for n,x in sec]; srt=sorted(range(3),key=lambda i:res[i][4]); hp={i:min(1,res[i][4]*(3-r)) for r,i in enumerate(srt)}
print('Secondary (Holm over three)')
for i,(n,m,l,h,p) in enumerate(res): print(f'{n}: {m:+.2f} [{l:+.2f},{h:+.2f}] p={p:.4f} Holm p={hp[i]:.4f}')
print('Non-inferiority (pass if lower 95% bound > -2.0 points)')
for b in ('HOME','P2'):
    x=d('MH',b); l,h=ci(x); print(f'N MH - {b}: {x.mean()*100:+.2f} [{l:+.2f},{h:+.2f}] '+('PASS' if l>-2 else 'FAIL'))
x=d('ORACLE','RP'); y=d('MH','RP'); print(f'Descriptive: MH recovers {y.mean()/x.mean()*100:.0f}% of the oracle gain over RANDOM_PRINCIPAL')
