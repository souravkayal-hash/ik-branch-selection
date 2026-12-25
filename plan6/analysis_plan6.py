"""Pre-specified analysis for PLAN6.md. Reuses the loaders of baselines_practical.py (plan4 folder, copied here as plan4_loaders.py).
Usage: python3 -I analysis_plan6.py   with environment variables
  P6_PUMA_DIR, P6_UR_DIR, P6_TASK_DIR  (folders holding the run CSVs; default = PLAN3 / PLAN2 data, used only for the dry run)
  P6_SEED_UR, P6_SEED_TASK             (default 20270105, 20270402 = dry run)
Rule MH: keep vectors with margin >= 0.8 x best margin, take the one nearest the ready pose."""
import sys,os
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.dirname(HERE)
E=os.environ; PUMA=E.get('P6_PUMA_DIR',f'{ROOT}/plan3/confirmatory_run_seeds20270401_20270402'); UR=E.get('P6_UR_DIR',f'{ROOT}/arm2_ur5e/confirmatory_run_seed20270105'); TASK=E.get('P6_TASK_DIR',f'{ROOT}/plan3/confirmatory_run_seeds20270401_20270402')
SUR=E.get('P6_SEED_UR','20270105'); STASK=E.get('P6_SEED_TASK','20270402')
src=open(os.path.join(HERE,'plan4_loaders.py')).read()
src=src.replace("def score(","def score_orig(").replace("def report(","def report_orig(")
src=src.replace("(('PUMA exploratory seed 20270301',f'{ROOT}/arm3_puma'),('PUMA PLAN3 seed 20270401',f'{ROOT}/plan3/confirmatory_run_seeds20270401_20270402'))","(('PUMA',PUMA),)")
src=src.replace("{ROOT}/arm2_ur5e/confirmatory_run_seed20270105","{UR}").replace("seed=20270105","seed=int(SUR)")
src=src.replace("f'{ROOT}/plan3/confirmatory_run_seeds20270401_20270402/task_paths_360.csv'","f'{TASK}/task_paths_360.csv'").replace("default_rng(20270402)","default_rng(int(STASK))")
src=src.replace("HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.dirname(HERE)","")
mine='''
TAU=0.8
def score(poses,home,lo,hi):
    rows=[]
    for P in poses:
        Q,ok,mg,pr=P['Q'],P['ok'],P['margin'],P['principal']
        sc=ok.mean(axis=1)
        if len(sc)<2 or mg.max()<=0 or not pr.any(): continue
        d=((Q-home)**2).sum(axis=1); dd=np.where(mg>=TAU*mg.max(),d,np.inf)
        rows.append(dict(RP=sc[pr].mean(),P2=sc[mg.argmax()],HOME=sc[d.argmin()],MH=sc[dd.argmin()]))
    return pd.DataFrame(rows)
def report(name,df): RES[name.split()[0]+('180' if '180' in name else '360' if '360' in name and 'UR5e' in name else '')]=df
'''
src=src.replace("ALL=['forward'",mine+"\nALL=['forward'",1)
g={'RES':{},'ROOT':ROOT,'__name__':'__main__','__file__':os.path.join(HERE,'plan4_loaders.py'),'PUMA':PUMA,'UR':UR,'TASK':TASK,'SUR':SUR,'STASK':STASK}
for w in ('puma','ur180','ur360','task'):
    sys.argv=['x',w]; exec(compile(src,'p6','exec'),g)
import numpy as np
RES=g['RES']; rng=np.random.default_rng(2027)
def perm_p(x,n=200000):
    s=rng.choice([-1,1],size=(n,len(x))); return ((np.abs((s*x).mean(axis=1))>=abs(x.mean())-1e-15).sum()+1)/(n+1)
def ci(x): return np.percentile([x[rng.integers(0,len(x),len(x))].mean() for _ in range(20000)],[2.5,97.5])*100
print('settings found:',{k:len(v) for k,v in RES.items()})
D=lambda s,a,b:(RES[s][a]-RES[s][b]).values
def line(tag,x,p=True):
    l,h=ci(x); return (tag,x.mean()*100,l,h,perm_p(x) if p else None)
print('\n== Primary (each alpha 0.05, two-sided permutation test)')
for tag,s in (('P-A task cell: MH - P2','Task'),('P-B UR5e +-360: MH - P2','UR5e360')):
    t,m,l,h,p=line(tag,D(s,'MH','P2')); print(f'{t}: {m:+.2f} [{l:+.2f},{h:+.2f}] p={p:.4f}')
print('\n== Secondary (Holm over three)')
sec=[line(t,D(s,'MH','RP')) for t,s in (('S1 PUMA: MH - RANDOM_PRINCIPAL','PUMA'),('S2 UR5e +-180: MH - RANDOM_PRINCIPAL','UR5e180'),('S3 task cell: MH - RANDOM_PRINCIPAL','Task'))]
srt=sorted(range(3),key=lambda i:sec[i][4]); hp={}
for r,i in enumerate(srt): hp[i]=min(1,sec[i][4]*(3-r))
for i,(t,m,l,h,p) in enumerate(sec): print(f'{t}: {m:+.2f} [{l:+.2f},{h:+.2f}] p={p:.4f} Holm p={hp[i]:.4f}')
print('\n== Non-inferiority (pass if lower 95% bound > -2.0 points)')
for s,nm in (('PUMA','PUMA'),('UR5e180','UR5e +-180'),('UR5e360','UR5e +-360'),('Task','task cell')):
    for b in (('HOME','P2') if s in('PUMA','UR5e180') else ('HOME',)):
        t,m,l,h,_=line(f'N {nm}: MH - {b}',D(s,'MH',b),False); print(f'{t}: {m:+.2f} [{l:+.2f},{h:+.2f}] '+('PASS' if l>-2.0 else 'FAIL'))
print('\n== Descriptive means (percent)')
for s,v in RES.items(): print(s,(v.mean()*100).round(1).to_dict())
