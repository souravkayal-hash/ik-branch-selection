import os
HERE=os.path.dirname(os.path.abspath(__file__)); C=os.path.join(HERE,'..','confirmatory'); os.chdir(HERE)
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
C1,C2,C3,C4='#257de0','#f47230','#00b894','#f2a600'; INK='#191919'; INK2='#666666'; GRID='#e6e6e6'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.edgecolor':'#b0b0b0','axes.labelcolor':INK,'text.color':INK,'xtick.color':INK2,'ytick.color':INK2,'axes.spines.top':False,'axes.spines.right':False})
def clean(ax,grid='y'):
    ax.set_axisbelow(True); ax.grid(axis=grid,color=GRID,lw=0.8)
# ---- Fig 1: coverage by number of true branches (confirmatory)
R=pd.read_csv(C+'/restart_vs_exact.csv')
g=R.groupby('true_branches').agg(n=('configuration','size'),tb=('true_branches','sum'),found=('branches_found','sum'),cls=('restart_classes','sum'),dup=('dup_classes','sum')).reset_index()
fig,ax=plt.subplots(figsize=(6.2,3.3))
x=np.arange(len(g)); w=0.36
rec=g.found/g.tb*100; dp=g.dup/g.cls*100
b1=ax.bar(x-w/2-0.01,rec,w,color=C1,label='True branches found by 20 restarts'); b2=ax.bar(x+w/2+0.01,dp,w,color=C2,label='Reported classes that duplicate a found branch')
for b,v in list(zip(b1,rec))+list(zip(b2,dp)): ax.text(b.get_x()+b.get_width()/2,v+1.5,f'{v:.0f}%',ha='center',fontsize=8.5,color=INK)
ax.set_xticks(x); ax.set_xticklabels([f'{int(t)} branches\n({n} poses)' for t,n in zip(g.true_branches,g.n)])
ax.set_ylim(0,100); ax.set_ylabel('Percent'); ax.set_xlabel('True IK branches in the pose (confirmatory set, 150 poses)'); clean(ax)
ax.legend(frameon=False,loc='upper center',bbox_to_anchor=(0.5,1.27),ncol=1,fontsize=8.5)
fig.tight_layout(); fig.savefig('fig1_coverage.png',dpi=300); plt.close(fig)
print(g.assign(rec=rec.round(1),dup=dp.round(1)).to_string())
# ---- Fig 2: failure causes
causes=['Target pose unreachable\nfor every branch','Solver artefact:\nin-limit solution nearby','Branch lost near singularity\nor workspace boundary','Branch leaves the\njoint limits']
pilot=np.array([12,14,8,5])/39*100; conf=np.array([162,134,113,69])/478*100
fig,ax=plt.subplots(figsize=(6.2,3.6)); y=np.arange(4)[::-1]; h=0.36
bp=ax.barh(y+h/2+0.01,pilot,h,color=C2,label='Pilot (39 failures)'); bc=ax.barh(y-h/2-0.01,conf,h,color=C1,label='Confirmatory (478 failures)')
for b,v in list(zip(bp,pilot))+list(zip(bc,conf)): ax.text(v+0.8,b.get_y()+b.get_height()/2,f'{v:.0f}%',va='center',fontsize=8.5)
ax.set_yticks(y); ax.set_yticklabels(causes); ax.set_xlim(0,45); ax.set_xlabel('Share of failed path tests (Solver 1, three original paths)'); clean(ax,'x')
ax.legend(frameon=False,loc='lower right',fontsize=8.5); fig.tight_layout(); fig.savefig('fig2_failures.png',dpi=300); plt.close(fig)
# ---- Fig 3: policies with CI
S=pd.read_csv(C+'/confirm_policy_scores_branch_8paths.csv',index_col=0)
rng=np.random.default_rng(1); order=['RANDOM','G','P3','P2','ORACLE']; lab={'RANDOM':'Random branch','G':'G: generating branch','P3':'P3: smallest condition number','P2':'P2: largest margin','ORACLE':'Oracle (best branch)'}
fig,a=plt.subplots(figsize=(6.2,3.2)); y=np.arange(len(order))[::-1]
for yi,k in zip(y,order):
    v=S[k].values; m=v.mean()*100; bs=np.percentile([v[rng.integers(0,len(v),len(v))].mean() for _ in range(5000)],[2.5,97.5])*100
    col=C1 if k=='P2' else '#8a8a8a'
    a.plot([bs[0],bs[1]],[yi,yi],color=col,lw=2,solid_capstyle='round'); a.plot(m,yi,'o',ms=8,color=col,mec='white',mew=1.5)
    a.text(bs[1]+0.6,yi,f'{m:.1f}%',va='center',fontsize=8.5)
a.set_yticks(y); a.set_yticklabels([lab[k] for k in order]); a.set_xlim(74,93); a.set_xlabel('Mean path completion over 8 paths, 150 poses (95% bootstrap CI)'); clean(a,'x')
fig.tight_layout(); fig.savefig('fig3_policies.png',dpi=300); plt.close(fig)
# ---- Fig 4: within-pose tau
fig,b=plt.subplots(figsize=(6.2,3.3))
meas=['Joint-limit margin','Condition number','Smallest singular value']; pil=[0.699,-0.235,0.262]; con=[0.457,-0.239,0.209]; x=np.arange(3); w=0.36
b1=b.bar(x-w/2-0.01,pil,w,color=C2,label='Pilot (30 poses)'); b2=b.bar(x+w/2+0.01,con,w,color=C1,label='Confirmatory (150 poses)')
for bb,v in list(zip(b1,pil))+list(zip(b2,con)):
    t=('+' if v>0 else '\u2212')+f'{abs(v):.2f}'
    b.text(bb.get_x()+bb.get_width()/2,v+(0.02 if v>0 else -0.02),t,ha='center',va='bottom' if v>0 else 'top',fontsize=8.5)
b.axhline(0,color='#b0b0b0',lw=0.8); b.set_xticks(x); b.set_xticklabels(meas,fontsize=8.5); b.set_ylim(-0.42,0.9); b.set_ylabel('Within-pose Kendall \u03c4 with\ncompleted paths'); clean(b)
b.legend(frameon=False,fontsize=8.5,loc='upper right')
fig.tight_layout(); fig.savefig('fig4_tau.png',dpi=300); plt.close(fig)
