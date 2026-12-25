import json,os,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
B=os.path.dirname(os.path.abspath(__file__)); d=json.load(open(B+'/fig4_data.json'))
sets=[('PUMA','PUMA-type'),('UR5e180','UR5e-type \u00b1180\u00b0'),('UR5e360','UR5e-type \u00b1360\u00b0'),('Task','Task cell'),('IRB','IRB 120-type')]
rules=[('P2','Margin','#257de0','o'),('HOME','Ready pose','#f47230','s'),('MH','Hybrid (MH)','#00b894','D')]
fig,ax=plt.subplots(figsize=(7.2,4.2),dpi=200); ax.set_facecolor('white')
off={'P2':-0.22,'HOME':0,'MH':0.22}
for i,(k,lab) in enumerate(sets):
    y=len(sets)-1-i
    for r,nm,c,m in rules:
        mu,lo,hi=d[k][r]; ax.plot([lo,hi],[y+off[r]]*2,color=c,lw=2,solid_capstyle='round',zorder=2)
        ax.plot(mu,y+off[r],marker=m,ms=7,color=c,mec='white',mew=1.2,ls='',zorder=3,label=nm if i==0 else None)
ax.axvline(0,color='#888',lw=1,zorder=1)
ax.set_yticks(range(len(sets))); ax.set_yticklabels([s[1] for s in reversed(sets)],fontsize=9)
ax.set_xlabel('Gain over a random pick among principal vectors (percentage points)',fontsize=9)
ax.tick_params(axis='x',labelsize=8); ax.grid(axis='x',color='#e6e6e6',lw=0.8); ax.set_axisbelow(True)
for s in ('top','right','left'): ax.spines[s].set_visible(False)
ax.legend(frameon=False,fontsize=8.5,loc='upper right',ncol=1)
plt.tight_layout(); plt.savefig(B+'/fig_fresh_data_gains.png'); print('ok')
