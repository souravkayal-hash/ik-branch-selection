import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
INK='#191919'; GREY='#8a8a8a'; B='#257de0'; O='#f47230'; A='#00b894'; Y='#f2a600'
# ---------- Fig A: layered graph schematic ----------
fig,ax=plt.subplots(figsize=(6.6,3.5),dpi=200); ax.set_xlim(-0.6,6.6); ax.set_ylim(-0.9,4.4); ax.axis('off')
xs=[0,1.6,3.2,4.8,6.0]; labels=['waypoint 1','waypoint 2','waypoint 3','…','waypoint 101']
ys={0:[3.4,2.4,1.4,0.4],1:[3.4,2.4,1.4,0.4],2:[3.0,2.0,1.0],3:[3.0,2.0,1.0],4:[3.0,2.0,1.0]}
edges=[(0,0,1,0),(0,1,1,0),(0,1,1,1),(0,2,1,2),(0,3,1,3),(1,0,2,0),(1,1,2,0),(1,2,2,1),(1,2,2,2),(1,3,2,2),
       (2,0,3,0),(2,1,3,1),(2,2,3,2),(3,0,4,0),(3,1,4,1)]
for a,i,b,j in edges: ax.plot([xs[a],xs[b]],[ys[a][i],ys[b][j]],color='#c8c8c8',lw=1,zorder=1)
good=[(0,1),(1,1),(2,1),(3,1),(4,1)]
for (a,i),(b,j) in zip(good[:-1],good[1:]): ax.plot([xs[a],xs[b]],[ys[a][i],ys[b][j]],color=B,lw=2.4,zorder=2)
for k in range(5):
    for i,y in enumerate(ys[k]):
        c='white'; ec=GREY
        if (k,i) in good: c=B; ec=B
        ax.scatter(xs[k],y,s=70,color=c,edgecolor=ec,lw=1.3,zorder=3)
    ax.text(xs[k],4.15,labels[k],ha='center',fontsize=8,color=INK)
# dead-end start
ax.scatter(xs[0],ys[0][3],s=70,color='white',edgecolor=O,lw=2,zorder=4)
ax.text(-0.15,ys[0][3],'dead-end start\n(chain breaks before\nwaypoint 101)',ha='right',va='center',fontsize=7.5,color=O)
ax.text(-0.15,ys[0][1],'feasible start',ha='right',va='center',fontsize=7.5,color=B)
ax.text(3.0,-0.55,'Each node is one in-limit joint vector. An edge joins vectors of adjacent waypoints whose largest joint step is \u2264 \u03b4.\nA start is feasible if a chain of edges reaches waypoint 101 (blue). A one-shot rule must choose the start without seeing this graph.',ha='center',fontsize=7.2,color='#555')
plt.tight_layout(); plt.savefig('fig_graph_schematic.png'); plt.close()
# ---------- Fig B: gains over principal baseline ----------
S=[('KR16-type',            {'MARGIN':(4.29,2.49,6.22),'HOME':(3.54,1.32,5.65),'CURRENT':(0.97,0.28,1.72)}),
   ('PUMA-type',            {'MARGIN':(3.39,2.02,4.75),'HOME':(3.12,1.69,4.49),'CURRENT':(0.84,0.19,1.51),'COND':(-2.52,-4.68,-0.46)}),
   ('UR5e-type, \u00b1180\u00b0',{'MARGIN':(6.44,4.45,8.36),'HOME':(7.69,5.60,9.73),'CURRENT':(3.28,2.42,4.11),'COND':(5.61,3.36,7.84)}),
   ('UR5e-type, \u00b1360\u00b0',{'MARGIN':(-0.74,-2.46,0.92),'HOME':(1.43,-0.33,3.14),'CURRENT':(0.14,-0.23,0.48),'COND':(-1.82,-4.32,0.63)}),
   ('Task cell',            {'MARGIN':(4.40,2.70,6.10),'HOME':(6.80,5.40,8.20),'CURRENT':(0.23,-0.03,0.49)})]
R=[('MARGIN',B,'o','Margin'),('HOME',O,'s','Ready pose'),('CURRENT',A,'^','Current state'),('COND',Y,'D','Condition no.')]
fig,ax=plt.subplots(figsize=(6.6,4.6),dpi=200); y=0; ticks=[]; labs=[]
for name,d in S:
    top=y
    for r,c,m,lab in R:
        if r in d:
            v,l,h=d[r]; ax.errorbar(v,y,xerr=[[v-l],[h-v]],fmt=m,color=c,ecolor=c,capsize=2.5,lw=1.4,ms=5.5,mec='#333',mew=.5)
            if v<-8: ax.text(-7.6,y,f'{v:+.1f}',va='center',ha='left',fontsize=6.5,color='#555')
            y-=0.62
    ax.text(-6.4,(top+y+0.62)/2,name,ha='right',va='center',fontsize=8,fontweight='bold',color=INK)
    y-=0.75
ax.axvline(0,color='#555',lw=1); ax.set_xlim(-6,10.5); ax.set_ylim(y+0.4,0.6); ax.set_yticks([])
ax.set_xlabel('Gain over a random pick among principal vectors (percentage points, 95% bootstrap interval)',fontsize=7.8)
for s in ('top','right','left'): ax.spines[s].set_visible(False)
ax.grid(axis='x',color='#e2e2e2',lw=.6); ax.tick_params(labelsize=8)
for r,c,m,lab in R: ax.scatter([],[],marker=m,color=c,edgecolor='#333',lw=.5,s=30,label=lab)
ax.legend(loc='upper right',bbox_to_anchor=(1.0,0.80),fontsize=7.5,frameon=False)
plt.subplots_adjust(left=0.2,right=0.97,top=0.97,bottom=0.12); plt.savefig('fig_main_gains.png'); plt.close()
