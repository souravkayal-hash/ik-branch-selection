"""Wall-clock cost (single process, one core) of: one-shot rule at the start pose; full path-aware graph search over 101 waypoints. KR16-type arm."""
import os,sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[os.path.join(HERE,'source'),HERE]; os.chdir(HERE)
import time,numpy as np,pandas as pd
import fast_ik as F, rehab_reaching_study as m, track2 as t2, graph_search as G
C=pd.read_csv('confirm_configs.csv'); ts1=[];tp=[];te=[];tg=[]
for i in range(0,150,15):
    row=C.iloc[i]; q0=np.deg2rad(row[[f'q{j}_deg' for j in range(1,7)]].values.astype(float)); T0=m.fk(q0)
    t=time.perf_counter(); L=np.array([np.degrees(s['q']) for s in F.enumerate_ik_fast(T0)]); ts1.append(time.perf_counter()-t)
    for p in ('long_x','big_circle','reorient'):
        P=G.poses(T0,p)
        t=time.perf_counter(); layers=[np.array([np.degrees(s['q']) for s in F.enumerate_ik_fast(T)]).reshape(-1,6) for T in P]; te.append(time.perf_counter()-t)
        t=time.perf_counter(); G.good_sets(layers,5.0,[None]); tg.append(time.perf_counter()-t)
print(f'KR16-type: one-shot start enumeration {np.mean(ts1)*1e3:.1f} ms (median {np.median(ts1)*1e3:.1f}); path-aware: enumeration over 101 waypoints {np.mean(te)*1e3:.0f} ms + graph pass {np.mean(tg)*1e3:.0f} ms = {(np.mean(te)+np.mean(tg))*1e3:.0f} ms per pose-path (n={len(te)})')
