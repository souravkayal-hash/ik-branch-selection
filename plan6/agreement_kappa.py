"""Exploratory: agreement, Cohen's kappa and discordant counts between graph and executor outcomes, at matched step thresholds where the graph file has them. Usage: python3 -I agreement_kappa.py [dir with run_ur-ur5e_graph_results_*.csv] (default: plan6/results_confirmatory)"""
import sys,os
import numpy as np,pandas as pd
H=os.path.dirname(os.path.abspath(__file__)); R=sys.argv[1] if len(sys.argv)>1 else os.path.join(H,'results_confirmatory')
def stats(name,g,e):
    g=np.asarray(g,bool); e=np.asarray(e,bool); n=len(g); po=(g==e).mean(); pg,pe=g.mean(),e.mean(); pc=pg*pe+(1-pg)*(1-pe)
    k=(po-pc)/(1-pc) if pc<1 else float('nan'); a=int((e&~g).sum()); b=int((~e&g).sum())
    print(f'{name}: pairs {n}, agreement {po*100:.2f}%, kappa {k:.3f}, executor-only {a}, graph-only {b}, graph success {pg*100:.1f}%, executor success {pe*100:.1f}%')
# IRB 120: executor 5 and 10 deg vs graph 5 deg
x=pd.read_csv(os.path.join(H,'results_executor/executor_outcomes.csv')); stats('IRB 120 (executor 5 deg vs graph 5 deg)',x.ok5,x.ok); 
# KR16 executor (10 deg) vs graph d10 and d5
C=os.path.join(os.path.dirname(H),'confirmatory/graph_results_long.csv'); g=pd.read_csv(C); e=pd.read_csv(os.path.join(H,'results_executor_kr16/graph_results_long_executor.csv'))
stats('KR16 (executor 10 deg vs graph 10 deg)',g.ok_d10,e.ok_d5); stats('KR16 (executor 10 deg vs graph 5 deg)',g.ok_d5,e.ok_d5)
for nm,gf,ef in (('UR5e 180',f'{R}/run_ur-ur5e_graph_results_lim180.csv',os.path.join(H,'results_executor/exec_ur180-ur5e_graph_results_lim180.csv')),('UR5e 360',f'{R}/run_ur-ur5e_graph_results_full360.csv',os.path.join(H,'results_executor/exec_ur360-ur5e_graph_results_full360.csv.gz'))):
    if os.path.exists(gf) and os.path.exists(ef):
        g=pd.read_csv(gf); e=pd.read_csv(ef); stats(f'{nm} (executor 10 deg vs graph 10 deg)',g.ok_d10,e.ok_d5); stats(f'{nm} (executor 10 deg vs graph 5 deg)',g.ok_d5,e.ok_d5)
    else: print(nm,'files missing',gf,ef)
