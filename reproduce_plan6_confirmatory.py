"""Re-runs the pre-specified PLAN6 analysis on the archived confirmatory run files (results_confirmatory/) and compares the output with results_plan6_confirmatory.txt.
The archived files carry a run_ prefix, so a temporary folder with the expected names is built first. Usage: python3 -I reproduce_plan6_confirmatory.py"""
import os,sys,subprocess,tempfile,shutil
H=os.path.dirname(os.path.abspath(__file__)); RC=os.path.join(H,'results_confirmatory')
with tempfile.TemporaryDirectory() as t:
    for sub,files in (('puma',{'run_puma-puma_graph_results.csv':'puma_graph_results.csv','run_puma-puma_configs.csv':'puma_configs.csv'}),
                      ('ur',{'run_ur-ur5e_graph_results_full360.csv':'ur5e_graph_results_full360.csv','run_ur-ur5e_graph_results_lim180.csv':'ur5e_graph_results_lim180.csv'}),
                      ('task',{'run_task-task_paths_360.csv':'task_paths_360.csv'})):
        os.makedirs(os.path.join(t,sub))
        for a,b in files.items(): os.symlink(os.path.join(RC,a),os.path.join(t,sub,b))
    env=dict(os.environ,P6_PUMA_DIR=f'{t}/puma',P6_UR_DIR=f'{t}/ur',P6_TASK_DIR=f'{t}/task',P6_SEED_UR='20270502',P6_SEED_TASK='20270503')
    out=subprocess.run([sys.executable,'-I',os.path.join(H,'analysis_plan6.py')],env=env,capture_output=True,text=True,cwd=t).stdout
ref=open(os.path.join(RC,'results_plan6_confirmatory.txt')).read()
print(out); print('IDENTICAL to results_plan6_confirmatory.txt' if out.strip()==ref.strip() else 'DIFFERENT from results_plan6_confirmatory.txt')
