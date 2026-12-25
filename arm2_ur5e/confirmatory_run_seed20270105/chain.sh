#!/bin/sh
cd /home/claude/zipwork/confirm_run
[ -f ur5e_graph_results_full360.csv ] || python3 -I resumable_driver.py run_arm2_full 360 >> log_full360.txt 2>&1
[ -f ur5e_graph_results_lim180.csv ] || python3 -I resumable_driver.py run_arm2 180 >> log_180.txt 2>&1
python3 -I analysis_plan2.py ur5e_graph_results_full360.csv ur5e_graph_results_lim180.csv > results_plan2_confirmatory.txt 2>&1
