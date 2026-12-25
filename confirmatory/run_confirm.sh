#!/bin/sh
set -e
python3 -I enum_confirm.py     > log_enum.txt 2>&1
python3 -I restarts_confirm.py > results_restarts.txt 2>&1 &
python3 -I track_all.py        > log_dls.txt 2>&1
wait
python3 -I track2.py           > log_newton.txt 2>&1
python3 -I diag.py             > results_failure_diagnosis.txt 2>&1
echo finished > DONE
