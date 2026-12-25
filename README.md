# One-shot IK branch selection for Cartesian paths: code, data and validation package

> **Pre-registration.** The analysis plans (PLAN2 to PLAN7) were committed before the runs in an earlier repository, https://github.com/souravkayal-hash/ik-branch-selection, at commits 028aa2fe, f2c0aa7e, 6f2ceac7 and c7b34082 (the first eight characters of each hash). That repository is kept unchanged. This repository is the complete code and data archive.


Companion archive for the manuscript on IK branch selection for four nominal six-axis arm models
(KR16-type, PUMA-type, UR5e-type, IRB120-type) and one task cell.

**Scope.** Everything here is simulation. The arm models are nominal (DH/URDF-derived).
No physical robot, no ROS 2 run and no MoveIt run was used. The MoveIt scripts in `plan8/moveit/`
were written but **not executed**.

## Layout
- `RESULTS.md` index of results.
- `pilot/`, `confirmatory/`, `plan3/`, `arm2_ur5e/`, `arm3_puma/`: exact IK enumerators, graph reference, pre-registered plans (PLANn.md with .sha256) and stored outputs.
- `plan4_practical_and_sensitivity/`, `plan6/`: baselines, executor checks, agreement/kappa, fourth arm, Stage 1 task-style paths.
- `plan8/`: independent checks (Pinocchio FK, KDL IK, DH perturbation, P3 scaling audit, claim recomputation, MoveIt package).
- `release_docs/`: file inventory with SHA-256, test report, issue register, release notes.

## Requirements
See `requirements.txt`. Tested on Python 3.13.18, Ubuntu 24.04, g++ 13.3.0, cmake 3.28.3.
KDL (plan8/kdl_validation.py only): build Orocos KDL from source with Eigen on the include path,
then `export KDL_LIB_DIR=<install>/lib` (default `/tmp/kdlinst/lib`).
The Eigen used was a development snapshot (macros 3.3.90, mirror commit 36b9596), **not** 3.4.0.

## How to run (always from any directory; scripts resolve paths from their own location)
Use `python3 -I`.
- Confirmatory analysis: `confirmatory/analysis_confirm.py`, `principal_baseline.py`, `restarts_confirm.py`, `tie_sensitivity.py`.
- Plan 4 baselines: `plan4_practical_and_sensitivity/baselines_practical.py <kr16|puma|ur180|ur360|task>`.
- Plan 6 confirmatory: `plan6/reproduce_plan6_confirmatory.py` (links run_* files, seeds 20270502/20270503, runs analysis_plan6.py).
- Agreement/kappa: `plan6/agreement_kappa.py`.
- Independent checks: `plan8/a9_validation.py`, `dh_perturbation.py` (slow), `kdl_validation.py`, `p3_scaling_audit.py`, `verify_remaining_claims.py`.
- Stage 1 paths: `plan6/kr16_stage1_paths.py` (env `G19_LATERAL_DY`, `G19_A4`; a4=0 needs `plan8/dh_perturbation.py`).

## Known limits
- Stage 1 task-style records were generated with a4 = 0 and a lateral path ending near -85 mm in Y; the written spec says +70 mm and the model a4 = -35. The original Stage 1 source is not in this archive. See manuscript S8.
- `arm2_ur5e/confirmatory_run_seed20270105/chain.sh` hardcodes an old path; it is a historical run log.
- Importing `rehab_reaching_study.py` creates an empty `rehab_reaching_results` folder; delete it.
- Large CSVs (about 60 MB each) are included.

## Licence
Code: MIT (see `LICENSE`). A separate licence for data and results has not been chosen; none is stated here.
