# G19 exact-branch study: pilot and confirmatory results (16 Dec 2026)

- `pilot/` : 30 poses, exploratory. `./run_all.sh` regenerates everything (about 7 minutes). See pilot/RESULTS.md.
- `confirmatory/` : 150 fresh poses (seed 20261217). `PLAN.md` was frozen and hashed (SHA-256 24c9e9c0...b542cb) before the run;
  `PLAN.sha256` verifies it. `run_confirm.sh` regenerates the data (about 30 minutes) and `python3 -I analysis_confirm.py` the tests.
- `figures/` : `make_figs.py` regenerates Figures 1-4 of the manuscript (300 dpi PNG) from the confirmatory CSVs.
- Needs python3 with numpy, scipy, pandas (run with Python 3.13, NumPy 2.5.3, SciPy 1.18.1).

## Confirmatory headline (results_confirm.txt)
- 150 poses, 684 true branches (30 poses with 2, 73 with 4, 22 with 6, 25 with 8), 2,570 in-limit vectors.
- 20 restarts find 482 of 684 branches (70.5%); 332 of 534 (62.2%) excluding the generating branch; 779 classes, 297 duplicates (38.1%); 88 of 150 poses miss at least one branch.
- Primary (P2 vs RANDOM, 8 paths, Newton solver, branch level): +5.1 points (+0.409 of 8 paths per pose), 95% bootstrap interval +3.3 to +7.0, sign-flip p < 0.0001; 57 wins, 11 losses, 82 ties.
  Rates: ORACLE 86.1%, P2 83.7%, P3 81.0%, G 80.4%, RANDOM 78.5%.
- Secondary (Holm): P2-G +0.26 paths (p 0.015); P2-P3 +0.21 (0.066); P3-RANDOM +0.20 (0.053); G-RANDOM +0.15 (0.085).
- Within-pose Kendall tau: margin +0.457, condition number -0.239, sigma_min +0.209.
- Failure audit (478 DLS branch-level failures on 3 paths): 162 unreachable (33.9%), 134 solver artefact (28.0%), 113 branch lost (23.6%), 69 exits limits (14.4%).
- Newton completes 226 of 7,710 vector-level tests that DLS fails; DLS never completes one that Newton fails.
- 163 of 1,200 pose-path pairs are infeasible for every branch.

## Deviations from PLAN.md
One cosmetic fix to a column name in the last print line of analysis_confirm.py (it printed the infeasible-pair count). No analysis choice changed.
Note: the permutation test returns (count+1)/(N+1); "p = 0.0000" in results_confirm.txt means p < 0.0001.

## Added after audit (17 Dec 2026)
- `confirmatory/solver_comparison.py` regenerates the solver-comparison numbers quoted in Section 5.2 (226 of 7,710; 5,487 of 20,560; per-path rates).
- `confirmatory/tie_sensitivity.py`: in 620 of 684 branches several in-limit vectors tie for the largest margin; 94 of those have tied vectors with different outcomes.
  P2 minus RANDOM is +4.6 to +5.5 points under the different tie rules and +5.06 (95% CI +3.31 to +6.90) in expectation, against +5.12 reported.

## Closed-form enumerator and solver-free path-aware reference (17 Dec 2026)
- `confirmatory/fast_ik.py`: closed-form enumeration (q1 from the azimuth, q3 by the law of cosines, q2 from the planar angle, wrist by ZYZ).
  `python3 -I fast_ik.py` compares it with the numerical enumeration: 150/150 poses identical (684 branches, 2,570 vectors); 1.5 ms per pose against about 2.6 s.
- `confirmatory/graph_search.py` + `analysis_graph.py` (output `results_graph.txt`): layered graph over all in-limit vectors at every waypoint,
  edge if the largest joint step is at most 5 or 10 degrees. A start vector is graph-feasible if a chain reaches the last waypoint. This outcome has no solver in it.
  Lookahead-k asks the same for the first k waypoints. Exploratory; not in PLAN.md.

## Second arm: UR5e-type (17 Dec 2026, exploratory)
- `arm2_ur5e/ur5e.py`: closed-form IK, standard DH from the public datasheet (values to be re-checked against the source before submission). Generating solution recovered in 3,000/3,000 random poses; at most 8 solutions; agrees with a numerical multistart enumeration on 6 poses (`check_numeric.py`).
- `run_arm2.py`, `analysis_arm2.py`, output `results_arm2.txt`. 150 poses (seed 20261230), eight G19 paths scaled by 0.5, solver-free graph outcome.
- Result: margin (P2) is not helpful (-1.8 points against RANDOM, 95% CI -3.6 to -0.2) because the +-360 deg limits never bind; condition number (P3) is (+3.3, CI +2.0 to +4.8; 58% of the pose-level oracle gain). On the KR16-type arm with tight limits the order is reversed (P2 +7.4, P3 +3.9).
- `PLAN2.md` and `PLAN2.sha256`: draft plan for a confirmatory run on fresh poses. Publish the hash (for example in a public GitHub commit) before that run.

## Limit tests (17 Dec 2026, exploratory)
- `confirmatory/limit_sweep.py <s>` + `analysis_sweep.py` (output `results_sweep.txt`): KR16-type, same poses and paths, joint ranges shrunk about each centre (s = 0.7, 0.85).
  P2 minus RANDOM: +5.80 (s 0.7, 104 poses), +7.25 (0.85), +7.36 (1.0). Margin helps at every scale; no gradient.
- `arm2_ur5e/run_arm2.py [LIM]` with LIM = 180 or 150; outputs `ur5e_graph_results_lim*.csv` and `results_arm2_limits.txt`. Same arm, same poses, only the limits change.
  P2 minus RANDOM: -1.84 (360), +5.76 (180), +5.23 (150). P3 minus RANDOM: +3.33, +2.84, +2.23. Margin turns from harmful to useful as limits bind.
- Manuscript v2 (Docs) is built on these numbers. UR5e confirmatory run (PLAN2, seed 20270105) not yet run.

## CORRECTION to the UR5e results above (17 Dec 2026)
The +-360 deg row in `results_arm2.txt` used a graph that wrapped joint angles (nodes = branches). The +-180 deg and +-150 deg rows used unwrapped vectors with identical vectors/margins to the +-360 run, so the "margin is harmful at +-360, useful at +-180" reversal came from the graph definition, not the limits. WRONG: the earlier statement that margin loses to RANDOM on this arm.
- `arm2_ur5e/run_arm2_full.py 360`: every in-limit 2pi representation of every branch (up to 64 per branch, ~445 vectors per pose), unwrapped differences. Output `ur5e_graph_results_full360.csv` (60 MB), analysis `results_arm2_full360.txt`. About 55 min on 2 cores.
- `arm2_ur5e/compare_limits.py` -> `results_limits_clean.txt`: paired comparison, all unwrapped, delta 5 deg.
  P2-RANDOM: +2.53 (360), +5.76 (180), +5.23 (150). P3-RANDOM: +3.45, +2.84, +2.23. Margin gain rises with tighter limits (paired change +3.22 [+2.15,+4.31] from 360 to 180); condition-number gain does not change reliably. No sign reversal.
- Superseded files: `results_arm2.txt` (+-360 section) and `ur5e_graph_results.csv`; keep only as the record of the error.
- G at vector level averages over all 2pi twins of the generating branch; not interpreted.
- PLAN2.md was written for the wrapped graph. Before the confirmatory run, amend it (new hash, publish first): outcome = unwrapped vector graph, limits +-360/+-180, hypotheses P2-RANDOM > 0 at both and a larger gain at +-180 than at +-360.
- `arm2_ur5e/analysis_plan2.py` + new `PLAN2.md` (hash in `PLAN2.sha256`): pre-specified confirmatory analysis for the unwrapped design. Dry run on the exploratory data: `results_plan2_dryrun_on_exploratory_data.txt`. The old draft is kept as `PLAN2_superseded_wrapped_graph.md` (never published).

## Confirmatory UR5e run (18 Dec 2026, seed 20270105)
Plan PLAN2.md (SHA-256 40db41b2...aace3) committed to https://github.com/souravkayal-hash/ik-branch-selection, commit 028aa2fe02c7e674a8c48b5ca32d3c6331f39d3f, before the run. Files in `arm2_ur5e/confirmatory_run_seed20270105/`.
Two earlier launches were stopped by the session before writing results; the run was completed through `resumable_driver.py` (batching and checkpoints only; same `work` function and seed). Analysis `analysis_plan2.py` ran once: `results_plan2_confirmatory.txt`.
PRIMARY change in P2-RANDOM 360->180: +2.75 [+1.52,+3.98], p<0.0001 (confirmed). S1 P2-RANDOM at 360: +3.69 [+1.83,+5.47], Holm p=0.0003. S2 P3-RANDOM at 360: +2.61 [+0.27,+4.90], Holm p=0.058 (not confirmed). S3 P3-P2: -1.08 [-4.42,+2.33], Holm p=0.57.

## Stronger baseline and extra rules (18 Dec 2026, exploratory, not in any plan)
- `arm2_ur5e/confirmatory_run_seed20270105/new_rules.py` (results_new_rules_360/180.txt): RANDOM_PRINCIPAL (random among vectors with all |q|<=180), P4 = max Yoshikawa manipulability, P5 = min ||q||2. At +-360 no rule beats RANDOM_PRINCIPAL (P2 -0.74 [-2.44,+0.91]); the earlier gains over RANDOM come from avoiding 2pi twins. At +-180 rules gain +5.6 to +6.4 over random.
- `confirmatory/principal_baseline.py` (results_principal_baseline.txt): KR16 graph, vector level. RANDOM 73.7, RANDOM_PRINCIPAL 77.2, P2 81.4 (first-occurrence tie-break; +7.69 vs the +7.36 reported with sort-order ties), P5 79.6, ORACLE 83.8. P2 - RANDOM_PRINCIPAL +4.21 [+2.38,+6.14].

## Cost and task-shaped paths (18 Dec 2026, exploratory)
- Timing: `confirmatory/timing_cost.py` (KR16: one-shot 2.4 ms, path-aware 178 ms per pose-path), `arm2_ur5e/confirmatory_run_seed20270105/timing_ur.py` (UR5e +-180: 1.3 ms vs 111 ms; +-360 all twins: 2.0 ms vs 897 ms). Python, one core of a shared machine.
- Task cell: `task_paths.py` (seed 20270201, 100 tool-down poses, 5 paths). +-180: RANDOM 65.0, P2 89.6, P3 58.8, ORACLE 95.8. +-360: RANDOM 76.6, RANDOM_PRINCIPAL 88.4, P2 91.0, P3 72.0, ORACLE 96.4. Condition number is harmful on this task; not investigated.

## Third arm: PUMA-type (18 Dec 2026, exploratory, parameters recalled and UNVERIFIED)
`arm3_puma/`: `puma.py` (closed-form IK; generating solution 2000/2000, always 8 solutions), `check_numeric.py/.log` (6 poses, 8/8), `run_puma.py` (seed 20270301, 150 poses), `analysis_puma.py` -> `results_puma.txt`.
RANDOM 70.1, RANDOM_PRINCIPAL 72.5, P2 78.4, P2 normalised 78.7, P3 70.3, ORACLE 82.1. P2-RANDOM +8.29 [+6.46,+10.20]; P2-RANDOM_PRINCIPAL +5.66 [+4.02,+7.35]; P3-RANDOM +0.21 [-2.11,+2.43].

## PUMA arm CORRECTED (18 Dec 2026)
The first PUMA run (`arm3_puma/superseded_craig_model/`) used joint limits recalled from memory and mapped into the wrong joint convention; it is superseded. `puma.py` now uses the standard-DH link values and joint limits of the Corke Robotics Toolbox PUMA 560 model (checked online). Re-validated (2000/2000; numeric 8/8 on 6 poses). Corrected results (`arm3_puma/results_puma.txt`): RANDOM 72.6, RANDOM_PRINCIPAL 74.5, P2 79.9, P3 69.7, ORACLE 81.9; P2-RANDOM +7.32 [+5.67,+8.98]; P2-RANDOM_PRINCIPAL +4.62 [+2.82,+6.41]; P3-RANDOM -2.93 [-5.64,-0.36].
## PLAN3
`plan3/PLAN3.md` (SHA-256 2d30f4fa...167f), `analysis_plan3.py`, run scripts with exploratory seeds (change seeds as the plan says), dry run `dryrun_on_exploratory_data.txt`. Commit the plan and hash to the public repository before running.

## PLAN3 confirmatory run (18 Dec 2026)
`plan3/confirmatory_run_seeds20270401_20270402/`. Part A PUMA (seed 20270401): P2-RANDOM_PRINCIPAL +3.39 [+1.99,+4.76] confirmed; P3-RP -2.52 (Holm p 0.039); P2-LOOK50 +1.65 (Holm p 0.033); P2n-P2 +0.75 (Holm p 0.080). Part B task cell +-360 (seed 20270402): P2-RP +4.40 [+2.60,+6.10] confirmed; P3-RP -19.40; P3-P2 -23.80. Analysis ran once on the finished data. The commit link for PLAN3 was not supplied; the file and hash were verified on the repository before the run.
PLAN3 commit hash f2c0aa7e989ec80dda1e8676ad5aafe320a3fdd7, verified 12:59 PM 18 Dec 2026 (author-read, presumed IST); runs started ~13:00 IST.

## PLAN4 and PLAN5 (exploratory; hashed locally, not committed publicly first)
- Folder: plan4_practical_and_sensitivity/
- PLAN4 SHA-256 0b986340...; PLAN5 SHA-256 53b8cf5b... (see .sha256 files).
- results_baselines.txt: HOME and CURRENT rules (gain over RANDOM_PRINCIPAL; P2-HOME).
- results_sensitivity.txt and sens_*.csv: path scale, graph step, pose distribution.
- Ready poses are the author's choice. Outcome is the graph reference, not an executed path.
- Note: baselines_practical.py breaks ties differently from Section 4.7 (KR16 P2 +4.29 vs +4.21).

## Mechanism check (exploratory, not in any plan)
- plan4_practical_and_sensitivity/mechanism.py, results_mechanism.txt
- Within a pose, rank correlation of margin with path completion 0.44-0.62 across settings; condition number (sign reversed) 0.02-0.25 (-0.28 in the task cell).
- Condition-number starts have 19-65% of the best available margin; HOME starts 78-96%.
- Association in the same graph data, not a causal test.
## Figures added: figures/fig_graph_schematic.png, figures/fig_main_gains.png (script make_fig_schematic_and_gains.py)

## Hybrid rule MARGIN-THEN-HOME (exploratory, offline on saved graph data; hybrid.py, results_hybrid.txt)
Keep vectors with margin >= tau x best margin, take the one nearest the ready pose. tau grid 0.5-0.9, no tuning claimed.
Gain over RANDOM_PRINCIPAL (tau 0.8): KR16 +4.54, PUMA +3.32, UR5e180 +6.77, UR5e360 +1.59 (CI includes 0), task +7.40. Versus HOME all intervals include 0 (UR5e360 +0.17, task +0.60 [0.0,1.4]). Versus P2: +2.33 [0.75,4.25] at UR5e360 and +3.00 [1.60,4.40] in the task cell; no setting where it is significantly worse than P2 or HOME.
Not confirmatory. Needs fresh poses under a new plan.

## PLAN6 and PLAN7 confirmatory results (plan6/results_confirmatory/)
PLAN6 primary: task cell MH-P2 +4.60 [3.00,6.40] p<0.0001 confirmed; UR5e +-360 MH-P2 +1.67 [0.17,3.33] p=0.0544 NOT confirmed. Secondary all confirmed (Holm). All non-inferiority checks pass. PUMA analysed 147 of 150 poses.
PLAN7 (IRB 120-type, seed 20270601): MH-RANDOM_PRINCIPAL +7.28 [5.58,9.02] confirmed; P2 +6.87; HOME +4.28; P3 -1.97 [-4.61,0.63] (not better than baseline); MH vs HOME +3.00 [1.58,4.67]; MH vs P2 +0.42 [-0.25,1.08]; MH recovers 77% of oracle gain.
Runs started after commit c7b3408 (23:08 IST, 19 Dec 2026). UR5e runs used resumable_driver.py (checkpointing only).

## Figure 4 (fresh-data gains): plan6/make_fig4.py, fig4_data.py, fig4_data.json

## Velocity-limited graph, IRB 120-type (exploratory, plan6/sens_vel_irb120.py, results_velocity_sensitivity.txt)
Per-joint step limit = ABB axis speed x T/100, T = 1, 2, 4 s, PLAN7 poses. MH-RANDOM_PRINCIPAL +6.62, +7.46, +7.58; P2 +6.29/+7.04/+6.83; HOME +3.87/+4.37/+4.16; P3 -2.13/-2.29/-2.59 (CI include 0); non-inferiority passes at all T; MH recovers 77-78% of oracle gain.

## Executor check, IRB 120-type (exploratory, plan6/exec_irb120.py, results_executor_outcome.txt)
Seeded DLS IK per waypoint, convergence 0.1 mm / 1e-3 rad, limits, jump <= 10 deg. Agreement with graph 99.07% of 10,512 pairs. MH-RANDOM_PRINCIPAL +7.98 [6.20,9.79]; P2 +7.07; HOME +4.57; P3 -2.02 [-4.79,0.72]; non-inferiority pass; MH recovers 79% of oracle gain. Not MoveIt.

## Executor check on PUMA, UR5e (+-180, +-360) and task cell (exploratory, plan6/exec_arms.py, results_executor_plan6_arms.txt)
Agreement with graph: PUMA 99.61%, UR180 99.77%, UR360 99.63%, task 100%. Hybrid over RANDOM_PRINCIPAL: PUMA +4.02, UR180 +5.99, task +8.10. P-B (UR360 MH-P2) +1.83 [0.33,3.50] p=0.0297 on executor outcome (graph p=0.0544; plan names graph so remains unconfirmed). All non-inferiority pass. KR16 not run. UR360 executor CSV (530k rows) not included; rerun exec_arms.py ur360 (about 3.5 min).

## KR16-type executor check (exploratory, 20 Dec 2026)
exec_kr16.py runs the seeded damped-least-squares executor (0.1 mm / 1e-3 rad, joint limits, 10 deg jump) on the 150 PLAN2 KR16-type poses, 8 paths, modified-DH model. Agreement with graph (d=5): 98.8% of 20,560 pairs.
Executor outcome (kr16_exec_analysis.py, results_executor_kr16.txt): MH-RP +4.38 [+2.49,+6.40]; P2-RP +3.97; HOME-RP +3.72; P3-RP +0.88 [-1.36,+3.25]; MH-HOME +0.67 [-1.42,+2.75]; MH-P2 +0.42 [-0.17,+1.25]; MH recovers 64% of the oracle gain (graph: +4.54, 69%). Not pre-registered.

## Graph vs executor agreement and kappa (exploratory, 20 Dec 2026)
plan6/agreement_kappa.py, results in plan6/results_agreement_kappa.txt. At matched step (10 deg): KR16 99.30% (kappa 0.983), UR5e 180 99.87% (0.996), UR5e 360 99.86% (0.995); executor never succeeded where graph failed. IRB 120 at 5 deg both: 99.51% (0.990), 52 executor-only pairs. PUMA and task not run at matched step.

## Stage-1 style KR16 task paths (exploratory, 20 Dec 2026)
plan6/kr16_stage1_paths.py, results in plan6/results_kr16_stage1_paths.txt. Geometry from the written Stage-1 description (forward 80/0/40 mm, lateral 0/70/25 mm, circle r=40 mm centre (-40,0)); cubic and quintic scaling; graph d=5. Stage-1 records re-evaluated with a4=0 reproduce the start pose and forward path; lateral ends at Y=-85 mm and the circle is not exactly circular, so those two geometries are unverified. Stage-1 used a4=0, G19 uses -35 mm.
Results on 150 PLAN2 poses: MH-RP +3.60 [+1.43,+5.84]; P2-RP +3.60; HOME-RP +3.27; P3-RP +1.82 [-0.77,+4.45]; MH-HOME +0.33; MH-P2 0.00; 58% of oracle gain.

## A9-A independent kinematic cross-validation (plan8/, 2026-12-21)
KR16-type model rewritten as URDF (kr16_type.urdf, kr16_type.srdf) and evaluated with Pinocchio; script a9_validation.py, output results_a9_validation.txt.
FK on 2,000 random in-limit configurations: max 1.1e-11 mm, 1.9e-14 rad. Six task-style path variants from all 10 start vectors: success counts identical (10/10, 10/10, 5/10), max joint difference 3e-7 deg.
Not MoveIt, not a physical test; same nominal DH and same DLS algorithm in both tracks.
MoveIt 2 part (plan8/moveit/): inputs (targets_150.csv, paths_q0.csv), moveit_validate.py, compare_moveit.py, kinematics.yaml, README_MOVEIT.md. Prepared, NOT executed.

## A9-C DH-parameter perturbation (plan8/dh_perturbation.py, results_dh_perturbation.txt, 2026-12-21) - exploratory
Eight modified KR16-type models (a4=0; a3, d4 +-3%; two random +-2% draws). MH - RANDOM_PRINCIPAL +2.5 to +3.9 points (nominal +3.60), all intervals exclude zero (lowest lower bound +0.41); 48-61% of oracle gain recovered; MH never separated from margin or HOME. Section 4.12 and Table 15 of the manuscript.

## A9-B KDL IK cross-check (plan8/kdl_validation.py, results_kdl_validation.txt, 2026-12-21) - exploratory
Orocos KDL built from source (orocos_kinematics_dynamics master + PyKDL; Eigen from the eigenteam/eigen-git-mirror development head 3.3.90, not 3.4.0, because that tag is not in the mirror). NOT MoveIt.
FK vs original: 9e-13 mm, 3.7e-8 rad. NR_JL IK on 150 poses: seed at solution 150/150, zero seed 81/150, 3 random seeds 114/150; all solutions in limits, reconstruction < 1e-3 mm.
Paths from 10 start vectors: forward 10/10, lateral 10/10, circular 5/10 (cubic and quintic), equal to graph and first tracker.
