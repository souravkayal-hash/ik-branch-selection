# Analysis plan 3: confirmatory tests on the PUMA-type arm and on the task cell (hash and commit BEFORE running)

Written 18 Dec 2026. Nothing about the confirmatory data has been seen. The exploratory runs that generated these hypotheses are in arm3_puma/ (seed 20270301, 150 poses) and confirm_run/task_paths_*.txt (seed 20270201, 100 poses).

## Part A: PUMA-type arm
Arm: PUMA 560 model in standard DH with the link values and joint limits of the Corke Robotics Toolbox model (puma.py), closed-form IK checked against numerical multistart (check_numeric.py).
Poses: 150 Latin-hypercube poses over the central 80% of each joint range, seed 20270401 (change SEED in run_puma.py and nothing else). Paths: the eight G19 paths scaled by 0.5. Outcome: unwrapped vector graph, joint step <= 5 deg. Command: `python3 -I run_puma.py`.
Rules: P2 (largest margin, raw), P2n (margin normalised by joint range), P3 (smallest scaled condition number), RANDOM_PRINCIPAL (random among vectors with every joint in +-180 deg; poses with no such vector are dropped), LOOK50.
Primary hypothesis A-P: P2 completes more of the eight paths than RANDOM_PRINCIPAL. Expected from exploratory data: about +4.6 points.
Secondary (Holm over three, two-sided): A-S1 P3 - RANDOM_PRINCIPAL (expected about -5.8); A-S2 P2 - LOOK50 (expected about +1.2, probably not significant); A-S3 P2n - P2 (expected about 0).

## Part B: task cell (UR5e-type)
Arm: UR5e-type as in arm2_ur5e (values recalled from the datasheet, not yet verified; stated in the report). Limits +-360 deg, every in-limit 2pi vector (run_arm2_full.lim_ik).
Poses: 100 tool-down poses in the box x 0.30-0.60 m, y -0.30..0.30 m, z 0.20-0.45 m, yaw uniform +-90 deg, seed 20270402 (change the seed in task_paths.py and nothing else). Paths: descend, transfer_x, transfer_y, arc, yaw_turn as defined in task_paths.py. Outcome: unwrapped vector graph, step <= 5 deg. Command: `python3 -I task_paths.py 360 100`.
Primary hypothesis B-P: P2 completes more of the five paths than RANDOM_PRINCIPAL. Expected: about +2.6 points.
Secondary (Holm over two, two-sided): B-S1 P3 - RANDOM_PRINCIPAL (expected about -16); B-S2 P3 - P2 (expected about -19).
The +-180 setting of the task cell is exploratory only.

## Statistics (both parts)
Statistic: mean per-pose difference. Two-sided sign-flip permutation test, 200,000 flips, alpha = 0.05 for each primary; 95% percentile bootstrap over poses. The two primaries are separate claims, each tested at 0.05. Holm correction within each part's secondaries.
Analysis: `python3 -I analysis_plan3.py puma_graph_results.csv task_paths_360.csv`, unchanged. Dry run on the exploratory data: dryrun_on_exploratory_data.txt.
Failure rule: if a primary interval includes zero, that claim is reported as not confirmed.
Reporting: every output of analysis_plan3.py is reported. Any change to the code after the run is listed. If a session interruption forces a restart, the restart is disclosed; a checkpointing wrapper may be used only if it does not change the computation.
