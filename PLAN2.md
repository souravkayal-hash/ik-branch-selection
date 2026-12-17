# Analysis plan for the confirmatory run on the UR5e-type arm (hash and publish BEFORE running)

Version 2, 17 Dec 2026. This replaces an earlier draft (kept as PLAN2_superseded_wrapped_graph.md, never published) that assumed a graph with wrapped joint angles. That graph produced a false sign reversal of the margin effect (see RESULTS.md, CORRECTION). Nothing about the confirmatory data has been seen.

Arm: UR5e-type, standard DH from the public datasheet (values to be checked against the manufacturer's source before the run), closed-form IK (ur5e.py, checked against numerical multistart enumeration).
Poses: 150 Latin-hypercube poses over +-144 deg per joint, seed 20270105. Change SEED in run_arm2.py and run_arm2_full.py and nothing else. Run in a fresh copy of the folder.
Paths: the eight G19 paths scaled by 0.5.
Outcome: solver-free layered-graph feasibility over UNWRAPPED vectors, joint step <= 5 deg (10 deg only as sensitivity).
Settings: (A) +-360 deg, every in-limit 2pi representation of every branch: `python3 -I run_arm2_full.py 360`.  (B) +-180 deg: `python3 -I run_arm2.py 180`.
Rules: P2 (largest margin), P3 (smallest scaled condition number), RANDOM (expectation over vectors), ORACLE (pose level). G is not analysed (at vector level it averages over 2pi twins).
Analysis: `python3 -I analysis_plan2.py ur5e_graph_results_full360.csv ur5e_graph_results_lim180.csv`, unchanged. Per-pose statistic = mean completion over the eight paths.

Primary hypothesis: the margin gain over RANDOM is larger at +-180 than at +-360, that is, mean over poses of [(P2-RANDOM at 180) - (P2-RANDOM at 360)] > 0. Two-sided sign-flip permutation test (200,000 flips, alpha = 0.05); 95% percentile bootstrap over poses.
Secondary (Holm over three, two-sided): S1 P2 - RANDOM at +-360; S2 P3 - RANDOM at +-360; S3 P3 - P2 at +-360.
Expected, stated in advance from the exploratory data: primary about +3 points; S1 about +2.5; S2 about +3.5; S3 near 0.
Exploratory only: +-150 deg setting, lookahead rules, 10 deg threshold, per-path results, branch-count strata.
Failure rule: if the primary interval includes zero, the claim that the margin benefit grows with tighter limits is reported as not confirmed.
Reporting: every output of analysis_plan2.py is reported; any change to the code after the run is listed.
