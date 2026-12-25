# Analysis plan 6: confirmatory test of the hybrid start rule MARGIN-THEN-HOME (hash and commit BEFORE running)

Written 19 Dec 2026. The rule and its threshold were fixed on the exploratory data below. Nothing about the new data has been seen.
Origin of the hypothesis: hybrid.py and results_hybrid.txt (offline, on the PLAN2 and PLAN3 graph data and the KR16 data). The threshold 0.8 was chosen before the plan; the grid 0.5 to 0.9 gave similar results and is not used further.

## Rule
MH: among the in-limit vectors of a pose, keep those whose joint-limit margin (raw, largest-minimum margin as in P2) is at least 0.8 times the best margin. Among them take the vector nearest the ready pose in joint space (Euclidean, radians). Ready poses: UR5e-type [0,-90,0,-90,0,0] deg, PUMA-type [0,90,-90,0,0,0] deg. They are unchanged from PLAN4.
Comparators: P2 (largest margin), HOME (nearest the ready pose), RANDOM_PRINCIPAL (random among vectors with every |q| <= 180 deg; poses with no principal vector are dropped).

## Data (all fresh)
- PUMA-type arm: 150 Latin-hypercube poses over the central 80% of each joint range, seed 20270501. Command: `G19_SEED=20270501 python3 -I run_puma.py`.
- UR5e-type arm: 150 Latin-hypercube poses (+-144 deg), seed 20270502, at limits +-360 deg and +-180 deg. Commands: `G19_SEED=20270502 python3 -I run_arm2_full.py 360` and `G19_SEED=20270502 python3 -I run_arm2.py 180`.
- Task cell (UR5e-type, +-360 deg): 100 tool-down poses, seed 20270503. Command: `G19_SEED=20270503 python3 -I task_paths.py 360 100`.
Paths, graph (unwrapped vector graph, step 5 deg) and outcome are exactly those of PLAN2 and PLAN3. Only the seeds change (through G19_SEED); no other code changes.

## Tests
Statistic: mean per-pose difference in completion over the paths. Two-sided sign-flip permutation test, 200,000 flips, 95% percentile bootstrap over poses.
Primary hypotheses (separate claims, each tested at alpha 0.05):
- P-A, task cell: MH completes more than P2. Expected about +3 points.
- P-B, UR5e +-360 deg: MH completes more than P2. Expected about +2 points.
Secondary (Holm over three, two-sided):
- S1 PUMA: MH - RANDOM_PRINCIPAL (expected about +3).
- S2 UR5e +-180 deg: MH - RANDOM_PRINCIPAL (expected about +7).
- S3 task cell: MH - RANDOM_PRINCIPAL (expected about +7).
Non-inferiority, margin 2.0 points (pass if the lower 95% bound is above -2.0): MH - HOME in all four settings; MH - P2 on PUMA and on UR5e +-180 deg. On the exploratory data MH - HOME at UR5e +-180 deg had lower bound -3.0, so a FAIL there is a real possibility and will be reported as such.
No claim is made that MH beats HOME. The claim is that MH is never clearly worse than either parent rule and avoids the failure of P2 where limits are wide.

## Failure rule and reporting
If a primary interval includes zero, that claim is not confirmed. Every output of analysis_plan6.py is reported. Any code change after the run is listed. A session restart must be disclosed; a checkpointing wrapper may be used only if it does not change the computation.
Analysis command (after the runs, with P6_PUMA_DIR, P6_UR_DIR, P6_TASK_DIR pointing to the run folders and P6_SEED_UR=20270502, P6_SEED_TASK=20270503): `python3 -I analysis_plan6.py`. Dry run on the old data: dryrun_on_plan3_and_plan2_data.txt.
