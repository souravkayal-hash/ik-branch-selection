# Analysis plan 7: confirmatory test on a fourth arm, ABB IRB 120-type (hash and commit BEFORE running)

Written 19 Dec 2026. Nothing about the confirmatory data has been seen.

## Disclosure of what has been seen
The arm model was built and checked first (irb120.py, check_numeric_irb120.log): the closed-form IK recovered the generating solution on 2,000 of 2,000 random poses, always returned eight branches, and agreed with a numerical multistart enumeration on 6 of 6 poses. To test the pipeline a 40-pose pilot was run with seed 424242 and analysed once (files pilot_irb120_40poses_seed424242_*). It is exploratory and is not part of the confirmatory data. Its results informed the expected values below: MH - RANDOM_PRINCIPAL +6.1, P2 - RANDOM_PRINCIPAL +7.6, HOME - RANDOM_PRINCIPAL +4.2, P3 - RANDOM_PRINCIPAL +1.4, MH - HOME +1.9, MH - P2 -1.6.

## Arm
ABB IRB 120-type: standard DH with joint offsets, a = [0,270,70,0,0,0] mm, d = [290,0,0,302,0,72] mm, alpha = [-90,0,-90,90,-90,0] deg, theta offsets [0,-90,0,0,0,180] deg (ARTE toolbox, arvc.umh.es; a second published note agrees; the dimensions 290, 270, 70, 302, 72 agree with ABB's product presentation). Limits from ABB's product specification: q1 +-165, q2 +-110, q3 -110..+70, q4 +-160, q5 +-120, q6 +-400 deg. Older IRB 120 documents give q3 down to -90; the current specification is used and this is stated in the paper. The model is a kinematic model only; the DH table is from published models and was not measured on a robot.

## Data (fresh)
150 Latin-hypercube poses over the central 80% of each joint range, seed 20270601. Paths: the eight G19 paths scaled by 0.5. Outcome: unwrapped vector graph, joint step <= 5 deg. Command: `G19_SEED=20270601 python3 -I run_irb120.py`. Same protocol as the PUMA-type arm (run_puma.py), with the arm module replaced.

## Rules
RANDOM_PRINCIPAL (random among vectors with every |q| <= 180 deg; poses with no principal vector are dropped). P2 (largest raw margin). P3 (smallest scaled Jacobian condition number). HOME (nearest the ready pose [0,0,0,0,90,0] deg, tool pointing down, fixed now). MH (vectors with margin >= 0.8 x best margin, then nearest the ready pose).

## Tests
Statistic: mean per-pose difference in completion over the eight paths. Two-sided sign-flip permutation test, 200,000 flips; 95% percentile bootstrap over poses.
Primary: MH - RANDOM_PRINCIPAL > 0 (alpha 0.05; expected about +5).
Secondary (Holm over three): S1 P2 - RANDOM_PRINCIPAL (expected about +6); S2 HOME - RANDOM_PRINCIPAL (expected about +4); S3 P3 - RANDOM_PRINCIPAL (expected about +1, probably not significant).
Non-inferiority (lower 95% bound above -2.0 points): MH - HOME and MH - P2. In the pilot MH - P2 had lower bound -4.7, so a FAIL is a real possibility and will be reported as such.
Descriptive: share of the oracle gain that MH recovers.

## Failure rule and reporting
If the primary interval includes zero, the claim is not confirmed. Every output of analysis_plan7.py is reported, with the number of poses dropped. Code changes after the run are listed. A restart must be disclosed.
Analysis: `python3 -I analysis_plan7.py <run folder>`.
