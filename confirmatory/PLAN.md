# Confirmatory analysis plan (frozen 16 Dec 2026, before any run on the new poses)

Data: 150 new poses, 6-D Latin hypercube over the central 80% of each joint range, scipy qmc LatinHypercube
seed 20261217, optimization random-cd. Pose = forward kinematics of the sampled joint vector. The 30 pilot poses
(seed 20261219 and six retained) are NOT included. The solver, tolerances, and path definitions are those of the pilot
(see track2.py: eight paths: forward, lateral, circular, long_x, long_y, long_z, big_circle, reorient).

Candidates: exact IK branches (exact_ik.py); one candidate per branch = its maximum-margin in-limit joint vector.
Outcome per pose: fraction of the eight paths completed by the chosen candidate (solver 2: Newton continuation,
joint limits checked afterwards).

Policies: P2 = maximum initial joint-limit margin; P3 = minimum scaled-Jacobian condition number
(ties: larger margin); G = the branch that generated the pose; RANDOM = mean over branches (expectation);
ORACLE = best branch.

PRIMARY HYPOTHESIS (one test): P2 completes more of the eight paths than RANDOM.
Statistic: mean over poses of (P2 outcome - RANDOM outcome). Two-sided sign-flip permutation test, 200,000 flips,
seed 20261218, alpha = 0.05. Report the estimate with a 95% percentile bootstrap interval (20,000 resamples of poses).

SECONDARY (Holm correction across the four): P3-RANDOM, G-RANDOM, P2-P3, P2-G (same test).
Also secondary, uncorrected and labelled exploratory: vector-level (all in-limit vectors) P2-RANDOM; the same
primary test using the DLS solver on the three original paths; within-pose Kendall tau (permutation, 2,000
permutations within pose) of margin, condition number and sigma_min against completed paths; failure
causes from the exact check at the failing waypoint; branch recall of 20 sequential restarts
(restart 0 = generating vector, 19 uniform over the central 80% of the joint ranges, numpy default_rng seed 20261221,
not reseeded between poses).

No analysis choice will be changed after seeing the results. Any deviation is reported as a deviation.
Poses with fewer than two branches contribute zero difference and are kept.
