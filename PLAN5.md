# Plan 5: sensitivity of the rule ranking (written 19 Dec 2026, before the runs). EXPLORATORY.
Factors (one at a time around the base case, same poses within an arm):
* Path scale SC in {0.25, 0.5 (base), 1.0} applied to the eight generic paths.
* Graph step delta in {2.5, 5 (base), 10} degrees.
* Pose distribution: joint-space Latin hypercube (base) versus a task-space box (UR5e +-180 only): tool pointing down, x 0.30-0.60 m, y -0.30..0.30 m, z 0.20-0.45 m, yaw uniform +-90 deg, 100 poses, seed 20270601.
Arms: PUMA-type (poses seed 20270401, N=150) and UR5e-type at +-180 deg (poses seed 20270105, N=150).
Rules: RANDOM_PRINCIPAL, HOME, CURRENT, P2, P3, ORACLE as in PLAN4 (same homes, same CURRENT draws).
Question: does the ranking HOME ~ P2 > CURRENT > RANDOM_PRINCIPAL, with P3 unreliable, hold across these factors?
Expectation: the ordering holds. Gains grow with path scale and shrink with delta. P3 stays below P2 on PUMA. Anything else is reported as a failure of the expectation.
