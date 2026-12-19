# Analysis plan 4: practical baselines (written 19 Dec 2026, before the analysis was run)

Status: EXPLORATORY. It reuses data that already exist (KR16 pilot/confirmatory poses, UR5e confirmatory poses seed 20270105 at +-360 and +-180, PUMA poses seeds 20270301 and 20270401, task cell seed 20270402). No new graph runs. Only the start-vector rule changes.

Two practical rules are added.
* HOME: the start vector with the smallest Euclidean distance to a fixed home configuration (degrees):
  KR16 [0,-90,90,0,0,0]; UR5e [0,-90,0,-90,0,0]; PUMA [0,90,-90,0,0,0]. The homes are my choice and are fixed here.
* CURRENT: the start vector nearest (Euclidean) to the current joint state of the robot. The current state is drawn uniformly from the central 80% of each joint range, capped to +-180 deg, independently of the pose. The score is the mean over 500 draws per pose (seed 1).

Comparison set (per arm and setting): RANDOM, RANDOM_PRINCIPAL, HOME, CURRENT, P2 (margin, first-occurrence ties), P3 (condition number), ORACLE_pose.
Unit: pose. Paired differences, bootstrap 95% intervals over poses (20,000), no p-values, no multiplicity correction (exploratory).
Expectation (stated before running): HOME and CURRENT are no better than RANDOM_PRINCIPAL by more than about 2 points and are below P2 where limits bind. If CURRENT matches P2 the practical case for a margin rule weakens and the paper must say so.
