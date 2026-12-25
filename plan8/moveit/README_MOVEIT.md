# MoveIt 2 cross-validation of the KR16-type model (A9-A, MoveIt part)
Status: prepared by the author's co-working assistant; NOT executed. No ROS 2 or MoveIt was available when this was written.
1. Install ROS 2 (Humble or later) and MoveIt 2. Put ../kr16_type.urdf in a package.
2. Run the MoveIt Setup Assistant on the URDF. Planning group `manipulator`, chain base_link -> tcp, KDL solver. Or copy ../kr16_type.srdf and kinematics.yaml. Keep the URDF joint limits unchanged. Do not tune the model to improve agreement.
3. Start move_group (any demo launch is enough; collisions are not used).
4. `python3 gen_targets.py` (already run; outputs targets_150.csv, paths_q0.csv).
5. `python3 moveit_validate.py zero` and `python3 moveit_validate.py start` (random-free seeds: zero pose, or the original start configuration).
6. Copy the moveit_* files back and run `python3 -I compare_moveit.py`.
Outputs: moveit_fk_results.csv, moveit_ik_results_*.csv, moveit_path_results.csv, moveit_joint_trajectory.csv, moveit_validation_summary.csv, moveit_execution.log, moveit_configuration.yaml. fk_reference.csv holds the original-model FK for 2,000 random configurations.
Report: IK success, FK reconstruction error, joint-limit compliance, Cartesian-path fraction and maximum joint step. Different IK solvers can return different valid branches, so compare reconstruction and feasibility, not joint angles.
Claim limits: this is independent software cross-validation. It is not a physical robot test.
