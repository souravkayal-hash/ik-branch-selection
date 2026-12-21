"""MoveIt 2 side of A9-A (NOT run by the author; no ROS/MoveIt available in the authoring environment).
Needs a running move_group for the kr16_type robot (see README_MOVEIT.md). Uses /compute_ik (KDL) and /compute_cartesian_path.
Writes moveit_ik_results.csv and moveit_path_results.csv. Usage: python3 moveit_validate.py [seed_mode]  (seed_mode: zero | start)"""
import sys,csv,math
import numpy as np, pandas as pd, rclpy
from rclpy.node import Node
from moveit_msgs.srv import GetPositionIK, GetCartesianPath, GetPositionFK
import logging,datetime,platform,os,subprocess
from moveit_msgs.msg import RobotState, MoveItErrorCodes
from geometry_msgs.msg import Pose, PoseStamped
from sensor_msgs.msg import JointState
J=[f'joint_{i}' for i in range(1,7)]
def pose(r):
    p=Pose(); p.position.x,p.position.y,p.position.z=float(r.x),float(r.y),float(r.z); p.orientation.x,p.orientation.y,p.orientation.z,p.orientation.w=float(r.qx),float(r.qy),float(r.qz),float(r.qw); return p
def state(q): s=RobotState(); s.joint_state=JointState(name=J,position=[float(v) for v in q]); return s
def main():
    mode=sys.argv[1] if len(sys.argv)>1 else 'zero'
    logging.basicConfig(filename='moveit_execution.log',level=logging.INFO,format='%(asctime)s %(message)s'); L=logging.info
    L(f'start mode={mode} python={platform.python_version()} ROS_DISTRO={os.environ.get("ROS_DISTRO")}')
    try: L('ros2 pkg: '+subprocess.run(['ros2','pkg','list'],capture_output=True,text=True,timeout=60).stdout.count('moveit').__str__()+' moveit packages')
    except Exception as e: L(f'pkg list failed {e}')
    rclpy.init(); n=Node('a9_validate'); ik=n.create_client(GetPositionIK,'/compute_ik'); cp=n.create_client(GetCartesianPath,'/compute_cartesian_path')
    fk=n.create_client(GetPositionFK,'/compute_fk'); ik.wait_for_service(); cp.wait_for_service(); fk.wait_for_service()
    # FK test: 2000 random in-limit configurations (seed 20261221) against the original model values in fk_reference.csv
    ref=pd.read_csv('fk_reference.csv'); frows=[]
    for _,r in ref.iterrows():
        rq=GetPositionFK.Request(); rq.header.frame_id='base_link'; rq.fk_link_names=['tcp']; rq.robot_state=state([r[f'q{j}'] for j in range(1,7)])
        f=fk.call_async(rq); rclpy.spin_until_future_complete(n,f); res=f.result(); p=res.pose_stamped[0].pose if res.pose_stamped else None
        frows.append([int(r.idx)]+([p.position.x,p.position.y,p.position.z,p.orientation.x,p.orientation.y,p.orientation.z,p.orientation.w] if p else [math.nan]*7))
    pd.DataFrame(frows,columns=['idx','x','y','z','qx','qy','qz','qw']).to_csv('moveit_fk_results.csv',index=False); L(f'FK done {len(frows)}')
    T=pd.read_csv('targets_150.csv'); qc=[f'q{j}_deg' for j in range(1,7)]; rows=[]
    for _,r in T.iterrows():
        q0=np.deg2rad(r[qc].values.astype(float)) if mode=='start' else np.zeros(6)
        rq=GetPositionIK.Request(); rq.ik_request.group_name='manipulator'; rq.ik_request.avoid_collisions=False; rq.ik_request.timeout.sec=1
        rq.ik_request.robot_state=state(q0); ps=PoseStamped(); ps.header.frame_id='base_link'; ps.pose=pose(r); rq.ik_request.pose_stamped=ps; rq.ik_request.ik_link_name='tcp'
        f=ik.call_async(rq); rclpy.spin_until_future_complete(n,f); res=f.result(); ok=res.error_code.val==MoveItErrorCodes.SUCCESS
        sol=[res.solution.joint_state.position[res.solution.joint_state.name.index(j)] for j in J] if ok else [math.nan]*6
        rows.append([r.configuration,int(ok)]+[math.degrees(v) for v in sol])
    pd.DataFrame(rows,columns=['configuration','ik_ok']+qc).to_csv(f'moveit_ik_results_{mode}.csv',index=False)
    P=pd.read_csv('paths_q0.csv'); q0=np.deg2rad([0,-80,80,0,45,0]); out=[]; jt_rows=[]
    for (p,sc),g in P.groupby(['path','scale'],sort=False):
        rq=GetCartesianPath.Request(); rq.group_name='manipulator'; rq.link_name='tcp'; rq.header.frame_id='base_link'; rq.start_state=state(q0)
        rq.waypoints=[pose(r) for _,r in g.sort_values('k').iterrows()]; rq.max_step=0.001; rq.jump_threshold=0.0; rq.avoid_collisions=False
        f=cp.call_async(rq); rclpy.spin_until_future_complete(n,f); res=f.result()
        pts=res.solution.joint_trajectory.points; Q=np.array([list(pt.positions) for pt in pts]) if pts else np.zeros((0,6))
        np.save(f'moveit_path_{p}_{sc}.npy',Q); out.append([p,sc,res.fraction,len(pts)]); L(f'path {p} {sc} fraction {res.fraction:.4f} points {len(pts)}')
        jt_rows+= [[p,sc,i,pt.time_from_start.sec+pt.time_from_start.nanosec*1e-9]+[float(v) for v in pt.positions] for i,pt in enumerate(pts)]
    pd.DataFrame(out,columns=['path','scale','fraction','n_points']).to_csv('moveit_path_results.csv',index=False)
    pd.DataFrame(jt_rows,columns=['path','scale','i','t_s']+[f'q{j}_rad' for j in range(1,7)]).to_csv('moveit_joint_trajectory.csv',index=False)
    ikr=pd.read_csv(f'moveit_ik_results_{mode}.csv'); pd.DataFrame([dict(mode=mode,ik_success=int(ikr.ik_ok.sum()),ik_total=len(ikr),paths=len(out),paths_complete=int(sum(o[2]>=0.999 for o in out)),finished=datetime.datetime.now().isoformat())]).to_csv('moveit_validation_summary.csv',index=False)
    open('moveit_configuration.yaml','w').write('solver: '+open('kinematics.yaml').read().replace('\n','\n  ')+f'\nmode: {mode}\nrobot: kr16_type.urdf\nplanning_group: manipulator\ntip_link: tcp\nmax_step_m: 0.001\njump_threshold: 0.0\navoid_collisions: false\n')
    L('finished'); rclpy.shutdown()
if __name__=='__main__': main()
