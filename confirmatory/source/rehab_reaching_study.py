#!/usr/bin/env python3
"""Reproducible simulation study of reaching-inspired paths for a six-axis
literature-derived KUKA-type kinematic model. This is not a validated physical
KR16 model and does not assess clinical or human-robot safety.

Dependencies: numpy, scipy, pandas, matplotlib
Run: python rehab_reaching_study.py
"""
from __future__ import annotations
import sys, platform, json, time
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from scipy.interpolate import CubicSpline
from scipy.spatial.transform import Rotation
from scipy.stats import friedmanchisquare, wilcoxon

OUT = Path("rehab_reaching_results")
OUT.mkdir(exist_ok=True)
SEED = 20261211
N_CONFIGS, N_WAYPOINTS, N_TIME = 10, 101, 401
DURATION = 5.0
LAMBDA = 0.05
LC_MM = 100.0
POS_TOL_MM = 0.1
ORI_TOL_RAD = 1e-4
MAX_IK_ITER = 500
MAX_STEP_RAD = np.deg2rad(2.0)

# Craig modified-DH parameters transcribed from the cited TUM dissertation.
A = np.array([0, 260, 680, -35, 0, 0], dtype=float)       # mm
ALPHA = np.deg2rad([180, 90, 0, 90, -90, -90])
D = np.array([-675, 0, 0, -670, 0, 158], dtype=float)     # mm
OFFSET = np.deg2rad([0, 0, -90, 0, 0, 90])
LOWER = np.deg2rad([-185, -155, -130, -350, -130, -350])
UPPER = np.deg2rad([185, 35, 154, 350, 130, 350])
Q_BASE = np.deg2rad([0, -80, 80, 0, 45, 0])
PATHS = ("forward", "lateral", "circular")
PROFILES = ("cubic", "quintic", "trapezoidal")


def dh_modified(a, alpha, d, theta):
    ca, sa, ct, st = np.cos(alpha), np.sin(alpha), np.cos(theta), np.sin(theta)
    return np.array([[ct, -st, 0., a],
                     [st*ca, ct*ca, -sa, -d*sa],
                     [st*sa, ct*sa, ca, d*ca],
                     [0., 0., 0., 1.]])


def fk(q):
    T = np.eye(4)
    for i in range(6):
        T = T @ dh_modified(A[i], ALPHA[i], D[i], q[i] + OFFSET[i])
    return T


def jacobian(q):
    T = np.eye(4)
    origins, axes = [], []
    for i in range(6):
        ca, sa = np.cos(ALPHA[i]), np.sin(ALPHA[i])
        T_pre = np.array([[1., 0., 0., 0.],
                          [0., ca, -sa, 0.],
                          [0., sa, ca, 0.],
                          [0., 0., 0., 1.]]) @ np.array(
                          [[1., 0., 0., A[i]], [0., 1., 0., 0.],
                           [0., 0., 1., 0.], [0., 0., 0., 1.]])
        T_axis = T @ T_pre
        origins.append(T_axis[:3, 3].copy())
        axes.append(T_axis[:3, :3] @ np.array([0., 0., 1.]))
        T = T @ dh_modified(A[i], ALPHA[i], D[i], q[i] + OFFSET[i])
    p = T[:3, 3]
    J = np.zeros((6, 6))
    for i, (o, z) in enumerate(zip(origins, axes)):
        J[:3, i] = np.cross(z, p-o)
        J[3:, i] = z
    return J


def pose_error(T_target, T_current):
    ep = T_target[:3, 3] - T_current[:3, 3]
    Rerr = T_target[:3, :3] @ T_current[:3, :3].T
    er = Rotation.from_matrix(Rerr).as_rotvec()
    return ep, er


def ik_dls(T_target, q_seed):
    q = np.asarray(q_seed, dtype=float).copy()
    q = np.clip(q, LOWER, UPPER)
    for it in range(1, MAX_IK_ITER + 1):
        Tcur = fk(q)
        ep, er = pose_error(T_target, Tcur)
        if np.linalg.norm(ep) <= POS_TOL_MM and np.linalg.norm(er) <= ORI_TOL_RAD:
            return q, True, it, ""
        J = jacobian(q)
        Js = J.copy(); Js[3:, :] *= LC_MM
        e = np.r_[ep, LC_MM*er]
        H = Js @ Js.T + (LAMBDA**2)*np.eye(6)
        try:
            dq = Js.T @ np.linalg.solve(H, e)
        except np.linalg.LinAlgError:
            return q, False, it, "singular_linear_solve"
        dq = np.clip(dq, -MAX_STEP_RAD, MAX_STEP_RAD)
        old_cost = np.linalg.norm(e)
        accepted = False
        scale = 1.0
        for _ in range(12):
            q_try = np.clip(q + scale*dq, LOWER, UPPER)
            ep2, er2 = pose_error(T_target, fk(q_try))
            new_cost = np.linalg.norm(np.r_[ep2, LC_MM*er2])
            if new_cost < old_cost - 1e-12:
                q = q_try; accepted = True; break
            scale *= 0.5
        if not accepted:
            return q, False, it, "line_search_stagnation"
    return q, False, MAX_IK_ITER, "iteration_limit"


def generate_configs():
    rng = np.random.default_rng(SEED)
    configs = [Q_BASE.copy()]
    margin = 0.10*(UPPER-LOWER)
    for _ in range(N_CONFIGS-1):
        configs.append(rng.uniform(LOWER+margin, UPPER-margin))
    return np.asarray(configs)


def path_poses(T0, kind, n=N_WAYPOINTS):
    s = np.linspace(0., 1., n)
    p0 = T0[:3, 3]
    poses = []
    for u in s:
        T = T0.copy()
        if kind == "forward":
            T[:3, 3] = p0 + np.array([100*u, 0., 0.])
        elif kind == "lateral":
            T[:3, 3] = p0 + np.array([0., 100*u, 0.])
        elif kind == "circular":
            T[:3, 3] = p0 + np.array([50*(np.cos(2*np.pi*u)-1), 50*np.sin(2*np.pi*u), 0.])
        else:
            raise ValueError(kind)
        poses.append(T)
    return s, poses


def solve_path(q0, poses):
    qs = [np.asarray(q0, dtype=float).copy()]
    iterations = [0]
    for target in poses[1:]:
        q, ok, nit, reason = ik_dls(target, qs[-1])
        if not ok:
            return np.asarray(qs), False, len(qs), nit, reason
        qs.append(q); iterations.append(nit)
    return np.asarray(qs), True, len(qs), int(max(iterations)), ""


def unwrap_limited(qs):
    out = np.empty_like(qs)
    out[0] = qs[0]
    for k in range(1, len(qs)):
        for j in range(6):
            candidates = [qs[k, j] + 2*np.pi*m for m in range(-2, 3)]
            valid = [x for x in candidates if LOWER[j]-1e-10 <= x <= UPPER[j]+1e-10]
            out[k, j] = min(valid, key=lambda x: abs(x-out[k-1, j])) if valid else qs[k, j]
    return out


def time_scaling(profile, T=DURATION, n=N_TIME, accel_fraction=0.2):
    # Include points immediately on either side of trapezoid switching instants.
    t = np.linspace(0., T, n)
    if profile == "cubic":
        u=t/T; s=3*u*u-2*u**3
        sd=(6*u-6*u*u)/T
        sdd=(6-12*u)/T**2
    elif profile == "quintic":
        u=t/T; s=10*u**3-15*u**4+6*u**5
        sd=(30*u**2-60*u**3+30*u**4)/T
        sdd=(60*u-180*u**2+120*u**3)/T**2
    elif profile == "trapezoidal":
        ta=accel_fraction*T
        acc=1.0/(ta*(T-ta)); vmax=acc*ta
        eps=max(T*1e-8, 1e-10)
        t=np.unique(np.r_[t, ta-eps, ta, ta+eps, T-ta-eps, T-ta, T-ta+eps])
        s=np.zeros_like(t); sd=np.zeros_like(t); sdd=np.zeros_like(t)
        for i, ti in enumerate(t):
            if ti < ta:
                s[i]=0.5*acc*ti**2; sd[i]=acc*ti; sdd[i]=acc
            elif ti < T-ta:
                s[i]=0.5*acc*ta**2+vmax*(ti-ta); sd[i]=vmax; sdd[i]=0.
            else:
                rem=T-ti; s[i]=1.-0.5*acc*rem**2; sd[i]=acc*rem; sdd[i]=-acc
    else:
        raise ValueError(profile)
    return t, s, sd, sdd


def joint_limit_margin(q):
    return np.rad2deg(np.min(np.minimum(q-LOWER, UPPER-q)))


def condition_metrics(q):
    J=jacobian(q).copy(); J[3:, :] *= LC_MM
    sv=np.linalg.svd(J, compute_uv=False)
    cond=np.inf if sv[-1] <= np.finfo(float).eps else sv[0]/sv[-1]
    return cond, sv[-1]


def evaluate_case(config_id, path, profile, q_geo, spline, T0):
    t,s,sd,sdd=time_scaling(profile)
    q=spline(s)
    dqds=spline(s, 1); d2qds2=spline(s, 2)
    qd=dqds*sd[:,None]
    qdd=d2qds2*(sd[:,None]**2)+dqds*sdd[:,None]
    # Sampled continuous-time joint-limit check; not a formal proof between samples.
    limit_ok=bool(np.all(q >= LOWER-1e-8) and np.all(q <= UPPER+1e-8))
    positions=[]; pos_errors=[]; ori_errors=[]; conds=[]; sigmins=[]
    for qi, si in zip(q,s):
        Ti=fk(qi)
        if path == "forward":
            pd=T0[:3,3]+np.array([100*si,0.,0.])
        elif path == "lateral":
            pd=T0[:3,3]+np.array([0.,100*si,0.])
        else:
            pd=T0[:3,3]+np.array([50*(np.cos(2*np.pi*si)-1),50*np.sin(2*np.pi*si),0.])
        positions.append(Ti[:3,3])
        pos_errors.append(np.linalg.norm(Ti[:3,3]-pd))
        ori_errors.append(np.linalg.norm(Rotation.from_matrix(Ti[:3,:3]@T0[:3,:3].T).as_rotvec()))
        c,sm=condition_metrics(qi); conds.append(c); sigmins.append(sm)
    qdeg=np.rad2deg(q)
    rec={
        "configuration":config_id,"path":path,"profile":profile,
        "success":limit_ok and np.all(np.isfinite(q)) and np.all(np.isfinite(qd)) and np.all(np.isfinite(qdd)),
        "joint_limit_ok_sampled":limit_ok,
        "overall_max_velocity_rad_s":float(np.max(np.abs(qd))),
        "overall_rms_velocity_rad_s":float(np.sqrt(np.mean(qd**2))),
        "overall_max_acceleration_rad_s2":float(np.max(np.abs(qdd))),
        "overall_rms_acceleration_rad_s2":float(np.sqrt(np.mean(qdd**2))),
        "position_max_mm":float(np.max(pos_errors)),
        "position_rms_mm":float(np.sqrt(np.mean(np.square(pos_errors)))),
        "orientation_max_rad":float(np.max(ori_errors)),
        "orientation_rms_rad":float(np.sqrt(np.mean(np.square(ori_errors)))),
        "minimum_joint_limit_margin_deg":float(np.min([joint_limit_margin(row) for row in q])),
        "maximum_jacobian_condition_number":float(np.max(conds)),
        "minimum_scaled_jacobian_singular_value":float(np.min(sigmins)),
        "failure_reason":"" if limit_ok else "sampled_spline_joint_limit_violation"
    }
    long=[]
    for i,ti in enumerate(t):
        row={"configuration":config_id,"path":path,"profile":profile,"time_s":ti,"path_parameter":s[i]}
        for j in range(6):
            row[f"q{j+1}_rad"]=q[i,j]; row[f"q{j+1}_deg"]=qdeg[i,j]
            row[f"qd{j+1}_rad_s"]=qd[i,j]; row[f"qdd{j+1}_rad_s2"]=qdd[i,j]
        long.append(row)
    return rec,long




def preflight_checks():
    rng=np.random.default_rng(SEED+1)
    worst_jac=0.0
    for _ in range(3):
        q=rng.uniform(LOWER+0.15*(UPPER-LOWER),UPPER-0.15*(UPPER-LOWER))
        T=fk(q); R=T[:3,:3]
        if not np.allclose(R.T@R,np.eye(3),atol=1e-10) or not np.isclose(np.linalg.det(R),1.0,atol=1e-10):
            raise RuntimeError("FK rotation-matrix check failed")
        J=jacobian(q); Jn=np.zeros((6,6)); eps=1e-7
        for j in range(6):
            qp=q.copy(); qm=q.copy(); qp[j]+=eps; qm[j]-=eps
            Tp=fk(qp); Tm=fk(qm)
            Jn[:3,j]=(Tp[:3,3]-Tm[:3,3])/(2*eps)
            Jn[3:,j]=Rotation.from_matrix(Tp[:3,:3]@Tm[:3,:3].T).as_rotvec()/(2*eps)
        rel=np.linalg.norm(J-Jn)/max(np.linalg.norm(Jn),1e-15)
        worst_jac=max(worst_jac,rel)
        if rel>1e-5: raise RuntimeError(f"Jacobian finite-difference check failed: {rel:g}")
    # Local IK round-trip check from a nearby seed.
    q=rng.uniform(LOWER+0.2*(UPPER-LOWER),UPPER-0.2*(UPPER-LOWER))
    qseed=np.clip(q+rng.uniform(-np.deg2rad(1),np.deg2rad(1),6),LOWER,UPPER)
    qsol,ok,_,reason=ik_dls(fk(q),qseed)
    if not ok:
        raise RuntimeError(f"IK local round-trip check failed: {reason}")
    return {"worst_relative_jacobian_error":worst_jac,"ik_round_trip_passed":True}


def holm_adjust(pvalues):
    pvalues=np.asarray(pvalues,dtype=float)
    order=np.argsort(pvalues); adjusted=np.empty_like(pvalues)
    running=0.0; m=len(pvalues)
    for rank,idx in enumerate(order):
        running=max(running,(m-rank)*pvalues[idx])
        adjusted[idx]=min(running,1.0)
    return adjusted


def statistical_analysis(traj_df):
    metrics=["overall_max_velocity_rad_s","overall_rms_velocity_rad_s",
             "overall_max_acceleration_rad_s2","overall_rms_acceleration_rad_s2",
             "position_max_mm","position_rms_mm","orientation_max_rad",
             "minimum_joint_limit_margin_deg"]
    desc=[]; tests=[]
    successful=traj_df[traj_df["success"]==True].copy()
    for metric in metrics:
        for path_name in ["all"]+list(PATHS):
            subset=successful if path_name=="all" else successful[successful.path==path_name]
            pivot=subset.pivot_table(index=["configuration","path"],columns="profile",values=metric,aggfunc="first")
            if not all(p in pivot.columns for p in PROFILES):
                continue
            pivot=pivot.dropna(subset=list(PROFILES))
            if len(pivot)==0: continue
            for profile in PROFILES:
                vals=pivot[profile].to_numpy()
                desc.append({"metric":metric,"path_group":path_name,"profile":profile,
                    "n_complete_units":len(vals),"mean":np.mean(vals),"sd":np.std(vals,ddof=1) if len(vals)>1 else np.nan,
                    "median":np.median(vals),"q25":np.percentile(vals,25),"q75":np.percentile(vals,75),
                    "iqr":np.percentile(vals,75)-np.percentile(vals,25),"minimum":np.min(vals),"maximum":np.max(vals)})
            if len(pivot)<3: continue
            stat,pval=friedmanchisquare(*(pivot[p].to_numpy() for p in PROFILES))
            tests.append({"metric":metric,"path_group":path_name,"test":"Friedman",
                "n_complete_units":len(pivot),"statistic":stat,"p_value":pval,
                "kendall_W":stat/(len(pivot)*(len(PROFILES)-1))})
            pairs=[("cubic","quintic"),("cubic","trapezoidal"),("quintic","trapezoidal")]
            pvals=[]; rows=[]
            for a,b in pairs:
                x=pivot[a].to_numpy(); y=pivot[b].to_numpy()
                if np.allclose(x,y): p=1.0
                else:
                    try: p=wilcoxon(x,y,alternative="two-sided",method="auto").pvalue
                    except ValueError: p=1.0
                pvals.append(p); rows.append({"metric":metric,"path_group":path_name,"test":f"Wilcoxon {a} vs {b}",
                    "n_complete_units":len(pivot),"median_paired_difference_a_minus_b":np.median(x-y),
                    "statistic":np.nan,"p_value":p,"kendall_W":np.nan})
            adjusted=holm_adjust(pvals)
            for row,padj in zip(rows,adjusted): row["holm_adjusted_p_value"]=padj; tests.append(row)
    pd.DataFrame(desc).to_csv(OUT/"descriptive_statistics.csv",index=False)
    pd.DataFrame(tests).to_csv(OUT/"statistical_comparisons.csv",index=False)


def save_manifest():
    manifest={"study":"Reaching-inspired six-axis manipulator computational study",
      "robot_model":"TUM-derived modified-DH KUKA-type model; not experimentally validated",
      "random_seed":SEED,"configurations":N_CONFIGS,"paths":PATHS,"profiles":PROFILES,
      "geometric_waypoints":N_WAYPOINTS,"time_samples_nominal":N_TIME,"duration_s":DURATION,
      "dls_damping":LAMBDA,"characteristic_length_mm":LC_MM,
      "position_tolerance_mm":POS_TOL_MM,"orientation_tolerance_rad":ORI_TOL_RAD,
      "max_ik_iterations":MAX_IK_ITER,"max_joint_update_deg":2.0,
      "python":sys.version,"platform":platform.platform(),"numpy":np.__version__,
      "scipy":scipy.__version__,"pandas":pd.__version__,
      "timestamp_utc":datetime.now(timezone.utc).isoformat()}
    (OUT/"run_manifest.json").write_text(json.dumps(manifest,indent=2))


def main():
    start=time.time(); save_manifest()
    checks=preflight_checks()
    (OUT/"preflight_checks.json").write_text(json.dumps(checks,indent=2))
    print("Preflight checks passed:", checks)
    configs=generate_configs()
    pd.DataFrame(np.rad2deg(configs),columns=[f"q{i+1}_deg" for i in range(6)]).assign(
        configuration=[f"C{i+1:02d}" for i in range(len(configs))]).to_csv(OUT/"initial_configurations.csv",index=False)
    geometric=[]; trajectories=[]; joint_rows=[]; failures=[]
    for ci,q0 in enumerate(configs,1):
        T0=fk(q0)
        for path in PATHS:
            s_geo,poses=path_poses(T0,path)
            qgeo,ok,solved,nit,reason=solve_path(q0,poses)
            geometric.append({"configuration":f"C{ci:02d}","path":path,"success":ok,
                              "waypoints_requested":len(poses),"waypoints_solved":solved,
                              "max_iterations_at_waypoint":nit,"failure_reason":reason,
                              "joint_path_closure_deg":float(np.rad2deg(np.linalg.norm(qgeo[-1]-qgeo[0]))) if path=="circular" and len(qgeo)>1 else np.nan})
            if not ok:
                failures.append({"configuration":f"C{ci:02d}","path":path,"profile":"all","stage":"geometric_IK","reason":reason,"waypoints_solved":solved})
                continue
            qgeo=unwrap_limited(qgeo)
            spline=CubicSpline(s_geo,qgeo,axis=0,bc_type="natural")
            # Dense geometric spline limit screening, independent of time profile.
            qdense=spline(np.linspace(0,1,2001))
            spline_limit_ok=bool(np.all(qdense>=LOWER-1e-8) and np.all(qdense<=UPPER+1e-8))
            for profile in PROFILES:
                rec,rows=evaluate_case(f"C{ci:02d}",path,profile,qgeo,spline,T0)
                rec["spline_joint_limit_ok_dense"]=spline_limit_ok
                if not spline_limit_ok:
                    rec["success"]=False
                    rec["failure_reason"]="dense_geometric_spline_joint_limit_violation"
                trajectories.append(rec)
                if rec["success"]:
                    joint_rows.extend(rows)
                else:
                    failures.append({"configuration":f"C{ci:02d}","path":path,"profile":profile,
                                     "stage":"time_scaled_trajectory","reason":rec["failure_reason"],"waypoints_solved":solved})
    pd.DataFrame(geometric).to_csv(OUT/"geometric_path_results.csv",index=False)
    traj_df=pd.DataFrame(trajectories)
    traj_df.to_csv(OUT/"trajectory_results.csv",index=False)
    pd.DataFrame(joint_rows).to_csv(OUT/"joint_trajectories.csv",index=False)
    pd.DataFrame(failures,columns=["configuration","path","profile","stage","reason","waypoints_solved"]).to_csv(OUT/"failed_cases.csv",index=False)
    if len(traj_df):
        statistical_analysis(traj_df)
    print(f"Attempted geometric paths: {len(geometric)}; successful: {sum(x['success'] for x in geometric)}")
    print(f"Attempted timed trajectories: {len(trajectories)}; successful: {int(traj_df['success'].sum()) if len(traj_df) else 0}")
    print(f"Elapsed seconds: {time.time()-start:.1f}")
    print(f"Results directory: {OUT.resolve()}")

if __name__ == "__main__":
    main()
