#!/usr/bin/env python3
"""Hierarchical bootstrap for calibration and validation uncertainty.

Resamples experiment slots, whole calibration trajectories, and whole
validation trajectories. Recomputing the ratio normalization inside each
bootstrap draw captures the covariance induced by normalizing each empirical
mean curve at its random initial survivor count.
"""
from __future__ import annotations
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t as student_t
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
from corneal_ctmc.mean_matching import MeanMatchedClock
from corneal_ctmc.seed_plan import validate_planned_run_metadata

BETA_TAG=lambda b:f"{b:+.1f}".replace("+","p").replace("-","m").replace(".","_")

def load_runs(run_dirs):
    metas=[]; arrays=[]; summaries=[]; cdfs=[]
    for d in run_dirs:
        d=Path(d)
        m=json.loads((d/"metadata.json").read_text())
        if not m.get("bootstrap_inputs_saved"): raise ValueError(f"Missing bootstrap inputs in {d}")
        z=np.load(d/m["bootstrap_inputs_file"])
        metas.append(m);arrays.append({k:z[k] for k in z.files})
        s=pd.read_csv(d/"first_passage_summary.csv");s["slot"]=m["seed_plan_slot"];summaries.append(s)
        c=pd.read_csv(d/"first_passage_cdf.csv");c["slot"]=m["seed_plan_slot"];cdfs.append(c)
        if __import__("hashlib").sha256((d/m["bootstrap_inputs_file"]).read_bytes()).hexdigest()!=m["bootstrap_inputs_sha256"]:
            raise ValueError(f"Bootstrap input hash mismatch: {d}")
    validate_planned_run_metadata(metas)
    pairs=sorted(zip(metas,arrays),key=lambda pair:pair[0]["seed_plan_slot"])
    metas=[pair[0] for pair in pairs]
    arrays=[pair[1] for pair in pairs]
    return metas,arrays,pd.concat(summaries,ignore_index=True),pd.concat(cdfs,ignore_index=True)

def clock_for(beta,slot_arrays,meta,rng,mode,mu):
    s_info=meta["operational_time_grid"]
    s_grid=np.linspace(s_info["minimum"],s_info["maximum"],s_info["points"])
    m0=float(meta["initial_mean_cells"])
    if float(beta)==0.0:
        mean_curve=m0*np.exp(-s_grid)
    else:
        key="calibration_counts_"+BETA_TAG(beta)
        counts=slot_arrays[key]
        if mode in ("combined","calibration_only"):
            idx=rng.integers(0,len(counts),size=len(counts))
            sampled=counts[idx]
        else:
            sampled=counts
        mean_curve=np.mean(sampled,axis=0,dtype=np.float64)
        if mean_curve[0]<=0: raise ArithmeticError("Bootstrap calibration has zero initial mean")
        mean_curve *= m0/mean_curve[0]
    return MeanMatchedClock(s_grid,mean_curve,m0,float(mu))

def one_draw(slot_indices,metas,arrays,mode,rng,betas,thresholds,calendar_times,mu):
    R=len(metas); Bn=len(betas); H=len(thresholds); T=len(calendar_times)
    med=np.full((Bn,H),np.nan); wid=np.full((Bn,H),np.nan); cross=np.zeros((Bn,H))
    cdf=np.zeros((Bn,H,T))
    run_med=[];run_wid=[];run_cross=[];run_cdf=[]
    for slot in slot_indices:
        meta=metas[int(slot)]; data=arrays[int(slot)]
        rm=np.full((Bn,H),np.nan);rw=np.full((Bn,H),np.nan);rc=np.zeros((Bn,H));rf=np.zeros((Bn,H,T))
        for bi,beta in enumerate(betas):
            clock=clock_for(beta,data,meta,rng,mode,mu)
            tau=data["validation_tau_"+BETA_TAG(beta)]
            if mode in ("combined","validation_only"):
                vi=rng.integers(0,len(tau),size=len(tau))
                tau=tau[vi]
            tau_cal=clock.first_passage_calendar_times(tau)
            for hi in range(H):
                vals=tau_cal[:,hi]; finite=np.isfinite(vals)
                rc[bi,hi]=finite.mean()
                if finite.any():
                    q10,q50,q90=np.quantile(vals[finite],[.1,.5,.9])
                    rm[bi,hi]=q50;rw[bi,hi]=q90-q10
                rf[bi,hi,:]=np.mean(finite[:,None] & (vals[:,None] <= calendar_times[None,:]),axis=0)
        run_med.append(rm);run_wid.append(rw);run_cross.append(rc);run_cdf.append(rf)
    med=np.nanmean(np.stack(run_med),axis=0)
    wid=np.nanmean(np.stack(run_wid),axis=0)
    cross=np.mean(np.stack(run_cross),axis=0)
    cdf=np.mean(np.stack(run_cdf),axis=0)
    return med,wid,cross,cdf

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run-dirs",nargs="+",type=Path,required=True)
    ap.add_argument("--output-dir",type=Path,required=True)
    ap.add_argument("--replicates",type=int,default=500)
    ap.add_argument("--seed",type=int,default=2026121502)
    ap.add_argument("--mu-grid",nargs="*",type=float,default=[.0053,.0064,.0076])
    args=ap.parse_args()
    if args.replicates<200: raise ValueError("Use at least 200 bootstrap replicates for percentile intervals")
    metas,arrays,run_summary,run_cdf=load_runs(args.run_dirs)
    m=metas[0];betas=np.asarray(m["betas"],float)
    thresholds=np.asarray(m["threshold_densities_cells_per_mm2"],float)
    times=np.asarray(m["calendar_observation_times_months"],float)
    base_mu=float(m["reference_hazard_per_month"])
    args.output_dir.mkdir(parents=True,exist_ok=True)
    run_summary.to_csv(args.output_dir/"run_level_first_passage_summary.csv",index=False)
    run_cdf.to_csv(args.output_dir/"run_level_first_passage_cdf.csv",index=False)
    # Independent-run t intervals are a transparent complement to the nested bootstrap.
    run_summary["width"]=run_summary.p90_calendar_months_among_crossed-run_summary.p10_calendar_months_among_crossed
    rep=[]
    for (beta,h),g in run_summary.groupby(["beta","threshold_cells_per_mm2"]):
        for metric,col in [("median","median_calendar_months_among_crossed"),("width","width"),
                           ("crossing_fraction","fraction_crossed_by_360m")]:
            x=g[col].dropna().to_numpy(float);n=len(x);mean=float(x.mean());sd=float(x.std(ddof=1))
            half=float(student_t.ppf(.975,n-1)*sd/np.sqrt(n)) if n>1 else np.nan
            rep.append({"beta":beta,"threshold_cells_per_mm2":h,"metric":metric,"n_runs":n,
                        "mean":mean,"sd_between_runs":sd,"t95_lower":mean-half,"t95_upper":mean+half})
    pd.DataFrame(rep).to_csv(args.output_dir/"independent_run_t_intervals.csv",index=False)

    all_draws=[]
    modes=("combined","calibration_only","validation_only")
    for mode_index,mode in enumerate(modes):
        rng=np.random.default_rng(args.seed+mode_index*100003)
        draw_rows=[]
        cdf_draws=(np.zeros((args.replicates,len(args.mu_grid),len(betas),len(thresholds),len(times)),dtype=np.float32)
                   if mode=="combined" else None)
        for draw in range(args.replicates):
            # Resample independent Monte Carlo experiment slots as clusters.
            slots=rng.integers(0,len(metas),size=len(metas))
            for mi,mu in enumerate(args.mu_grid):
                med,wid,cross,cdf=one_draw(slots,metas,arrays,mode,rng,betas,thresholds,times,mu)
                if mode=="combined": cdf_draws[draw,mi]=cdf
                for bi,beta in enumerate(betas):
                    b0=int(np.where(betas==0.0)[0][0])
                    for hi,h in enumerate(thresholds):
                        width0=wid[b0,hi]
                        draw_rows.append({"mode":mode,"draw":draw,"mu":mu,"beta":beta,
                          "threshold_cells_per_mm2":h,"median_months":med[bi,hi],
                          "p10_p90_width_months":wid[bi,hi],
                          "crossing_fraction_by_360m":cross[bi,hi],
                          "width_difference_vs_beta0":wid[bi,hi]-width0,
                          "width_ratio_vs_beta0":wid[bi,hi]/width0 if width0>0 else np.nan})

            if (draw+1)%50==0: print(f"{mode}: {draw+1}/{args.replicates}",flush=True)
        df=pd.DataFrame(draw_rows);df.to_csv(args.output_dir/f"bootstrap_draws_{mode}.csv",index=False)
        all_draws.append(df)
        summary=[]
        group_cols=["mu","beta","threshold_cells_per_mm2"]
        for keys,g in df.groupby(group_cols):
            rec=dict(zip(group_cols,keys));rec["mode"]=mode
            for col in ("median_months","p10_p90_width_months","crossing_fraction_by_360m",
                        "width_difference_vs_beta0","width_ratio_vs_beta0"):
                vals=g[col].dropna().to_numpy(float)
                rec[col+"_mean"]=float(vals.mean())
                rec[col+"_ci_lower"]=float(np.quantile(vals,.025))
                rec[col+"_ci_upper"]=float(np.quantile(vals,.975))
                rec[col+"_bootstrap_sd"]=float(vals.std(ddof=1))
            summary.append(rec)
        pd.DataFrame(summary).to_csv(args.output_dir/f"bootstrap_summary_{mode}.csv",index=False)
        if mode=="combined":
            np.savez_compressed(args.output_dir/"bootstrap_cdf_draws_combined.npz",draws=cdf_draws,
                                mu_grid=np.asarray(args.mu_grid),betas=betas,
                                thresholds=thresholds,calendar_times=times)
            cdfsummary=[]
            for mi,mu in enumerate(args.mu_grid):
                for bi,beta in enumerate(betas):
                    for hi,h in enumerate(thresholds):
                        for ti,tm in enumerate(times):
                            vals=cdf_draws[:,mi,bi,hi,ti]
                            cdfsummary.append({"mu":mu,"beta":beta,"threshold_cells_per_mm2":h,
                              "calendar_time_months":tm,"mean":float(vals.mean()),
                              "ci_lower":float(np.quantile(vals,.025)),
                              "ci_upper":float(np.quantile(vals,.975)),
                              "bootstrap_sd":float(vals.std(ddof=1))})
            pd.DataFrame(cdfsummary).to_csv(args.output_dir/"bootstrap_cdf_intervals_combined.csv",index=False)
    # Source-specific bootstrap SDs at the reference mu; these are descriptive variance components.
    summaries={mode:pd.read_csv(args.output_dir/f"bootstrap_summary_{mode}.csv") for mode in modes}
    base=summaries["combined"]; cal=summaries["calibration_only"]; val=summaries["validation_only"]
    comp=[]
    keycols=["mu","beta","threshold_cells_per_mm2"]
    for _,r in base[base.mu==base_mu].iterrows():
        key={k:r[k] for k in keycols}
        for metric in ("median_months","p10_p90_width_months","width_ratio_vs_beta0"):
            def get_sd(df):
                z=df[(df.mu==base_mu)&(df.beta==r.beta)&(df.threshold_cells_per_mm2==r.threshold_cells_per_mm2)]
                return float(z.iloc[0][metric+"_bootstrap_sd"])
            s_comb=get_sd(base);s_cal=get_sd(cal);s_val=get_sd(val)
            comp.append({**key,"metric":metric,"combined_bootstrap_sd":s_comb,
                         "calibration_component_sd":s_cal,"validation_component_sd":s_val,
                         "calibration_share_of_component_variance":s_cal*s_cal/(s_cal*s_cal+s_val*s_val)
                           if s_cal*s_cal+s_val*s_val>0 else np.nan})
    pd.DataFrame(comp).to_csv(args.output_dir/"uncertainty_component_comparison.csv",index=False)
    # The reference hazard rescales every matched calendar time by 1/mu.
    (args.output_dir/"bootstrap_metadata.json").write_text(json.dumps({
      "experiment_slots":len(metas),"seed_plan_master":m["seed_plan_master"],
      "seed_plan_sha256":m["seed_plan_sha256"],"calibration_replicates_per_run":m["calibration_replicates_per_interacting_beta"],
      "validation_replicates_per_run":m["validation_replicates_per_beta"],
      "bootstrap_replicates_per_mode":args.replicates,"bootstrap_seed":args.seed,
      "mu_values":args.mu_grid,"reference_mu":base_mu,
      "method":"Hierarchical bootstrap: resample run slots, then resample whole calibration and/or validation trajectories within each selected slot. Recompute initial-count ratio normalization and inverse-mean clock in every calibration bootstrap.",
      "limitation":"Bootstrap CIs quantify Monte Carlo and calibration-sample uncertainty conditional on the model, graph, early-loss fraction, interaction values, and chosen reference-rate values; they are not clinical population CIs."
    },indent=2))
    print("Nested bootstrap complete:",args.output_dir)

if __name__=="__main__": main()
