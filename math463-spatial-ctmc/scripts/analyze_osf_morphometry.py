#!/usr/bin/env python3
"""Patient-clustered analysis of public OSF 75KMU regional corneal morphometry."""
from __future__ import annotations
import argparse, hashlib, json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import spearmanr

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/"data/raw/osf_75kmu/Data"
OUT=ROOT/"results/osf_75kmu_geometry"
REGIONS=("central","inferior","nasal","superior","temporal")
METRICS=("eecd","hex","cv","gar")
PUBLISHED_IMAGE_COUNTS={"central":312,"inferior":296,"nasal":253,"superior":210,"temporal":300}
PUBLISHED_EYE_COUNTS={"central":76,"inferior":74,"nasal":63,"superior":53,"temporal":74}

def sha256(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda:f.read(1024*1024),b""): h.update(chunk)
    return h.hexdigest()

def load_data(data_dir):
    ai_parts=[]; mic_parts=[]; hashes={}
    for region in REGIONS:
        a=data_dir/f"ai_parameters_{region}.csv"
        m=data_dir/f"microscopy_parameters_{region}.csv"
        if not a.exists() or not m.exists(): raise FileNotFoundError((a,m))
        hashes[a.name]=sha256(a); hashes[m.name]=sha256(m)
        aa=pd.read_csv(a); mm=pd.read_csv(m)
        aa["region"]=region; mm["region"]=region
        ai_parts.append(aa); mic_parts.append(mm)
    ai=pd.concat(ai_parts,ignore_index=True)
    mic=pd.concat(mic_parts,ignore_index=True)
    keys=["patient","eye","image","krachmer","region"]
    merged=ai.merge(mic,on=keys,how="outer",indicator=True,validate="one_to_one")
    if not (merged["_merge"]=="both").all():
        raise ValueError("AI and microscope files do not have matching image keys")
    merged=merged.drop(columns="_merge")
    return merged,hashes

def collapse_eye_region(frame):
    rows=[]
    for keys,g in frame.groupby(["patient","eye","region"],sort=True):
        if g.krachmer.nunique()!=1: raise ValueError(f"Inconsistent grade for eye-region {keys}")
        row={"patient":keys[0],"eye":keys[1],"region":keys[2],
             "krachmer":int(g.krachmer.iloc[0]),"n_images":int(g.image.nunique())}
        for metric in METRICS: row[metric]=float(g[metric].median())
        row["microscope_density"]=float(g["cell_density"].median())
        row["microscope_cell_count"]=float(g["#cell"].median())
        rows.append(row)
    return pd.DataFrame(rows)

def cluster_bootstrap_rho(df,metric,B,rng):
    d=df[["patient","krachmer",metric]].dropna()
    rho=float(spearmanr(d.krachmer,d[metric]).statistic)
    patients=np.array(sorted(d.patient.unique()))
    groups={p:d[d.patient==p] for p in patients}
    vals=[]
    for _ in range(B):
        sample=rng.choice(patients,size=len(patients),replace=True)
        pieces=[groups[p] for p in sample]
        b=pd.concat(pieces,ignore_index=True)
        if b.krachmer.nunique()<2 or b[metric].nunique()<2: continue
        x=spearmanr(b.krachmer,b[metric]).statistic
        if np.isfinite(x): vals.append(float(x))
    if len(vals)<B*.8: raise RuntimeError(f"Too many degenerate cluster bootstrap samples: {len(vals)}/{B}")
    lo,hi=np.quantile(vals,[.025,.975])
    return {"metric":metric,"n_eyes":int(len(d)),"n_patients":int(len(patients)),
            "spearman_rho":rho,"cluster_bootstrap_95_lower":float(lo),
            "cluster_bootstrap_95_upper":float(hi),"bootstrap_replicates":len(vals)}

def bootstrap_mean_difference(df,B,rng):
    d=df[["patient","eecd","microscope_density"]].dropna()
    d=d.copy();d["difference"]=d.eecd-d.microscope_density
    patients=np.array(sorted(d.patient.unique()))
    groups={p:d[d.patient==p] for p in patients}
    vals=[]
    for _ in range(B):
        sample=rng.choice(patients,size=len(patients),replace=True)
        b=pd.concat([groups[p] for p in sample],ignore_index=True)
        vals.append(float(b.difference.mean()))
    lo,hi=np.quantile(vals,[.025,.975])
    return {"n_eyes":int(len(d)),"n_patients":int(len(patients)),
            "mean_ai_eecd":float(d.eecd.mean()),"sd_ai_eecd":float(d.eecd.std(ddof=1)),
            "mean_microscope_density":float(d.microscope_density.mean()),
            "sd_microscope_density":float(d.microscope_density.std(ddof=1)),
            "mean_difference_ai_minus_microscope":float(d.difference.mean()),
            "difference_cluster_bootstrap_95_lower":float(lo),
            "difference_cluster_bootstrap_95_upper":float(hi),
            "limits_of_agreement_lower":float(d.difference.mean()-1.96*d.difference.std(ddof=1)),
            "limits_of_agreement_upper":float(d.difference.mean()+1.96*d.difference.std(ddof=1))}


def mixed_effects_analysis(raw, output_dir):
    """Reproduce the OSF notebook model and extend it to all available eyes."""
    from statsmodels.regression.mixed_linear_model import MixedLM
    rows=[]
    multi=[]
    for region in REGIONS:
        d=raw[raw.region==region].dropna(subset=["krachmer","eecd","gar","hex","cv"]).copy()
        # Match the published notebook: median repeated image measures per eye.
        eye=d.groupby(["patient","eye"],as_index=False)[["krachmer","eecd","gar","hex","cv"]].median()
        both=eye.groupby("patient").eye.nunique()
        balanced=eye[eye.patient.isin(both[both==2].index)].copy()
        for label,frame in (("published_balanced_both_eyes",balanced),
                            ("all_available_eyes",eye)):
            if len(frame)<10: continue
            z=frame.copy()
            for col in ("krachmer","eecd","gar","hex","cv"):
                sd=z[col].std(ddof=1)
                z[col]=(z[col]-z[col].mean())/sd
            for param in ("eecd","gar","hex","cv"):
                model=MixedLM.from_formula(f"krachmer ~ {param}",z,groups=z["patient"])
                fit=model.fit()
                ci=fit.conf_int().loc[param]
                rows.append({"region":region,"analysis_sample":label,"parameter":param.upper(),
                  "n_eyes":len(z),"n_patients":z.patient.nunique(),
                  "standardized_mixed_effects_slope":float(fit.params[param]),
                  "p_value":float(fit.pvalues[param]),"ci_lower":float(ci.iloc[0]),
                  "ci_upper":float(ci.iloc[1]),"random_intercept_variance":float(fit.cov_re.iloc[0,0]),
                  "converged":bool(fit.converged)})
        if region=="central":
            z=eye.copy()
            for col in ("krachmer","eecd","gar","hex","cv"):
                z[col]=(z[col]-z[col].mean())/z[col].std(ddof=1)
            fit=MixedLM.from_formula("krachmer ~ eecd + gar + hex + cv",z,groups=z["patient"]).fit()
            for param in ("eecd","gar","hex","cv"):
                ci=fit.conf_int().loc[param]
                multi.append({"analysis_sample":"all_available_eyes","parameter":param.upper(),
                  "n_eyes":len(z),"n_patients":z.patient.nunique(),
                  "standardized_mixed_effects_slope":float(fit.params[param]),
                  "p_value":float(fit.pvalues[param]),"ci_lower":float(ci.iloc[0]),
                  "ci_upper":float(ci.iloc[1]),"random_intercept_variance":float(fit.cov_re.iloc[0,0]),
                  "converged":bool(fit.converged)})
    pd.DataFrame(rows).to_csv(output_dir/"published_protocol_and_all_eye_mixed_models.csv",index=False)
    pd.DataFrame(multi).to_csv(output_dir/"central_all_eye_multivariable_mixed_model.csv",index=False)
    return pd.DataFrame(rows),pd.DataFrame(multi)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--data-dir",type=Path,default=DATA)
    ap.add_argument("--output-dir",type=Path,default=OUT)
    ap.add_argument("--bootstrap-replicates",type=int,default=2000)
    ap.add_argument("--seed",type=int,default=2026121501)
    args=ap.parse_args()
    args.output_dir.mkdir(parents=True,exist_ok=True)
    raw,hashes=load_data(args.data_dir)
    eye=collapse_eye_region(raw)
    rng=np.random.default_rng(args.seed)
    row_counts=raw.groupby("region").size().to_dict()
    eye_counts=eye.groupby("region").size().to_dict()
    patient_counts=eye.groupby("region").patient.nunique().to_dict()
    # Image-level source table is paired to the built-in microscope output; the
    # paper's analysis uses the median across repeated images for each eye/region.
    summaries=[]
    for (region,grade),g in eye.groupby(["region","krachmer"]):
        rec={"region":region,"krachmer":int(grade),"n_eyes":int(len(g)),
             "n_patients":int(g.patient.nunique())}
        for metric in METRICS:
            rec[f"{metric}_median"]=float(g[metric].median())
            rec[f"{metric}_q1"]=float(g[metric].quantile(.25))
            rec[f"{metric}_q3"]=float(g[metric].quantile(.75))
        summaries.append(rec)
    pd.DataFrame(summaries).to_csv(args.output_dir/"regional_grade_summaries.csv",index=False)
    corrs=[]
    for region in REGIONS:
        d=eye[eye.region==region]
        for metric in METRICS:
            result=cluster_bootstrap_rho(d,metric,args.bootstrap_replicates,rng)
            result["region"]=region
            corrs.append(result)
    pd.DataFrame(corrs).to_csv(args.output_dir/"patient_cluster_bootstrap_correlations.csv",index=False)
    central=eye[eye.region=="central"]
    diff=bootstrap_mean_difference(central,args.bootstrap_replicates,rng)
    (args.output_dir/"central_ai_vs_microscope.json").write_text(json.dumps(diff,indent=2))
    mixed,central_multi=mixed_effects_analysis(raw,args.output_dir)
    coverage=[]
    for region in REGIONS:
        coverage.append({"region":region,"image_rows_in_osf_csv":int(row_counts[region]),
                         "published_table_image_count":PUBLISHED_IMAGE_COUNTS[region],
                         "difference_rows_vs_published":int(row_counts[region]-PUBLISHED_IMAGE_COUNTS[region]),
                         "eye_region_records":int(eye_counts[region]),
                         "published_eye_count":PUBLISHED_EYE_COUNTS[region],
                         "difference_eyes_vs_published":int(eye_counts[region]-PUBLISHED_EYE_COUNTS[region]),
                         "patients":int(patient_counts[region])})
    pd.DataFrame(coverage).to_csv(args.output_dir/"source_coverage_audit.csv",index=False)
    # Figures use patient-eye medians, never treat repeated image captures as independent.
    for metric,ylabel,title,filename in [
        ("hex","Hexagonality (%)","Central endothelial hexagonality by FECD grade","central_hex_by_grade.png"),
        ("gar","Guttae area ratio (%)","Central guttae area ratio by FECD grade","central_gar_by_grade.png")]:
        g=central.groupby("krachmer")[metric].agg(["median","count","std"]).reset_index()
        fig,ax=plt.subplots(figsize=(7.2,4.5))
        ax.plot(g.krachmer,g["median"],marker="o")
        ax.set_xlabel("Modified Krachmer grade")
        ax.set_ylabel(ylabel);ax.set_title(title)
        ax.set_xticks(range(6));ax.grid(alpha=.2)
        fig.tight_layout();fig.savefig(args.output_dir/filename,dpi=180);plt.close(fig)
    metadata={
      "source":"OSF 75KMU, DOI 10.17605/OSF.IO/75KMU",
      "paper":"Prada et al., Cornea 2024, DOI 10.1097/ICO.0000000000003460",
      "analysis_unit":"eye-region median across repeated image captures",
      "cluster_unit":"pseudonymous patient identifier",
      "regions":list(REGIONS),"metrics":list(METRICS),
      "raw_image_rows":int(len(raw)),"eye_region_records":int(len(eye)),
      "unique_patient_codes":int(raw.patient.nunique()),
      "unique_patient_eye_pairs":int(raw[["patient","eye"]].drop_duplicates().shape[0]),
      "bootstrap_replicates":args.bootstrap_replicates,"bootstrap_seed":args.seed,
      "source_file_sha256":hashes,
      "important_limitations":[
        "The OSF node inventory contains tabular regional morphometric CSVs, not raw TIFF images or cell-centroid coordinates.",
        "The data are cross-sectional FECD measurements, not longitudinal post-keratoplasty follow-up.",
        "Patient fields are initials/pseudonymous codes; no patient-level records are exported.",
        "The OSF README's description of HEX as six-or-more neighbours conflicts with the peer-reviewed method's definition as exactly six neighbours; the latter is used.",
        "OSF CSV row counts are 19 lower than the published article's image-count table, while central eye count matches and three peripheral regions each have one fewer eye; this version discrepancy is preserved rather than imputed.",
        "The published AI measurements and microscope measurements are not interchangeable ground truth."
      ]
    }
    (args.output_dir/"analysis_metadata.json").write_text(json.dumps(metadata,indent=2))
    print("OSF morphometry analysis complete")
    print("image rows",len(raw),"patients",raw.patient.nunique(),"eyes",raw[["patient","eye"]].drop_duplicates().shape[0])
    print("central grade counts",central.krachmer.value_counts().sort_index().to_dict())
    print("central Spearman:")
    print(pd.DataFrame(corrs).query("region == 'central'").to_string(index=False))
    print("central AI vs microscope",json.dumps(diff,indent=2))
    print("published balanced-subset central mixed-effects results:")
    print(mixed.query("region == 'central' and analysis_sample == 'published_balanced_both_eyes'").to_string(index=False))
    print("all-eye central mixed-effects results:")
    print(mixed.query("region == 'central' and analysis_sample == 'all_available_eyes'").to_string(index=False))
    print("central all-eye multivariable model:")
    print(central_multi.to_string(index=False))
    print("coverage discrepancies:")
    print(pd.DataFrame(coverage).to_string(index=False))

if __name__=="__main__": main()
