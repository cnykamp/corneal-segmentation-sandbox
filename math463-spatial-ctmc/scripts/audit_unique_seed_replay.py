"""Independently check seed plan, run-level data, manuscript, and aggregate replay."""
from pathlib import Path
import hashlib
import json
import re
import sys
import numpy as np
import pandas as pd
from scipy.stats import binom

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from corneal_ctmc.seed_plan import build_seed_plan, validate_two_slot_metadata

base = ROOT / "results/full_trajectory_unique_seeds"
dirs = [base / "slot0", base / "slot1"]
m = [json.loads((d/"metadata.json").read_text()) for d in dirs]
validate_two_slot_metadata(m)
plan, digest = build_seed_plan(m[0]["seed_plan_master"],m[0]["betas"],
                               m[0]["calibration_replicates_per_interacting_beta"],
                               m[0]["validation_replicates_per_beta"])
flat = np.concatenate(list(plan.values())).ravel()
assert len(flat)==340000
assert len(set(map(int,flat)))==340000
assert digest == m[0]["seed_plan_sha256"] == m[1]["seed_plan_sha256"]
assert hashlib.sha256(flat.astype("<i8").tobytes()).hexdigest()==digest
print("PASS 340,000 unique seeds across 22 batches; digest:",digest)

def read(name):
    return pd.concat([pd.read_csv(d/(name+".csv")).assign(slot=i) for i,d in enumerate(dirs)],ignore_index=True)
s=read("first_passage_summary")
c=read("first_passage_cdf")
v=read("mean_match_validation")
h=read("baseline_hazard")
keys=["beta","threshold_cells_per_mm2"]
tkeys=keys+["calendar_time_months"]
assert len(s)==36 and len(c)==2196 and len(v)==732 and len(h)==732
assert (s.crossed_by_360m==s.validation_replicates).all()
assert (s.validation_replicates==10000).all()
assert (c.validation_replicates==10000).all()
assert np.allclose(c.crossings/c.validation_replicates,c.first_passage_probability,rtol=0,atol=1e-14)
assert np.allclose(v.validation_mean_cells-v.target_mean_cells,v.mean_error_cells,rtol=0,atol=1e-10)
assert np.allclose(v.target_mean_cells,600*.789*np.exp(-.0064*v.calendar_time_months),rtol=0,atol=1e-10)
assert np.allclose(v.mean_error_cells/v.combined_mean_se_cells,v.mean_error_in_combined_se,rtol=0,atol=1e-10)
for _,g in c.groupby(["slot"]+keys):
    assert (np.diff(g.sort_values("calendar_time_months").crossings)>=0).all()
s["width"]=s.p90_calendar_months_among_crossed-s.p10_calendar_months_among_crossed
agg_s=s.groupby(keys)[["width","median_calendar_months_among_crossed"]].mean().sort_index()
agg_c=c.groupby(tkeys).first_passage_probability.mean().sort_index()
agg_h=h.groupby(["beta","calendar_time_months"]).estimated_baseline_rate_per_month.mean().sort_index()
stored_s=pd.read_csv(base/"aggregate/first_passage_summary_aggregate.csv").set_index(keys).sort_index()
stored_c=pd.read_csv(base/"aggregate/first_passage_cdf_aggregate.csv").set_index(tkeys).sort_index()
stored_h=pd.read_csv(base/"aggregate/baseline_hazard_aggregate.csv").set_index(["beta","calendar_time_months"]).sort_index()
assert np.allclose(agg_s.width,stored_s.p10_p90_width_months,rtol=0,atol=1e-12)
assert np.allclose(agg_s.median_calendar_months_among_crossed,stored_s.median_months,rtol=0,atol=1e-12)
assert np.allclose(agg_c,stored_c.mean_risk,rtol=0,atol=1e-14)
assert np.allclose(agg_h,stored_h.mean_baseline_rate,rtol=0,atol=1e-14)
print("PASS run-to-aggregate summaries, 1,098 CDF points, 366 baseline values, 732 residuals")
print("Max residual",v.mean_error_cells.abs().max(),"max standardized",v.mean_error_in_combined_se.abs().max())
for b,g in agg_s.reset_index().groupby("threshold_cells_per_mm2"):
    g=g.sort_values("beta")
    assert (np.diff(g.width)>0).all()
    spread=g.median_calendar_months_among_crossed.max()-g.median_calendar_months_among_crossed.min()
    assert spread<.7
    print("boundary",b,"median range",spread,"width growth",100*(g.width.iloc[-1]/g.width.iloc[0]-1))
z=agg_c.loc[0].reset_index()
gap=np.abs(z.first_passage_probability-binom.cdf(np.floor(600*z.threshold_cells_per_mm2/2664.7),600,.789*np.exp(-.0064*z.calendar_time_months))).max()
print("Independent-model CDF max gap",gap)

tex=(ROOT/"docs/math463_research_report.tex").read_text()
figs=re.findall(r"\\begin\{figure\}\[t\](.*?)\\end\{figure\}",tex,re.S)
def plots(f):
    return [[tuple(map(float,p)) for p in re.findall(r"\(([-.\d]+),([-.\d]+)\)",co)] for co in re.findall(r"coordinates\s*\{([^}]+)\}",f)]
assert len(figs)==4
points=0
for b,y in plots(figs[0])[1]:
    assert abs(y-agg_s.loc[(b,500),"median_calendar_months_among_crossed"])<1e-8
    points+=1
for b,plot in zip([-1,0,1.5],plots(figs[1])):
    for t,y in plot:
        assert abs(y-agg_c.loc[(b,500,t)])<1e-8
        points+=1
for bnd,plot in zip([700,500,400],plots(figs[2])):
    for b,y in plot:
        assert abs(y-agg_s.loc[(b,bnd),"width"])<1e-8
        points+=1
for b,plot in zip([-1,0,1.5],plots(figs[3])):
    for t,y in plot:
        assert abs(y-agg_h.loc[(b,t)])<1e-8
        points+=1
assert points==84
rows=re.findall(r"(\d+) cells/mm\$\^2\$ & (\d+) & \$([+-]\d+\.\d+)\$ & \$([+-]\d+\.\d+)\$",tex)
assert len(rows)==4
for b,t,lo,hi in rows:
    b,t=int(b),int(t)
    for beta,printed in [(-1,lo),(1.5,hi)]:
        assert abs(100*(agg_c.loc[(beta,b,t)]-agg_c.loc[(0,b,t)])-float(printed))<=.0050000001
print("PASS 84 manuscript figure coordinates and all 4 table rows")
