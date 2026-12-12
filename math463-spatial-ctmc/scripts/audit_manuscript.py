"""Read-only review of the pinned MATH 463 report outputs; no new simulation."""
from pathlib import Path
from collections import Counter
import re
import json
import numpy as np
import pandas as pd
from scipy.stats import binom
from scipy.linalg import expm
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
R = ROOT / "results"
P = R / "full_trajectory_mean_matching_aggregate"
# This audit is intentionally tied to the historical with-replacement run.
import subprocess
TEX = subprocess.check_output(["git", "-C", str(ROOT), "show",
    "c3b64d2e6a4ca7d97a7c6448036477e6f376b465:math463-spatial-ctmc/docs/math463_research_report.tex"], text=True)
cfg = json.loads((ROOT / "config/default.json").read_text())
n, D, f, mu = 600, 2664.7, .211, .0064
assert cfg["n_rows"] * cfg["n_cols"] == n
assert cfg["initial_ecd_cells_per_mm2"] == D
assert cfg["early_postoperative_loss_fraction"] == f
assert cfg["effective_net_loss_rate_per_month"] == mu
assert [int(n*b/D) for b in (700,500,400)] == [157,112,90]

summary = pd.read_csv(P / "first_passage_summary_aggregate.csv")
cdf = pd.read_csv(P / "first_passage_cdf_aggregate.csv")
haz = pd.read_csv(P / "baseline_hazard_aggregate.csv")
assert len(summary) == 18 and len(cdf) == 1098
assert len(haz) == 366
assert (summary.mean_crossing_fraction == 1).all()
assert np.isclose(n*(1-f)*np.exp(-60*mu), 322.448, atol=.0005)
means = np.array([np.sum(1/np.arange(113,m+1))/mu for m in range(n+1)])
unconditional = binom.pmf(np.arange(n+1), n, 1-f) @ means
assert np.isclose(means[473],224.56181010782316,atol=1e-10)
assert np.isclose(unconditional,224.65895080496477,atol=1e-10)
x = cdf[cdf.beta==0].copy()
x["exact"] = binom.cdf(np.floor(n*x.threshold_cells_per_mm2/D),n,(1-f)*np.exp(-mu*x.calendar_time_months))
gap = float(np.max(np.abs(x.mean_risk-x.exact)))
assert np.isclose(gap,.0041600390912437946,atol=1e-12)
for boundary, target_range, target_growth in [(400,.67,64.4),(500,.57,66.2),(700,.39,69.3)]:
    g = summary[summary.threshold_cells_per_mm2==boundary].sort_values("beta")
    assert np.all(np.diff(g.p10_p90_width_months)>0)
    assert np.isclose(g.median_months.max()-g.median_months.min(),target_range,atol=.005)
    assert np.isclose(100*(g.p10_p90_width_months.iloc[-1]/g.p10_p90_width_months.iloc[0]-1),target_growth,atol=.05)
    print("PASS boundary",boundary,"median range",target_range,"width growth",target_growth)
# Independently check every embedded full-trajectory plot coordinate.
figs = re.findall(r"\\begin\{figure\}\[t\](.*?)\\end\{figure\}", TEX, re.S)
assert len(figs)==4
def plots(fig):
    return [np.array([(float(a),float(b)) for a,b in re.findall(r"\(([-.\d]+),([-.\d]+)\)",c)]) for c in re.findall(r"coordinates\s*\{([^}]+)\}",fig)]
def lookup(df, condition, column):
    rows = df.loc[condition,column]
    assert len(rows)==1
    return float(rows.iloc[0])
points = 0
for beta,y in plots(figs[0])[1]:
    assert np.isclose(y,lookup(summary,(summary.beta==beta)&(summary.threshold_cells_per_mm2==500),"median_months"),atol=5e-7,rtol=0)
    points += 1
for beta,plot in zip((-1,0,1.5),plots(figs[1])):
    for t,y in plot:
        assert np.isclose(y,lookup(cdf,(cdf.beta==beta)&(cdf.threshold_cells_per_mm2==500)&(cdf.calendar_time_months==t),"mean_risk"),atol=1e-10,rtol=0)
        points += 1
for boundary,plot in zip((700,500,400),plots(figs[2])):
    for beta,y in plot:
        assert np.isclose(y,lookup(summary,(summary.beta==beta)&(summary.threshold_cells_per_mm2==boundary),"p10_p90_width_months"),atol=5e-7,rtol=0)
        points += 1
for beta,plot in zip((-1,0,1.5),plots(figs[3])):
    for t,y in plot:
        assert np.isclose(y,lookup(haz,(haz.beta==beta)&(haz.calendar_time_months==t),"mean_baseline_rate"),atol=5e-7,rtol=0)
        points += 1
print("PASS",points,"full-trajectory figure points")
# Table entries checked against CDF, including the newly reported month-210 comparison.
for b,t,lo,hi in [(700,180,3.92,-6.54),(500,210,-3.37,8.91),(500,240,3.37,-8.05),(400,240,-3.29,8.80)]:
    def c(beta):return lookup(cdf,(cdf.beta==beta)&(cdf.threshold_cells_per_mm2==b)&(cdf.calendar_time_months==t),"mean_risk")
    assert abs(100*(c(-1)-c(0))-lo)<=.00500001
    assert abs(100*(c(1.5)-c(0))-hi)<=.00500001
print("PASS four CDF comparison rows")
# Reconstruct seed allocation without executing Monte Carlo.
pairs = []
for run in (20261212,20261213):
    for b in range(6):
        for kind,count,offset in [("cal",5000,100000),("val",10000,200000)]:
            if kind=="cal" and b==2:continue
            pairs.extend(map(tuple,np.random.default_rng(run+offset+10000*b).integers(1,2**31-1,size=(count,2))))
assert len(pairs)==len(set(pairs))==170000
repeated = sum(sum(c-1 for c in Counter(p[k] for p in pairs).values() if c>1) for k in range(2))
assert repeated==12
print("PASS seed audit: 12 same-role repeats; no identical complete seed pairs")
# Independent generator and root inversion, not imported from the model.
for a in (.2,.5,1.,2.,4.5):
    Q=np.array([[-2.,2.,0.],[0.,-a,a],[0.,0.,0.]])
    for t in (.001,.1,1.,3.,10.):
        target=2*np.exp(-mu*t)
        s=brentq(lambda s:np.array([1.,0.,0.])@expm(s*Q)@np.array([2.,1.,0.])-target,0,100)
        probs=np.array([1.,0.,0.])@expm(s*Q)
        assert abs(probs@np.array([2.,1.,0.])-target)<1e-11
        if a!=1:assert np.sign(probs[0]-np.exp(-2*mu*t))==np.sign(a-1)
print("PASS 25 independent matrix exponential/root-inversion checks")
print("PASS independent CDF maximum discrepancy",gap,"conditional/unconditional means",means[473],unconditional)

# Verify aggregation directly from each committed run, not merely the aggregate tables.
runs = [R / "full_trajectory_mean_matching_2026-12-12_v2", R / "full_trajectory_mean_matching_2026-12-13"]
raw_cdf = pd.concat([pd.read_csv(d/"first_passage_cdf.csv") for d in runs],ignore_index=True)
assert np.all(raw_cdf.validation_replicates==10000)
assert np.allclose(raw_cdf.first_passage_probability,raw_cdf.crossings/raw_cdf.validation_replicates)
for _,g in raw_cdf.groupby(["beta","threshold_cells_per_mm2","calendar_time_months"]):
    assert len(g)==2
keys=["beta","threshold_cells_per_mm2","calendar_time_months"]
c = raw_cdf.groupby(keys).first_passage_probability.mean().sort_index()
assert np.allclose(c,cdf.set_index(keys).sort_index().mean_risk,atol=1e-13,rtol=0)
raw_summary = pd.concat([pd.read_csv(d/"first_passage_summary.csv") for d in runs],ignore_index=True)
assert np.all(raw_summary.crossed_by_360m==raw_summary.validation_replicates)
raw_summary["width"] = raw_summary.p90_calendar_months_among_crossed-raw_summary.p10_calendar_months_among_crossed
keys=["beta","threshold_cells_per_mm2"]
raw_agg=raw_summary.groupby(keys)[["width","median_calendar_months_among_crossed"]].mean().sort_index()
summary_sorted=summary.set_index(keys).sort_index()
assert np.allclose(raw_agg.width,summary_sorted.p10_p90_width_months,atol=1e-12,rtol=0)
assert np.allclose(raw_agg.median_calendar_months_among_crossed,summary_sorted.median_months,atol=1e-12,rtol=0)
resid=pd.concat([pd.read_csv(d/"mean_match_validation.csv") for d in runs],ignore_index=True)
assert len(resid)==732
assert np.allclose(resid.target_mean_cells,n*(1-f)*np.exp(-mu*resid.calendar_time_months),atol=1e-10,rtol=0)
assert np.allclose(resid.validation_mean_cells-resid.target_mean_cells,resid.mean_error_cells,atol=1e-10,rtol=0)
assert np.allclose(resid.mean_error_cells/resid.combined_mean_se_cells,resid.mean_error_in_combined_se,atol=1e-10,rtol=0)
assert abs(resid.mean_error_cells.abs().max()-.522)<.0005
assert abs(resid.mean_error_in_combined_se.abs().max()-2.679)<.0005
print("PASS raw-to-aggregate CDFs, 18 quantile summaries and 732 mean-residual rows")
