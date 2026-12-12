# Full-trajectory mean matching and first-passage separation

**Research extension:** 12 December 2026
**Status:** exact two-node result derived, unit-tested, and independently checked against a matrix exponential; two independent 600-node calibration/validation replications completed. Numerical results and figures are in ../results/full_trajectory_mean_matching.md.

## 1. Why extend the endpoint-matched experiment?

The v0.4 experiment chooses one constant baseline rate for each interaction coefficient beta so that the expected survivor count agrees with the independent reference model at month 60. That is a useful endpoint control, but it leaves the rest of the mean-density trajectory unconstrained. Differences in first-passage risk could therefore partly reflect differences in the mean trajectory rather than spatial dependence beyond the mean.

This extension imposes a stronger control: for every beta, the entire population mean trajectory is matched to the same reference curve. The question becomes:

> Can low-density first-passage distributions still differ when the independent and locally interacting models have the same expected ECD at every calendar time?

The answer is yes in an exact two-node example. The 600-cell experiment tests the magnitude of this effect on the project's periodic degree-six lattice.

## 2. Model and operational time

For a fixed graph G=(V,E), let X_i(s) in {0,1} indicate whether cell i is alive in operational time s. Let q_i(x) be the fraction of i's neighbors that have been lost. Under unit baseline hazard, the generator is

\[
\mathcal L_\beta f(x)
=
\sum_{i\in V} x_i e^{\beta q_i(x)}
\left[f(x^{(i)})-f(x)\right].
\]

The total live-cell count is N(x)=sum_i x_i. Its mean under this time-homogeneous operational-time process is

\[
M_\beta(s)=\mathbb E_\beta[N(X(s))].
\]

Applying the generator to N gives

\[
M_\beta'(s)
=
-\mathbb E_\beta\left[
\sum_i X_i(s)e^{\beta q_i(X(s))}
\right] < 0
\]

at every finite s for which the process has positive probability of at least one surviving cell. Because the graph is finite and every surviving cell has a strictly positive loss rate, the all-lost state is eventually reached and M_beta(s) decreases to zero.

The independent reference trajectory, including the one-time postoperative loss fraction f, is

\[
M_*(t)=m_0e^{-\mu t},
\qquad m_0=|V|(1-f),
\]

where mu=0.0064 per month is the current effective net-loss reference. It is not separately identified as an apoptosis rate.

## 3. Full-trajectory matching theorem

**Proposition (deterministic mean-matching time change).**
Suppose M_beta is continuous, strictly decreasing from m_0 to zero. For every t>=0 define

\[
\theta_\beta(t)=M_\beta^{-1}(M_*(t)).
\]

Then the time-changed process

\[
\widetilde X_\beta(t)=X_\beta(\theta_\beta(t))
\]

has exactly the target mean trajectory

\[
\mathbb E[N(\widetilde X_\beta(t))]=M_*(t)
\quad\text{for every }t\geq 0.
\]

Its calendar-time generator is theta_beta'(t) times the unit-baseline generator. Equivalently, it is the original local-interaction CTMC with a deterministic, beta-specific baseline hazard multiplier

\[
\lambda_{0,\beta}(t)
=
\theta_\beta'(t)
=
-\frac{\mu M_*(t)}
{M_\beta'(\theta_\beta(t))}
=
\frac{\mu M_*(t)}
{\mathbb E_\beta[
\sum_i X_i(\theta_\beta(t))
e^{\beta q_i(X(\theta_\beta(t)))}
]}.
\]

**Proof.** Strict monotonicity makes M_beta invertible. By definition,
M_beta(theta_beta(t))=M_*(t), which proves the mean identity. A deterministic time change of a continuous-time Markov chain multiplies its generator by the derivative theta_beta'(t). Differentiating the defining identity gives
M_beta'(theta_beta(t))*theta_beta'(t)=-mu*M_*(t), yielding the displayed positive rate multiplier. No realized state is used to set the rate: lambda_0,beta(t) is deterministic once the model law is fixed. QED.

For beta=0, M_0(s)=m_0 exp(-s), so theta_0(t)=mu*t and lambda_0,0(t)=mu. For beta not equal to zero, the calibrated baseline is generally time-varying and beta-specific.

This is a distribution-level calibration of the first moment. It does not match pathwise counts, variance, the full count distribution, or any first-passage functional.

## 4. Exact two-node counterexample

Consider the graph consisting of a single edge, conditional on both cells being alive immediately after the initial postoperative-loss step. Write a=exp(beta). In operational time:

- With two live cells, either cell can fail at rate one, so the transition 2 -> 1 has rate 2.
- With one live cell, its only neighbor is lost, so the transition 1 -> 0 has rate a.

The exact state probabilities are

\[
P_2(s)=e^{-2s},
\]

\[
P_1(s)=
\frac{2(e^{-2s}-e^{-as})}{a-2}
\quad (a\ne 2),
\]

\[
P_0(s)=1-P_1(s)-P_2(s).
\]

At a=2, the continuous limit is P_1(s)=2s e^{-2s}. The mean is

\[
M_\beta(s)=2P_2(s)+P_1(s).
\]

The matched operational clock is the unique solution of

\[
M_\beta(\theta_\beta(t))=2e^{-\mu t}.
\]

The first-passage CDF to at most one live cell (the first death) is

\[
F_1^\beta(t)=1-P_2(\theta_\beta(t)),
\]

whereas the extinction CDF (the first passage to zero live cells) is

\[
F_0^\beta(t)=P_0(\theta_\beta(t)).
\]

The small-time expansion of the operational mean is

\[
M_\beta(s)=2-2s+(2-a)s^2+O(s^3).
\]

Inverting against 2 exp(-mu*t) gives

\[
\theta_\beta(t)
=
\mu t+\frac{1-a}{2}\mu^2t^2+O(t^3).
\]

Consequently,

\[
F_1^\beta(t)
=
2\mu t-(1+a)\mu^2t^2+O(t^3),
\]

\[
F_0^\beta(t)
=
a\mu^2t^2+O(t^3).
\]

For the independent reference (beta=0, a=1),

\[
F_1^0(t)=2\mu t-2\mu^2t^2+O(t^3),
\qquad
F_0^0(t)=\mu^2t^2+O(t^3).
\]

Therefore,

\[
F_1^\beta(t)-F_1^0(t)
=
(1-e^\beta)\mu^2t^2+O(t^3),
\]

\[
F_0^\beta(t)-F_0^0(t)
=
(e^\beta-1)\mu^2t^2+O(t^3).
\]

For positive beta, the first-death probability is lower at sufficiently early times, but the extinction probability is higher. For negative beta, the signs reverse. Thus even exact matching of the entire mean trajectory does not identify either first-passage distribution; moreover, the direction depends on the attachment threshold.

The variance also differs. Since E[N^2]=M_*(t)+2P_2(theta_beta(t)),

\[
\operatorname{Var}_\beta(N(t))-
\operatorname{Var}_0(N(t))
=
2(e^\beta-1)\mu^2t^2+O(t^3).
\]

This two-node construction is an exact mathematical witness, not a claim that a two-cell graph is a biological tissue model.

## 5. 600-cell computational design

The new runner uses the existing 600-node periodic degree-six lattice and the existing reference parameters:

- 600 graph vertices;
- postoperative loss fraction 0.211;
- reference effective net-loss rate 0.0064 per month;
- beta in {-1.0, -0.5, 0, 0.5, 1.0, 1.5};
- scenario boundaries 700, 500, and 400 cells/mm^2.

For each nonzero beta:

1. Simulate an independent calibration sample in operational time with unit baseline hazard.
2. Estimate M_beta(s) on a dense operational-time grid.
3. Normalize the empirical curve at s=0 to the known initial expectation m_0, removing only initial-binomial Monte Carlo noise.
4. Invert the estimated mean curve against M_*(t) to obtain theta_beta(t).
5. Simulate a separate validation sample at the mapped operational observation times.
6. Evaluate validation mean residuals and threshold first-passage CDFs. Wilson intervals are reported for the latter.

For beta=0, the analytic independent mean curve is used rather than an estimated calibration curve. The calibration and validation samples have separate deterministic seeds.

At the population level the unit-baseline simulation is mathematically equivalent to a calendar-time CTMC with the deterministic multiplier lambda_0,beta(t)=theta_beta'(t). An empirical inverse can have jumps at flat calibration levels and is not necessarily differentiable there. The runner estimates theta from a calibration sample and holds that clock fixed when validating. Thus the finite Monte Carlo output is approximate even though the population-level proposition is exact.

## 6. Numerical result summary

Two independent runs used 5,000 calibration trajectories per interacting beta and 10,000 separate validation trajectories per beta. Across all beta values, the largest absolute validation mean residual was 0.522 cells; the largest combined calibration/validation standardized residual was 2.679. All validation trajectories crossed all three scenario boundaries by 360 months.

Under full-trajectory mean matching, the 500-cells/mm² median first-passage time varies by only 0.57 months across beta, but the p10–p90 width increases from 29.24 months at beta=-1 to 48.59 months at beta=+1.5. The corresponding width increases are 69.3% for the 700 boundary and 64.4% for the 400 boundary. See ../results/full_trajectory_mean_matching.md for the complete tables, CDF comparisons, baseline schedules, reproducible commands, and uncertainty qualifications.

## 7. Interpretation and guardrails

- The new extension is stronger than month-60 endpoint matching, but it is not a patient-level fit.
- The beta-specific baseline schedule is constructed from the model's own mean curve. It is a controlled comparison device, not a clinically estimated hazard schedule.
- Equal means do not imply equal variances, dependence structure, terminal-count distributions, or first-passage laws.
- The 400–700 cells/mm^2 boundaries remain scenario boundaries, not deterministic graft-failure thresholds.
- The graph is synthetic. No OSF-derived patient image or longitudinal clinical event data are used.
- The two-node theorem proves non-identification in a minimal exact example; the 600-node simulation measures its practical magnitude under the project's chosen graph and sensitivity parameters.

The original constant-baseline, month-60-calibrated v0.4 experiment is retained as a separate baseline analysis. The full-trajectory extension does not overwrite or reinterpret its published numerical outputs.
