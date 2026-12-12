# Graph-uniform factorial-moment bounds and endpoint polarization

**Status:** theorem development and finite-state numerical audit; not yet incorporated into the manuscript.
**Scope:** the finite graph pure-death CTMC already implemented in src/corneal_ctmc/model.py.
**Purpose:** strengthen the two-vertex witness without claiming a universal ordering of every interior first-passage threshold.

## 1. Model and notation

Let \(G=(V,E)\) be a finite, simple, undirected graph with \(n=|V|\). A configuration is
\(\eta\in\{0,1\}^{V}\), where \(\eta_i=1\) denotes a surviving cell. For a vertex of positive degree, set
\[
q_i(\eta)=\frac{1}{d_i}\sum_{j\sim i}(1-\eta_j);
\]
for an isolated vertex set \(q_i(\eta)=0\). Thus \(q_i\in[0,1]\).

In operational time \(s\), the process has generator
\[
\mathcal L_\beta f(\eta)
=\sum_{i\in V}\eta_i e^{\beta q_i(\eta)}
\bigl[f(\eta-\mathbf e_i)-f(\eta)\bigr].
\]
Write
\[
N(\eta)=\sum_i\eta_i,\qquad
H_\beta(\eta)=\sum_i\eta_i e^{\beta q_i(\eta)}.
\]
The total jump rate is \(H_\beta\). Define
\[
a_-(\beta)=e^{\min(0,\beta)},\qquad
a_+(\beta)=e^{\max(0,\beta)}.
\]
Since \(q_i\in[0,1]\),
\[
a_-N(\eta)\le H_\beta(\eta)\le a_+N(\eta). \tag{1}
\]

Assume the initial law has \(m_0=\mathbb E[N(X(0))]>0\). Let
\(M_\beta(s)=\mathbb E[N(X(s))]\), and choose the unique deterministic
increasing clock \(\theta_\beta\) satisfying
\[
M_\beta(\theta_\beta(t))=m(t):=m_0e^{-\mu t},\qquad \mu>0. \tag{2}
\]
The calendar-time process is \(\widetilde X(t)=X(\theta_\beta(t))\).

For a nonnegative integer \(r\), write
\((r)_k=r(r-1)\cdots(r-k+1)\), with \((r)_0=1\) and
\((r)_k=0\) for \(k>r\).

## 2. Theorem A: all-order factorial-moment identity and bounds

**Theorem A (graph-uniform factorial-moment bounds).** For every finite graph,
every real \(\beta\), every initial distribution with \(m_0>0\), and every
\(k\in\{1,\ldots,n\}\), define
\[
F_k(t)=\mathbb E[(N(\widetilde X(t)))_k].
\]
The clock in (2) exists uniquely for every finite \(t\ge0\). Whenever
\(F_k(t)>0\), define
\[
R_k(t)=
\frac{m(t)\,
\mathbb E\!\left[(N-1)_{k-1}H_\beta(\widetilde X(t))\right]}
{\mathbb E[H_\beta(\widetilde X(t))]\,F_k(t)}.
\]
Then
\[
F_k'(t)=-k\mu R_k(t)F_k(t),\qquad
e^{-|\beta|}\le R_k(t)\le e^{|\beta|}. \tag{3}
\]
Consequently, if \(F_k(0)>0\),
\[
F_k(0)e^{-k\mu e^{|\beta|}t}
\le F_k(t)\le
F_k(0)e^{-k\mu e^{-|\beta|}t}. \tag{4}
\]
If \(F_k(0)=0\), then \(F_k(t)=0\) for all \(t\). For \(k=1\),
\(R_1(t)=1\) and \(F_1(t)=m_0e^{-\mu t}\) exactly.

**Proof.** Applying the generator to \(N\) gives
\[
M_\beta'(s)=-\mathbb E[H_\beta(X(s))].
\]
By (1),
\[
-a_+M_\beta(s)\le M_\beta'(s)\le-a_-M_\beta(s).
\]
The finite-state chain has no births, every live vertex has a strictly
positive death rate, and the total rate is bounded above by \(a_+n\).
If the initial state has at least one survivor, the probability of no jump
over any finite interval is positive. Hence \(M_\beta(s)>0\) at finite
\(s\), \(M_\beta\) is strictly decreasing, and absorption at the all-dead
state occurs almost surely as \(s\to\infty\). Thus \(M_\beta\) decreases
continuously from \(m_0\) to zero and (2) defines a unique clock.

Differentiating (2) yields
\[
\theta_\beta'(t)
=\frac{\mu m(t)}{\mathbb E[H_\beta(\widetilde X(t))]}>0. \tag{5}
\]
For \(g_k(r)=(r)_k\), the one-step identity
\[
g_k(r-1)-g_k(r)=-k(r-1)_{k-1},\qquad r\ge1,
\]
gives
\[
\mathcal L_\beta g_k(N)
=-k(N-1)_{k-1}H_\beta.
\]
The time-changed generator is \(\theta_\beta'(t)\mathcal L_\beta\).
Dynkin's formula (the state space is finite) and (5) therefore give
\[
F_k'(t)=
-k\mu m(t)
\frac{\mathbb E[(N-1)_{k-1}H_\beta]}
{\mathbb E[H_\beta]}.
\]
Since \(N(N-1)_{k-1}=(N)_k\) and (1) holds pointwise,
\[
a_-F_k(t)\le
\mathbb E[(N-1)_{k-1}H_\beta]
\le a_+F_k(t),
\]
while
\(a_-m(t)\le\mathbb E[H_\beta]\le a_+m(t)\).
Taking ratios proves (3), because \(a_+/a_-=e^{|\beta|}\).
Integrating the differential inequality proves (4). For \(k=1\), the
numerator in \(R_1\) is \(\mathbb E H_\beta\), so \(R_1=1\). \(\square\)

### Corollary A1: the independent benchmark

At \(\beta=0\), \(H_0=N\), so every inequality in (4) collapses to
\[
F_k(t)=F_k(0)e^{-k\mu t}.
\]
This is exactly independent thinning of the initial survivor set with
retention probability \(e^{-\mu t}\). If the initial indicators are iid
Bernoulli(\(p_0\)), then
\[
N(t)\sim\operatorname{Binomial}(n,p_0e^{-\mu t}).
\]

### Corollary A2: exact reconstruction from the factorial moments

For any finite \(n\), the count probability generating function satisfies
\[
\mathbb E[z^{N(t)}]
=\sum_{k=0}^{n}\frac{F_k(t)}{k!}(z-1)^k,
\]
where \(F_0(t)=1\). Therefore
\[
\mathbb P(N(t)=j)
=\frac{1}{j!}\sum_{k=j}^{n}
\frac{(-1)^{k-j}}{(k-j)!}F_k(t). \tag{6}
\]
Thus the full collection of factorial-moment trajectories determines
the complete count distribution and every count-threshold first-passage
CDF. Formula (6) is an exact finite identity; direct numerical inversion
for large \(n\) can be ill-conditioned because of alternating cancellation.

**Interpretation.** Mean matching fixes only \(F_1\). The remaining
factorial moments have graph- and interaction-dependent effective decay
factors \(R_k\), bounded in (3). This gives an all-orders description of
the distributional degrees of freedom left unidentified by a matched
mean. The bounds are deliberately graph-uniform; they do not assert that
\(F_k^\beta\) is always above or below its independent counterpart.

### Corollary A3: exact variance evolution

Let \(V(t)=\operatorname{Var}(N(\widetilde X(t)))\), and evaluate the
covariance and expectation below under the mean-matched law. Then
\[
V'(t)=\mu m(t)\left[
1-2\frac{\operatorname{Cov}(N,H_\beta(\widetilde X(t)))}
{\mathbb E[H_\beta(\widetilde X(t))]}
\right]. \tag{5a}
\]
Indeed, \(V=F_2+m-m^2\), while Theorem A gives
\(F_2'=-2\mu m\mathbb E[(N-1)H_\beta]/\mathbb E[H_\beta]\)
and \(m'=-\mu m\). Using
\[
\mathbb E[(N-1)H_\beta]
= (m-1)\mathbb E[H_\beta]+\operatorname{Cov}(N,H_\beta)
\]
gives (5a). At \(\beta=0\), \(H_0=N\), so
\[
V'=\mu m-2\mu V,
\]
the independent-thinning variance equation. For nonzero beta, the
covariance between the survivor count and total hazard is the exact term
through which the spatial configuration changes the variance despite an
identical mean.

## 3. Theorem B: association, convex order, and endpoint first passage

The next result uses a different argument and has narrower assumptions.

**Theorem B (endpoint polarization on vertex-transitive graphs).**
Assume:
1. \(G\) is finite and vertex-transitive;
2. \(\beta\ge0\);
3. the initial indicators \((X_i(0))_{i\in V}\) are iid Bernoulli(\(p_0\)).

Under the mean-matched clock (2), let \(p(t)=p_0e^{-\mu t}\). Then, for
all \(t\ge0\),
\[
\operatorname{Var}_\beta(N(t))
\ge np(t)(1-p(t))
=\operatorname{Var}(N_{\rm ind}(t)), \tag{7}
\]
\[
\mathbb P_\beta(N(t)=0)\ge(1-p(t))^n
=\mathbb P(N_{\rm ind}(t)=0), \tag{8}
\]
and
\[
\mathbb P_\beta(N(t)=n)\ge p(t)^n
=\mathbb P(N_{\rm ind}(t)=n). \tag{9}
\]
Equivalently, for \(T_r=\inf\{t\ge0:N(t)\le r\}\),
\[
\mathbb P_\beta(T_0\le t)\ge\mathbb P(T_0^{\rm ind}\le t),
\qquad
\mathbb P_\beta(T_{n-1}\le t)\le
\mathbb P(T_{n-1}^{\rm ind}\le t). \tag{10}
\]
No ordering is asserted here for intermediate thresholds
\(1\le r\le n-2\).

**Proof.** Order configurations coordinatewise with \(0<1\). For
\(\eta\le\xi\) with \(\eta_i=\xi_i=1\), the number of dead neighbors of
\(i\) in \(\eta\) is at least that in \(\xi\). Thus
\(q_i(\eta)\ge q_i(\xi)\). Since \(\beta\ge0\), the death rate
\(e^{\beta q_i(\eta)}\) is at least \(e^{\beta q_i(\xi)}\).
This is the attractiveness condition for a spin system with only
\(1\to0\) transitions. Harris's correlation theorem implies that
an attractive spin system preserves association; the iid initial law
is associated, so the law at every operational time is associated.
The deterministic time change only selects the operational time
\(s=\theta_\beta(t)\), and therefore preserves this property.

Vertex transitivity and the iid initial law imply permutation symmetry
of the one-site marginals. Since the matched mean is \(np(t)\),
\(\mathbb P(X_i(t)=1)=p(t)\) for every \(i\). Association gives
\(\operatorname{Cov}(X_i(t),X_j(t))\ge0\) for \(i\ne j\), proving
(7). It also gives positive correlation for intersections of decreasing
events and for intersections of increasing events. Hence
\[
\mathbb P(X_i(t)=0\ \forall i)
\ge\prod_i\mathbb P(X_i(t)=0)=(1-p(t))^n,
\]
and
\[
\mathbb P(X_i(t)=1\ \forall i)
\ge\prod_i\mathbb P(X_i(t)=1)=p(t)^n.
\]
The independent reference has iid Bernoulli(\(p(t)\)) survivors, so
(8) and (9) follow. Because the count is non-increasing, the events
\(\{T_0\le t\}\) and \(\{T_{n-1}\le t\}\) are respectively
\(\{N(t)=0\}\) and \(\{N(t)\le n-1\}\); the latter is the complement
of \(\{N(t)=n\}\). This proves (10). \(\square\)

### General association and convex-order corollary for irregular graphs

The association part of the proof does not require vertex transitivity or
identical initial survival probabilities. For any finite graph, any
\(\beta\ge0\), and any independent (possibly non-identically distributed)
Bernoulli initial indicators, let
\(p_i(t)=\mathbb P(X_i(t)=1)\). The law of the survivor vector remains
associated. In particular,
\[
\operatorname{Var}(N(t))\ge\sum_i p_i(t)(1-p_i(t)),
\]
\[
\mathbb P(N(t)=0)\ge\prod_i(1-p_i(t)),\qquad
\mathbb P(N(t)=n)\ge\prod_i p_i(t).
\]

A stronger distributional comparison follows from the classical
association-to-supermodular-order theorem of Christofides and Vaggelatou
(2004). Let \(Y_i(t)\) be independent Bernoulli variables with
\(\mathbb P(Y_i(t)=1)=p_i(t)\), and let
\(N_{\mathrm{PB}}(t)=\sum_iY_i(t)\), the Poisson-binomial count with the
same site-specific marginals. Association implies that the survivor vector
is larger than its independent marginal copy in supermodular order.
For every increasing convex function \(\phi\), the composition
\(x\mapsto\phi(\sum_i x_i)\) is supermodular. Thus the interacting
count is larger in increasing-convex order; since the two counts have the
same mean,
\[
N(t)\succeq_{\mathrm{cx}}N_{\mathrm{PB}}(t). \tag{11}
\]
Here \(\succeq_{\mathrm{cx}}\) denotes the usual convex order: the
interacting count has at least as large an expectation for every convex
function. In particular, for every real threshold \(r\),
\[
\mathbb E[(r-N(t))_+]\ge
\mathbb E[(r-N_{\mathrm{PB}}(t))_+],
\]
and
\[
\mathbb E[(N(t)-r)_+]\ge
\mathbb E[(N_{\mathrm{PB}}(t)-r)_+].
\]
Thus positive neighbor amplification increases expected shortfall below
any count threshold, as well as upper-tail stop-loss risk, relative to
independent cells with the same site-level survival probabilities.

This has a direct first-passage interpretation. Let \(U_i\) be
independent Uniform(0,1) variables and set
\(Y_i(s)=\mathbf 1\{U_i\le p_i(s)\}\). Since each \(p_i(s)\) is
non-increasing, the independent marginal-copy process
\(N_{\mathrm{PB}}(s)=\sum_iY_i(s)\) also has non-increasing paths and the
required site-specific marginal survival curves. Define
\(T_j=\inf\{s\ge0:N(s)\le j\}\), and
\(T_j^{\mathrm{PB}}=\inf\{s\ge0:N_{\mathrm{PB}}(s)\le j\}\).
For every integer
\(r\in\{1,\ldots,n\}\),
\[
(r-N(t))_+=\sum_{j=0}^{r-1}\mathbf 1\{N(t)\le j\},
\]
so
\[
\sum_{j=0}^{r-1}\mathbb P(T_j\le t)
\ge
\sum_{j=0}^{r-1}\mathbb P(T_j^{\mathrm{PB}}\le t). \tag{12}
\]
This is an integrated first-passage CDF inequality across all lower
thresholds up to \(r-1\). It is stronger than a variance comparison but
does not imply an ordering for each individual threshold CDF.

On a vertex-transitive graph with iid initial survival, all \(p_i(t)\)
are equal to \(p(t)=p_0e^{-\mu t}\), so
\(N_{\mathrm{PB}}(t)\sim\operatorname{Binomial}(n,p(t))\). Therefore
Theorem B's count is larger in convex order than the homogeneous
independent benchmark. Vertex transitivity is needed for this binomial
specialization, not for the Poisson-binomial comparison (11).

Convex order is stronger than a variance comparison, but it does **not**
order the pointwise CDF \(\mathbb P(N(t)\le r)\) at every intermediate
threshold. The exact six-cycle example below has an interior-threshold
CDF difference that changes sign over time; this is fully consistent
with convex order.

### Why the assumptions matter

- **Vertex transitivity** makes all marginal survival probabilities equal.
  On an irregular graph, the general comparison is with the Poisson-binomial
  law having the same site-specific marginals, not necessarily a homogeneous
  binomial law determined by the total mean.
- **The sign restriction \(\beta\ge0\)** is essential to this attractiveness
  argument. The theorem says nothing corresponding for \(\beta<0\).
- **The independent product initial condition** supplies association; identical
  initial marginals plus vertex transitivity supply symmetry. An arbitrary
  dependent spatially structured postoperative-loss pattern is not covered.
- **Interior thresholds are not ordered by this theorem.** Exact finite-state
  experiments below exhibit time-dependent sign changes for an interior
  threshold even on a cycle.

The inequalities are weak; strictness is not claimed without additional
conditions. The convex-order result is a comparison with the independent
marginal copy; it is not a pointwise ordering of intermediate-threshold
first-passage CDFs.

## 4. Exact finite-state validation design

The script validate_graph_moment_theorems.py constructs the full \(2^n\)-state
generator and evaluates its matrix exponential using sparse
expm_multiply. This is not Gillespie Monte Carlo. It provides a
deterministic finite-state check independent of the production simulator.

The validation set includes paths, cycles, stars, complete graphs, a
cycle with a chord, and a \(3\times3\) periodic triangular/hexagonal torus.
For each graph and each \(\beta\in\{-1,0,0.75,1.5\}\), it:
1. constructs the exact operational-time generator;
2. solves for the operational time matching the target mean at calendar
   times 0, 1, 60, 180, and 360 months;
3. checks the mean identity and every factorial-moment bound (4);
4. checks pairwise association and convex-order stop-loss inequalities
   against the matched Poisson-binomial law for \(\beta\ge0\);
5. on the vertex-transitive graphs, checks equal marginals, the binomial
   variance and endpoint probability bounds (7)–(9);
6. records count-CDF differences at every threshold, without assuming
   their signs.

The numerical audit is a verification of the implementation and of
finite examples, not a substitute for the proofs above. The script writes
machine-readable CSV and JSON outputs under theory/results/.

## 5. Literature positioning and novelty discipline

The time-change construction is not claimed as a new general Markov-process
principle. Blumenthal, Getoor, and McKean (1962) established a broad
relationship between Markov processes and time changes under matching
hitting-distribution conditions. Our clock is a more specific deterministic
population-mean calibration, and it does not make the full transition
functions or hitting distributions equal.

The association input in Theorem B is classical, not new: Harris (1977)
proved preservation of association for attractive Markov processes;
Liggett (2006) discusses the corresponding spin-system result. The
association-to-supermodular/convex-order implication is also classical
(Christofides & Vaggelatou, 2004). The candidate contribution is the
explicit verification of attractiveness for this neighbor-amplified
pure-death generator and the resulting mean-matched Poisson-binomial /
binomial convex-order comparison, expected-shortfall inequalities, and
endpoint hitting-event inequalities.

Theorem A is a generator-derived, graph-uniform hierarchy specialized to
the mean-matched local-loss process. Falling-factorial moment methods are
classical. The potential contribution is the explicit effective-rate
representation and interaction-dependent all-order bounds under a
population-level inverse-mean clock. A complete literature search is
still needed before describing either theorem as novel.

The corneal application should remain a motivating reduced model. Existing
corneal epithelial models already study spatially correlated cell removal
and renewal (Strinkovsky et al., 2021); they concern epithelium, not
endothelium. A 2026 GEOCEM research program explicitly targets
spatiotemporal stochastic geometry of the human corneal endothelium.
Accordingly, the paper must not claim to be the first spatial stochastic
model of corneal tissue or the first spatiotemporal model of the endothelium.
The defensible target is a mathematical study of what local dependence
can change in first-passage laws after exact first-moment matching.

## 6. References

1. Blumenthal, R. M., Getoor, R. K., & McKean, H. P. (1962).
   Markov processes with identical hitting distributions.
   *Illinois Journal of Mathematics*, 6(3), 402–420.
   https://doi.org/10.1215/ijm/1255632501
2. Harris, T. E. (1977). A correlation inequality for Markov processes in
   partially ordered state spaces. *The Annals of Probability*, 5(3),
   451–454. https://doi.org/10.1214/aop/1176995804
3. Liggett, T. M. (2006). Conditional association and spin systems.
   *ALEA*, 1, 1–19. https://arxiv.org/abs/math/0507392
4. Christofides, T. C., & Vaggelatou, E. (2004). A connection between
   supermodular ordering and positive/negative association.
   *Journal of Multivariate Analysis*, 88(1), 138–151.
   https://doi.org/10.1016/S0047-259X(03)00064-2
5. Strinkovsky, L., Havkin, E., Shalom-Feuerstein, R., & Savir, Y. (2021).
   Spatial correlations constrain cellular lifespan and pattern formation
   in corneal epithelium homeostasis. *eLife*, 10, e56404.
   https://doi.org/10.7554/eLife.56404
6. GEOCEM (2026). Spatio-temporal stochastic modelling of the human corneal
   endothelium. Research-program description, École des Mines de Saint-Étienne.
   https://emploi.abg.asso.fr/en/candidatOffres/show/id_offre/141044

## 7. Manuscript integration gates

Before merging this development into the course report or a publication
submission:
- independently check the attractiveness convention against a standard
  spin-system reference;
- have a second reviewer re-derive both theorems without reading these proofs;
- verify the exact finite-state code against a separately written generator;
- decide whether Theorem A or Theorem B is the principal result after a
  full literature review;
- state clearly that the Poisson-binomial convex-order result requires an
  independent product initial law and beta >= 0, while the homogeneous
  binomial specialization additionally requires vertex transitivity and
  identical initial marginals; it does not order intermediate-threshold CDFs;
- keep the empirical OSF morphology analysis separate: it is cross-sectional
  and does not estimate beta or longitudinal loss.
