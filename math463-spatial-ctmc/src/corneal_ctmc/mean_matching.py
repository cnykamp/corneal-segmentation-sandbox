"""Deterministic time changes for full-trajectory mean matching.

A base spatial CTMC is simulated in operational time s with unit baseline
hazard. Its population mean m_beta(s) is inverted against a reference mean
curve m_*(t). The resulting deterministic clock s_beta(t) makes the
time-changed process have E[N(t)] = m_*(t) at every calendar time.

This is a model-comparison calibration, not a fit to patient-level data.
"""
from __future__ import annotations

from dataclasses import dataclass
import math

import numpy as np


@dataclass
class MeanMatchedClock:
    """Empirical deterministic clock mapping calendar time to operational time.

    Parameters
    ----------
    operational_times:
        Strictly increasing grid in the unit-baseline operational clock.
    mean_counts:
        Non-increasing estimate of E[N(s)] on that grid. The first entry must
        equal initial_mean; the experiment runner sets it to the known
        expectation after the independent postoperative-loss step.
    initial_mean:
        Theoretical expected cell count at calendar time zero.
    reference_hazard_per_month:
        Hazard mu in the target curve m_*(t) = initial_mean * exp(-mu*t).

    Invert the original piecewise-linear mean curve segment by segment.
    At an exact interior plateau level choose its right endpoint; at calendar
    time zero preserve the initial operational time zero. A plateau can
    therefore induce a jump in the empirical inverse, unlike the strictly
    decreasing population mean curve. Rate estimates are grid diagnostics,
    not derivatives at such jumps.
    """

    operational_times: np.ndarray
    mean_counts: np.ndarray
    initial_mean: float
    reference_hazard_per_month: float

    def __post_init__(self) -> None:
        s = np.asarray(self.operational_times, dtype=float).copy()
        m = np.asarray(self.mean_counts, dtype=float).copy()
        if s.ndim != 1 or m.ndim != 1 or s.size != m.size or s.size < 2:
            raise ValueError("operational_times and mean_counts must be equal-length 1D arrays.")
        if not np.all(np.isfinite(s)) or not np.all(np.isfinite(m)):
            raise ValueError("The calibration curve must contain only finite values.")
        if abs(float(s[0])) > 1e-12 or np.any(np.diff(s) <= 0.0):
            raise ValueError("operational_times must start at zero and increase strictly.")
        if np.any(m < -1e-10) or np.any(np.diff(m) > 1e-8):
            raise ValueError("mean_counts must be nonnegative and non-increasing.")
        if not math.isfinite(self.initial_mean) or self.initial_mean <= 0.0:
            raise ValueError("initial_mean must be positive and finite.")
        if not math.isfinite(self.reference_hazard_per_month) or self.reference_hazard_per_month <= 0.0:
            raise ValueError("reference_hazard_per_month must be positive and finite.")
        if not math.isclose(float(m[0]), float(self.initial_mean), rel_tol=1e-6, abs_tol=1e-6):
            raise ValueError("mean_counts[0] must equal initial_mean.")
        m[0] = float(self.initial_mean)
        s[0] = 0.0
        if np.any(np.diff(m) > 1e-8):
            raise ValueError("Initial mean normalization must preserve monotonicity.")
        # Remove only roundoff-sized upward excursions / negative counts
        # admitted by the validation tolerances above.
        m = np.minimum.accumulate(np.maximum(m, 0.0))
        if m[-1] >= m[0]:
            raise ValueError("The sampled mean curve must decrease at least once.")

        self.operational_times = s
        self.mean_counts = m

    @property
    def max_operational_time(self) -> float:
        return float(self.operational_times[-1])

    @property
    def min_sampled_mean(self) -> float:
        return float(self.mean_counts[-1])

    def target_mean(self, calendar_times):
        """Reference expected count at calendar times."""
        t = np.asarray(calendar_times, dtype=float)
        if np.any(~np.isfinite(t)) or np.any(t < 0.0):
            raise ValueError("calendar_times must be finite and nonnegative.")
        result = self.initial_mean * np.exp(-self.reference_hazard_per_month * t)
        return float(result) if result.ndim == 0 else result

    def operational_time(self, calendar_times):
        """Return s_beta(t) such that the calibrated mean equals the target."""
        target = np.asarray(self.target_mean(calendar_times), dtype=float)
        tolerance = max(1e-9, self.initial_mean * 1e-10)
        if np.any(target > self.mean_counts[0] + tolerance):
            raise ValueError("Target mean exceeds the initial mean.")
        if np.any(target < self.mean_counts[-1] - tolerance):
            raise ValueError(
                "Target mean is below the sampled calibration range; extend s_max."
            )
        m = self.mean_counts
        s = self.operational_times
        target = np.clip(target, m[-1], m[0])
        # Find the last point with mean >= target. For a strict intermediate
        # target, interpolate between its two *original* adjacent samples.
        # At a plateau level, side="right" gives the plateau's right endpoint.
        i = np.searchsorted(-m, -target, side="right") - 1
        j = np.minimum(i + 1, len(m) - 1)
        denom = m[i] - m[j]
        fraction = np.divide(m[i] - target, denom,
                             out=np.zeros_like(target), where=denom > 0)
        result = s[i] + fraction * (s[j] - s[i])
        result = np.where(np.asarray(calendar_times) == 0, 0.0, result)
        return float(result) if np.ndim(result) == 0 else result

    def mean_at_operational_time(self, operational_times):
        """Interpolate the calibrated mean curve in operational time."""
        s = np.asarray(operational_times, dtype=float)
        if np.any(~np.isfinite(s)) or np.any(s < 0.0) or np.any(s > self.max_operational_time):
            raise ValueError("operational_times fall outside the sampled calibration grid.")
        result = np.interp(s, self.operational_times, self.mean_counts)
        return float(result) if np.ndim(result) == 0 else result

    def calendar_time(self, operational_times):
        """Map an operational time back to the mean-matched calendar clock."""
        mean = np.asarray(self.mean_at_operational_time(operational_times), dtype=float)
        result = np.full(mean.shape, np.inf, dtype=float)
        positive = mean > 0.0
        result[positive] = (
            -np.log(mean[positive] / self.initial_mean)
            / self.reference_hazard_per_month
        )
        return float(result) if result.ndim == 0 else result

    def first_passage_calendar_times(self, operational_passage_times):
        """Transform operational first-passage times; preserve unobserved NaNs."""
        tau = np.asarray(operational_passage_times, dtype=float)
        result = np.full(tau.shape, np.nan, dtype=float)
        finite = np.isfinite(tau)
        if np.any(finite):
            result[finite] = self.calendar_time(tau[finite])
        return float(result) if result.ndim == 0 else result

    def baseline_rate(self, calendar_times):
        """Estimate ds_beta/dt, the deterministic baseline hazard multiplier.

        Use a dense, strictly increasing calendar-time grid. This derivative is
        a numerical diagnostic; the time-change itself is defined by
        operational_time and does not require differentiating the curve.
        """
        t = np.asarray(calendar_times, dtype=float)
        if t.ndim != 1 or t.size < 2 or np.any(np.diff(t) <= 0.0):
            raise ValueError("calendar_times must be a strictly increasing 1D grid.")
        s = np.asarray(self.operational_time(t), dtype=float)
        edge_order = 2 if t.size >= 3 else 1
        rates = np.gradient(s, t, edge_order=edge_order)
        if np.any(rates < -1e-8):
            raise ArithmeticError("The estimated time-change is not nondecreasing.")
        return np.maximum(rates, 0.0)


def two_node_probabilities(beta: float, operational_time):
    """Exact state probabilities for the two-node edge graph.

    Both nodes are alive at s=0. A state with two live nodes jumps to one live
    node at rate 2; the remaining node then dies at rate exp(beta).
    Returns (P[N=0], P[N=1], P[N=2]).
    """
    s = np.asarray(operational_time, dtype=float)
    if np.any(~np.isfinite(s)) or np.any(s < 0.0):
        raise ValueError("operational_time must be finite and nonnegative.")
    amplification = math.exp(float(beta))
    p2 = np.exp(-2.0 * s)
    delta = amplification - 2.0
    if abs(delta) < 1e-8:
        p1 = 2.0 * s * p2
    else:
        # Stable form of 2*(exp(-2s)-exp(-a*s))/(a-2).
        p1 = 2.0 * p2 * (-np.expm1(-delta * s)) / delta
    p0 = 1.0 - p1 - p2
    # Suppress only floating-point excursions at the probability boundaries.
    p0 = np.maximum(p0, 0.0)
    p1 = np.maximum(p1, 0.0)
    p2 = np.maximum(p2, 0.0)
    return p0, p1, p2


def two_node_mean(beta: float, operational_time):
    """Exact expected survivor count for the two-node edge graph."""
    p0, p1, p2 = two_node_probabilities(beta, operational_time)
    return 2.0 * p2 + p1


def two_node_mean_matched_clock(beta: float, reference_hazard: float, calendar_times):
    """Solve m_beta(s_beta(t)) = 2 exp(-reference_hazard*t) by bisection."""
    t = np.asarray(calendar_times, dtype=float)
    if np.any(~np.isfinite(t)) or np.any(t < 0.0):
        raise ValueError("calendar_times must be finite and nonnegative.")
    if not math.isfinite(reference_hazard) or reference_hazard <= 0.0:
        raise ValueError("reference_hazard must be positive and finite.")

    target = 2.0 * np.exp(-reference_hazard * t)
    flat_target = target.reshape(-1)
    flat_times = t.reshape(-1)
    flat_result = np.zeros_like(flat_target)
    for index, value in enumerate(flat_target):
        if value >= 2.0 - 1e-14:
            flat_result[index] = 0.0
            continue
        lo = 0.0
        hi = max(1.0, reference_hazard * float(flat_times[index]) + 1.0)
        while two_node_mean(beta, hi) > value:
            hi *= 2.0
            if hi > 1e6:
                raise ArithmeticError("Failed to bracket the mean-matching clock.")
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            if two_node_mean(beta, mid) > value:
                lo = mid
            else:
                hi = mid
        flat_result[index] = 0.5 * (lo + hi)
    result = flat_result.reshape(target.shape)
    return float(result) if result.ndim == 0 else result


def two_node_mean_matched_summary(beta: float, reference_hazard: float, calendar_times):
    """Exact two-node mean, time-change rate, and first-passage CDFs."""
    s = two_node_mean_matched_clock(beta, reference_hazard, calendar_times)
    p0, p1, p2 = two_node_probabilities(beta, s)
    mean = 2.0 * p2 + p1
    amplification = math.exp(float(beta))
    baseline_rate = reference_hazard * mean / (2.0 * p2 + amplification * p1)
    return {
        "operational_time": s,
        "baseline_rate": baseline_rate,
        "mean_count": mean,
        "probability_zero": p0,
        "probability_one": p1,
        "probability_two": p2,
        "first_death_cdf": 1.0 - p2,
        "extinction_cdf": p0,
    }
