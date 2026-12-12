import numpy as np
import pytest

from corneal_ctmc.mean_matching import (
    MeanMatchedClock,
    two_node_mean_matched_summary,
    two_node_probabilities,
)


def test_independent_two_node_clock_is_linear_and_binomial():
    mu = 0.37
    times = np.array([0.0, 0.1, 0.5, 1.0, 2.0])
    summary = two_node_mean_matched_summary(0.0, mu, times)
    survival = np.exp(-mu * times)
    assert np.allclose(summary["operational_time"], mu * times, atol=1e-11)
    assert np.allclose(summary["mean_count"], 2.0 * survival, atol=1e-11)
    assert np.allclose(summary["probability_two"], survival**2, atol=1e-11)
    assert np.allclose(summary["probability_one"], 2.0 * survival * (1.0 - survival), atol=1e-11)
    assert np.allclose(summary["probability_zero"], (1.0 - survival) ** 2, atol=1e-11)
    assert np.allclose(summary["baseline_rate"], mu, atol=1e-11)


@pytest.mark.parametrize("beta", [-1.0, -0.4, 0.4, 1.0, np.log(2.0)])
def test_two_node_mean_is_matched_for_nonzero_interaction(beta):
    mu = 0.8
    times = np.array([0.0, 0.01, 0.1, 0.5, 1.0, 2.0])
    summary = two_node_mean_matched_summary(beta, mu, times)
    target = 2.0 * np.exp(-mu * times)
    assert np.allclose(summary["mean_count"], target, rtol=2e-11, atol=2e-12)
    assert np.all(np.asarray(summary["baseline_rate"]) > 0.0)


@pytest.mark.parametrize("beta", [-1.0, 1.0])
def test_full_mean_matching_does_not_match_first_passage(beta):
    mu = 0.8
    t = 0.01
    summary = two_node_mean_matched_summary(beta, mu, t)
    independent = two_node_mean_matched_summary(0.0, mu, t)
    amplification = np.exp(beta)

    first_death_scaled = (
        summary["first_death_cdf"] - independent["first_death_cdf"]
    ) / (t**2)
    extinction_scaled = (
        summary["extinction_cdf"] - independent["extinction_cdf"]
    ) / (t**2)
    assert np.sign(first_death_scaled) == np.sign(1.0 - amplification)
    assert np.sign(extinction_scaled) == np.sign(amplification - 1.0)
    assert np.isclose(first_death_scaled, (1.0 - amplification) * mu**2, rtol=0.04)
    assert np.isclose(extinction_scaled, (amplification - 1.0) * mu**2, rtol=0.04)


def test_exact_two_node_probabilities_sum_to_one():
    for beta in (-1.0, 0.0, np.log(2.0), 1.5):
        p0, p1, p2 = two_node_probabilities(beta, np.linspace(0.0, 10.0, 101))
        assert np.all(p0 >= 0.0)
        assert np.all(p1 >= 0.0)
        assert np.all(p2 >= 0.0)
        assert np.allclose(p0 + p1 + p2, 1.0, atol=1e-12)


def test_empirical_clock_inverts_a_known_exponential_mean_curve():
    mu = 0.0064
    beta_clock = 0.73
    initial_mean = 473.4
    s = np.linspace(0.0, 8.0, 80001)
    mean = initial_mean * np.exp(-beta_clock * s)
    clock = MeanMatchedClock(s, mean, initial_mean, mu)
    t = np.array([0.0, 60.0, 120.0, 240.0, 360.0])
    expected_s = (mu / beta_clock) * t
    assert np.allclose(clock.operational_time(t), expected_s, atol=2e-7)
    assert np.allclose(clock.calendar_time(expected_s), t, atol=2e-6)
    assert np.allclose(clock.baseline_rate(np.linspace(0.0, 360.0, 361)), mu / beta_clock, atol=2e-7)


def test_empirical_clock_rejects_nonmonotone_or_uncovered_targets():
    s = np.linspace(0.0, 2.0, 5)
    with pytest.raises(ValueError):
        MeanMatchedClock(s, np.array([10.0, 8.0, 8.5, 4.0, 2.0]), 10.0, 0.1)
    clock = MeanMatchedClock(s, 10.0 * np.exp(-s), 10.0, 0.1)
    with pytest.raises(ValueError):
        clock.operational_time(100.0)


def test_empirical_clock_round_trips_passage_times_and_preserves_unobserved_paths():
    s = np.linspace(0.0, 5.0, 501)
    initial_mean = 100.0
    mu = 0.1
    mean = initial_mean * np.exp(-0.4 * s)
    clock = MeanMatchedClock(s, mean, initial_mean, mu)
    calendar = np.array([0.5, 1.0, 2.0])
    operational = clock.operational_time(calendar)
    recovered = clock.first_passage_calendar_times(
        np.array([operational[0], np.nan, operational[2]])
    )
    assert np.allclose(recovered[[0, 2]], calendar[[0, 2]], atol=1e-9)
    assert np.isnan(recovered[1])


def test_empirical_clock_collapses_mean_plateaus_monotonically():
    s = np.array([0.0, 1.0, 2.0, 3.0, 4.0])
    mean = np.array([10.0, 8.0, 8.0, 4.0, 0.0])
    clock = MeanMatchedClock(s, mean, 10.0, 0.1)
    mapped = clock.operational_time(np.array([0.0, -np.log(0.8) / 0.1, 5.0]))
    assert np.all(np.diff(mapped) >= 0.0)
    assert mapped[1] == 2.0

def test_plateau_inverse_interpolates_original_segments():
    s = np.arange(5.0)
    m = np.array([10., 8., 8., 4., 0.])
    clock = MeanMatchedClock(s, m, 10., .1)
    targets = np.array([9.5, 9., 8., 7., 6., 4., 1.])
    times = -np.log(targets / 10.) / .1
    mapped = clock.operational_time(times)
    assert np.allclose(clock.mean_at_operational_time(mapped), targets, atol=1e-12)
    assert np.allclose(mapped, [.25, .5, 2., 2.25, 2.5, 3., 3.75])
    assert np.all(np.diff(mapped) >= 0)


def test_initial_and_terminal_plateaus_preserve_anchor_and_mean():
    clock = MeanMatchedClock(np.arange(6.), np.array([10., 10., 8., 4., 4., 4.]), 10., .1)
    assert clock.operational_time(0.) == 0.
    targets = np.array([9., 6., 4.])
    t = -np.log(targets / 10.) / .1
    mapped = clock.operational_time(t)
    assert np.allclose(clock.mean_at_operational_time(mapped), targets, atol=1e-12)
    assert np.allclose(mapped, [1.5, 2.5, 5.])


def test_dense_plateau_curve_roundtrip_mean():
    clock = MeanMatchedClock(np.arange(7.), np.array([10., 9., 9., 6., 6., 2., 0.]), 10., .1)
    times = np.linspace(0., 40., 1001)
    mapped = clock.operational_time(times)
    assert np.all(np.diff(mapped) >= 0)
    assert np.allclose(clock.mean_at_operational_time(mapped), clock.target_mean(times), atol=1e-12)
