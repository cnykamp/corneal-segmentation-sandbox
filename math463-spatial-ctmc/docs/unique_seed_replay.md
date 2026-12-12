# Full-scale unique-seed replication — 2026-12-12

This is the primary numerical evidence for the updated MATH 463 manuscript.
Earlier endpoint-matched results and the with-replacement full-trajectory
runs are historical comparison evidence; their files remain unchanged.

## Defect, repair, and scope

The earlier full-trajectory runner allocated positive 31-bit seeds with
replacement, resulting in 12 same-role repeats among 340,000 draws across
170,000 trajectories. No complete initial/event seed pair was repeated.

The replacement constructs one PCG64 plan using master seed 2026121401 and
samples 340,000 distinct integers from [1, 2^31-2] without replacement. The
plan is sliced into two slots and 22 batches (two replications, five nonzero
calibration settings and six validation settings per replication), then
into explicit initial/event seed pairs. The full-trajectory runner requires
an explicit plan slot or explicit legacy mode. The simulator rejects
duplicate, malformed, and out-of-range explicit seed pairs. The aggregator
rejects duplicate slots, mixed allocation modes, inconsistent metadata, and
unreconstructable plan hashes. Historical callers of simulate_many without
an explicit plan retain the previous allocation for backward compatibility.

This eliminates exact seed reuse across all batches and generator roles in
the new planned experiment. It does not prove statistical independence or
non-overlap of the pseudorandom streams. No claim of global seed uniqueness
is made across different plans or historical experiments.

Plan SHA-256 (little-endian int64 ordered seed pairs):
086f619aab0f75ff0b645920bc05c0313d410eb8f52ca958e8352f555e11dda8

NumPy version used: 2.5.5. The two run labels are 2026121401 and 2026121402;
the actual shared seed-plan master is 2026121401 for both. The labels are
not independent master seeds in planned mode.

## Reproduction

Run from math463-spatial-ctmc with the existing project dependencies. Choose
an empty output directory outside the committed primary evidence.

    python scripts/run_full_trajectory_mean_matching.py --calibration-replicates 5000 --validation-replicates 10000 --seed 2026121401 --seed-plan-master 2026121401 --seed-plan-slot 0 --output-dir /tmp/corneal-seed-replay/slot0
    python scripts/run_full_trajectory_mean_matching.py --calibration-replicates 5000 --validation-replicates 10000 --seed 2026121402 --seed-plan-master 2026121401 --seed-plan-slot 1 --output-dir /tmp/corneal-seed-replay/slot1
    python scripts/summarize_full_trajectory_mean_matching.py --run-dirs /tmp/corneal-seed-replay/slot0 /tmp/corneal-seed-replay/slot1 --output-dir /tmp/corneal-seed-replay/aggregate

Committed outputs: results/full_trajectory_unique_seeds/{slot0,slot1,aggregate}.
Exact replay of the older allocation requires --legacy-seeds and an empty
output directory. The historical audit uses the pinned manuscript revision
c3b64d2e6a4ca7d97a7c6448036477e6f376b465.

## Comparison

| ECD boundary | Old median range (months) | New median range | Old width increase | New width increase |
|---|---:|---:|---:|---:|
| 700 | 0.3885 | 0.3378 | 69.2769% | 70.1943% |
| 500 | 0.5676 | 0.6543 | 66.1698% | 65.9844% |
| 400 | 0.6728 | 0.6689 | 64.4489% | 62.2291% |

New maximum absolute held-out mean residual: 0.5391492818044981 cells.
Maximum standardized residual: 2.8796081628759005 (descriptive, using
approximate combined pointwise standard errors). Maximum independent-model
CDF discrepancy across 183 boundary/time points: 0.003522136010710719.

All validation paths crossed all three thresholds by 360 months. At the
500 boundary, central 80% widths are 28.8514, 33.9337 and 47.8889 months
for beta=-1,0,1.5. The widths increase at all six tested beta settings and
all three boundaries. Earlier and later CDF differences change sign, as in
the historical results. These are synthetic model sensitivity results,
not clinical estimates, simultaneous confidence intervals, or a theorem of
monotone dispersion for arbitrary graphs.

## Verification

- 33/33 project tests passed, including 4 new seed-plan tests.
- The new audit independently reconstructs the planned seed list and hash,
  recalculates 1,098 CDF aggregate points, 366 baseline values, 18 quantile
  summaries and 732 mean-residual rows from run-level outputs.
- All 84 updated figure coordinates and four manuscript table rows match.
- The historical manuscript audit still passes (including 25 separate
  matrix-exponential/root checks of the two-node witness).
- The original and new results remain separate; no historical result
  directories were overwritten.
- Updated TeX source is not compiled in this pass. Official PNAS template
  migration, author verification and human mathematical review remain open.
