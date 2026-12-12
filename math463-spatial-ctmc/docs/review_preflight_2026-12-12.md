# Review preflight: empirical inverse and numerical reporting

This is a model-side verification checkpoint, not an independent human review.

## Defect and correction

The previous inverse interpolated on a grid that kept only the last point of each empirical plateau. For a curve with times [0,1,2,3,4] and means [10,8,8,4,0], the inverse of target 9 incorrectly returned time 1 instead of 0.5.

The corrected inverse finds the last original sample whose mean is at least the target, then interpolates on the original adjoining declining segment. Exact interior plateau levels use the right endpoint; the time-zero anchor is preserved. An empirical inverse can jump at a plateau, and finite-difference rates at such a jump are diagnostics, not classical derivatives. The population theorem assumes a strictly decreasing mean and is unchanged.

## Existing output compatibility

For each of six beta settings in each of the two committed simulation runs, the old and corrected operational clocks agree within 1e-12 operational-time units on the 361-point calendar grid. The corrected inverse reproduces the interpolated calibration mean within 1e-10 cells throughout that grid. No plateaus occur in the sampled range needed for these runs. These are clock compatibility checks, not an independent Monte Carlo replay.

Across the full 61-point validation grid, the true largest absolute residual over both runs is 0.522125637281107 cells; the largest absolute standardized residual is 2.6786242403073057, conditional on the reported approximate standard errors. Earlier figures 0.47 and 2.57 came from a coarser reporting grid and were not the full-grid maxima. The simulation CSVs were not altered; the summaries were corrected.

## Verification and review boundary

The test suite now passes 29 tests, including three new regression tests for interpolation across plateaus, initial and terminal plateaus, and a dense-grid round trip. This does not establish biological validity or quantify simultaneous calibration uncertainty. Independent mathematical and computational review remains pending.
