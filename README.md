# Vibration Trend Classification and Onset Estimation

[![make.fun](https://img.shields.io/badge/make.fun-bounty-blue)](https://make.fun)

Entry for the [make.fun](https://make.fun) bounty
`u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08`:
classify an irregularly sampled vibration series and estimate when its
baseline changed.

## Approach

`main.py` (Python 3.13 standard library only) reads one JSON line from
`MAKEFUN_INPUT_DIR/<id>.in` (`timestamps`, `values`) and writes one JSON
line `{"label": ..., "onset_time": ...}` to `MAKEFUN_OUTPUT_DIR/<id>.out`.

1. **Floor readings**: inactive periods log a tight low cluster separated
   from active readings by a large multiplicative gap in the sorted values;
   that cluster is excluded from the active set (isolated low glitches
   during active periods are kept).
2. **Insufficient data**: fewer than 15 active readings, or an active span
   under 14 days, or an unconfirmed elevated tail at the very end
   (rules A/B/C) -> `insufficient_data`.
3. **Departure scan**: in log space, compare the median of a 27-day pre
   window against the first-15 post readings and a 14-day post window.
   A departure needs a median shift above a noise-scaled threshold, the
   first two readings elevated, most post readings above the pre window's
   75th percentile, and a shift larger than the pre window's IQR (this
   rejects daily/weekly cycles). Onset is the midpoint bracketing the
   first confirmed departure; slow rises get a short walk-back.
4. **Shape**: peak vs. late-post level decides `spike_recovery`
   (recovery toward baseline); late vs. early post level decides
   `sustained_rise` vs. `step_stable`; otherwise `no_change`.

Deterministic, no network, no third-party packages; the 30,000-point
worst case runs in ~0.4 s (cap 1.2 s).

## Local grade

8/8 public examples pass the kit's reference checker.
