[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/cryptotainment/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/cryptotainment/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

# Vibration Trend Classification and Onset Estimation

`main.py` (Python 3 stdlib only, no network, deterministic) reads one JSON
line per `.in` file in `MAKEFUN_INPUT_DIR` (default `/input`) —
`{"timestamps": [...], "values": [...]}` — and writes one JSON line per
matching `.out` file in `MAKEFUN_OUTPUT_DIR` (default `/output`) —
`{"label": ..., "onset_time": ...}`.

Labels: `sustained_rise`, `step_stable`, `spike_recovery`, `no_change`,
`insufficient_data`. `onset_time` is a finite number inside the input
time range for a change, else `null`.

## Approach

1. **Floor separation.** Low inactive readings are split from active
   ones at the largest log-gap over the whole value range. Whether the
   split stands is decided by the time layout of the two clusters and
   the gap size, so a step, a spike, or a second operating level is
   never mistaken for floor (a gap ≥ 1.0 in log10 is a genuine sensor
   floor; a small localised cluster followed by a long low stretch is
   a spike).
2. **Rules A/B.** Fewer than 15 active readings, or an active span
   under 14 days, → `insufficient_data`.
3. **Spike detector.** A local elevation that peaks above 1.6× the
   median of the 10 readings before it and then recovers to within
   1.35× of that level (and stays there to the end of the series),
   whose peak level does not recur elsewhere in the series (so a
   cycle's high phase or a later stage of a rise cannot fake it).
   Runs on the active series before transient removal, because the
   spike readings themselves look like a transient to that filter.
4. **Net change.** Robust per-bin levels (10 equal-count bins; a bin
   that splits into two clusters takes the median of the upper one)
   decide whether the late level differs from the early level by
   ≥ 15%. No net change, or a net fall (no downward label exists),
   → `no_change`.
5. **Onset.** A broken-line change-point scan (constant before, line
   in log space after, O(n) via prefix sums) locates the change; the
   onset is refined forward to where the rolling median first clears
   1.25× the baseline and stays there, and where the level after is
   rising above the level just before (so a flat high operating block
   cannot trigger it).
6. **Step vs sustained rise.** The level halfway through the
   post-onset span: a step is already at the final level there, a
   rise is not.
7. **Rule C.** A clear upward departure only at the very end with
   2–5 elevated readings, starting within 7 days of the end, with a
   flat series before it → `insufficient_data`. This is checked both
   before the change-point scan and after it, so a scan split that
   sits too early cannot hide it.

## Local evaluation

- Official checker on the kit's 8 dev examples: **8/8 pass**
  (dev-4 and dev-6 onsets exact; dev-1 onset 41.27 vs 42.09;
  dev-7 onset 38.71 vs 38.99).
- 60 synthetic cases built to mirror the brief (all five labels,
  uneven sampling with gaps, floor stretches, glitches, restart
  transients, daily/weekly cycles, two operating levels; onsets
  judged by the checker's bracketing rule): **58/60**
  (sustained_rise 10/12, step_stable 12/12, spike_recovery 12/12,
  no_change 12/12, insufficient_data 12/12). The two misses are
  slow-rise onsets 0.4 and 1.1 days outside the ±4-day window.
- Edge cases: n=30000 in ~0.4 s total (cap 1.2 s per case), n=4,
  n=14/15 (rule A boundary), constant series, huge/tiny values,
  step at the very start/end — all produce valid output.
