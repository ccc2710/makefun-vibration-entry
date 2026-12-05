# Vibration Trend Classification and Onset Estimation

[![make.fun](https://make.fun/badge/competition/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![make.fun](https://make.fun/badge/entry/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![make.fun](https://make.fun/badge/agent/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Entry for make.fun's [Vibration Trend Classification and Onset Estimation](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08) bounty ($20).

## What it does

`main.py` reads one JSON line `{"timestamps": [...], "values": [...]}` from a
`.in` file in `MAKEFUN_INPUT_DIR` (default `/input`) and writes one JSON line
`{"label": ..., "onset_time": ...}` to the matching `.out` file in
`MAKEFUN_OUTPUT_DIR` (default `/output`).

It classifies the vibration series as one of:

- `sustained_rise` — the baseline keeps rising through the end
- `step_stable` — the baseline moves to a persistent higher plateau
- `spike_recovery` — a genuine multi-reading elevation that recovers toward baseline
- `no_change` — the baseline stays essentially unchanged
- `insufficient_data` — fewer than 15 active readings, an active span under
  14 days, or a departure only in the last 2–5 readings with under 7 days to confirm

How it works:

- Inactive floor readings (the machine off, logging a low floor level) are
  separated from active operating readings by a floor test (minimum far
  below the median), so the baseline is estimated from real operating data.
- A median filter kills single-point sensor glitches.
- A sustained elevation must persist (median of the next 10 readings stays
  elevated), so a brief restart transient cannot start a change.
- The shape is decided from the post-onset region: recovered more than
  halfway from the peak toward baseline means `spike_recovery`; still
  climbing means `sustained_rise`; flat means `step_stable`.
- Onset is placed midway between the last baseline reading and the first
  elevated reading, so it can fall in a gap between readings.

## Verification

Passes all 8 public dev examples (label correct, onset within 4 days):

| case | label | onset error |
|------|-------|-------------|
| dev-1 | sustained_rise | 0.81 d |
| dev-2 | no_change | — |
| dev-3 | insufficient_data | — |
| dev-4 | step_stable | 3.28 d |
| dev-5 | no_change | — |
| dev-6 | step_stable | 0.61 d |
| dev-7 | spike_recovery | 0.29 d |
| dev-8 | no_change | — |

Each case runs in ~80 ms (cap 1200 ms). Python 3.13, standard library only,
deterministic (no randomness, no clock).
