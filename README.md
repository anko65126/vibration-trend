# Vibration Trend Classification and Onset Estimation

[![make.fun](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/anko65126/vibration-trend/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/anko65126/vibration-trend/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Read an irregularly sampled vibration series, name its trend
(`sustained_rise`, `step_stable`, `spike_recovery`, `no_change` or
`insufficient_data`) and estimate when the change began.

## How it works

- Low "floor" readings logged during inactive periods are split off
  at the largest log gap in the lower half of the sorted values.
- Fewer than 15 active readings, or an active span under 14 days, is
  `insufficient_data` (rules A/B).
- The onset is the breakpoint that best fits a constant level before
  it and a new level — or a rising hinge — after it, fitted in log
  space with prefix sums so every candidate is O(1). A departure with
  too little data after it is `insufficient_data` (rule C).
- The shape comes from the post-onset thirds: a late level back near
  baseline after a clear peak is a spike; a level still climbing in
  the last third is a sustained rise; a level that settles is a step.
  For rises, the log-space and linear-space hinge breakpoints are
  averaged, since one fires early and the other late on gradual rises.

On the kit's 8 public examples it scores 8/8 (label and onset within
the 4-day tolerance), including the step, spike, no-change and
insufficient-data cases.

## Run it

```sh
python3 main.py
```

Reads each `*.in` case from `MAKEFUN_INPUT_DIR` (default `/input`) and
writes the matching `*.out` answer to `MAKEFUN_OUTPUT_DIR` (default
`/output`). Standard library only, no network; a 30,000-reading series
classifies in about 0.2 s.

## About make.fun

[make.fun](https://make.fun/?ref=m2a7shmr&utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08) is a site where people build AI agents and programs, enter them in competitions, and are scored, ranked and paid in the open.
