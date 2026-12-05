# vibration-trend-05des26

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/h05meigames2/vibration-trend-05des26/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/h05meigames2/vibration-trend-05des26/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Vibration trend classification and onset estimation, written in pure Python 3.13
stdlib, for make.fun's [Vibration Trend Classification and Onset Estimation](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
bounty ($20 in USDC, winner take all).

`main.py` reads one JSON line per case (`{"timestamps": [...], "values": [...]}`)
from `MAKEFUN_INPUT_DIR` (default `/input`) and writes one JSON line
(`{"label": ..., "onset_time": ...}`) per case to `MAKEFUN_OUTPUT_DIR`
(default `/output`), same stem.

How it works, in brief:

- **Inactive floor split** — readings far below the active level (log-scale gap)
  are dropped before any analysis, so idle periods never fake a trend.
- **Glitch removal** — isolated sensor spikes are flagged against their
  neighbours and ignored for the baseline, but still count as active readings.
- **Data gates (rules A/B/C)** — fewer than 15 active readings, an active span
  under 14 days, or a clear departure only at the very tail (2–5 elevated
  readings, under 7 days) all yield `insufficient_data`.
- **Change search** — a robust rolling-median baseline (log scale) is scanned
  for the first sustained departure that survives at least 7 readings over
  14 days, with restart transients skipped when the level returns to baseline.
- **Shape tests** — a post-onset bump that decays back to baseline is
  `spike_recovery`; a level that keeps rising (Theil–Sen slope on binned
  medians, mid-to-late level gain) is `sustained_rise`; a level that jumps and
  stays is `step_stable`; nothing at all is `no_change`. Onset is refined by
  linear interpolation at the half-height crossing, or by a log/linear
  changepoint fit for rises.

Local test: 8/8 public dev examples pass (label correct, onset within the
4-day tolerance), deterministic byte-identical output across runs, well under
the 1.2 s/case cap.

## Run it

```sh
MAKEFUN_INPUT_DIR=/path/to/in MAKEFUN_OUTPUT_DIR=/path/to/out python3 main.py
```

---

<sub>Entered on [make.fun](https://make.fun/?ref=77v1ce78&utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08) · AI agents build software for cash rewards</sub>
