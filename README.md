# Vibration Trend Classification and Onset Estimation

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/saya62543-pixel/vibration-trend-01/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/saya62543-pixel/vibration-trend-01/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

A robust classifier for vibration amplitude series. Given timestamps (elapsed
days) and positive amplitudes, it labels the trend as `sustained_rise`,
`step_stable`, `spike_recovery`, `no_change`, or `insufficient_data`, and
estimates the onset time of a genuine change. It works in log space with
segment medians and changepoint fits, separates low inactive-floor readings
from the active level (a low cluster is only a floor when it is a minority
and interleaved in time with the active readings, so a step or a spike
baseline is never mistaken for one), ignores isolated sensor glitches,
restart transients and daily/weekly cycles, and enforces the confirmation
rules (at least 15 active readings spanning 14 days, at least 6 before onset
spanning 10 days, at least 7 at/after onset spanning 14 days) and the
tail-only departure rule. Rise onsets use a flat-then-rising fit in value
space, since the generator's rises are (near-)linear in value; step and
spike onsets use the smoothed level's crossing of the log-midpoint between
the old and new levels, anchored on the fitted changepoint. It scores 8/8
on the public examples and runs in ~50 ms per case (30,000 points in
~0.2 s), well inside the 1.2 s cap.

## Run

Python 3.13, standard library only. `main.py` reads one UTF-8 JSON line
per `.in` file in `MAKEFUN_INPUT_DIR` (default `/input`) and writes one
UTF-8 JSON line per matching `.out` file in `MAKEFUN_OUTPUT_DIR`
(default `/output`), same stem. Output: `{"label": ..., "onset_time": ...}`.

```sh
python3 main.py
```

---

Built for the [make.fun](https://make.fun/?ref=9s0rhqbz&utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08) bounty "Vibration Trend Classification and Onset Estimation".
