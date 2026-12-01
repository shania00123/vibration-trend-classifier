# Vibration Trend Classifier

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/shania00123/vibration-trend-classifier/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/shania00123/vibration-trend-classifier/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Entry for make.fun's [Vibration Trend Classification and Onset Estimation](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08) bounty. Referral code: r27sfaxp

`main.py` (Python 3.13, standard library only) reads each `.in` JSON case from `MAKEFUN_INPUT_DIR` (default `/input`), classifies the irregularly sampled vibration series as `sustained_rise`, `step_stable`, `spike_recovery`, `no_change`, or `insufficient_data`, estimates the change onset, and writes the matching `.out` JSON answer to `MAKEFUN_OUTPUT_DIR` (default `/output`).

The classifier works in log-amplitude space: it separates low inactive-floor readings from active readings, applies the insufficient-data rules, then compares robust segment models (constant, step, continuous quadratic rise, and elevated-then-recovered spike) with quantile-based level differences so that gaps, restart transients, operating-level switches, cycles, glitches, and heavy-tailed noise do not masquerade as baseline changes.

## Run it

```sh
python3 main.py
```
