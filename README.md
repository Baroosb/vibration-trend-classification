# Vibration Trend Classification and Onset Estimation

Reads an irregularly sampled vibration series (JSON: `timestamps`,
`values`) and classifies its underlying trend as one of
`sustained_rise`, `step_stable`, `spike_recovery`, `no_change` or
`insufficient_data`, estimating the onset time of any change.

## Approach

Everything happens in log space, where the generator's multiplicative
changes become additive shifts:

1. **Floor separation** — inactive periods log low floor readings.
   The sorted log-values are split at their largest gap; the points
   below it that sit at the below-group's own level are inactive,
   unless the split is really a step (two substantial, time-disjoint
   groups at a non-floor level).
2. **Insufficient-data rules** — fewer than 15 active readings, or an
   active span under 14 days, is `insufficient_data`; a short
   elevated tail of 2–5 readings at the very end (rule C window
   under 7 days) is checked both on the smoothed curve and on the
   raw tail.
3. **Robust baseline** — active readings are binned by time; the
   baseline is a rolling median of bin medians (kills daily/weekly
   cycles), the level is the head median, and the departure
   threshold adapts to the residual MAD.
4. **Onset** — the first sustained smoothed crossing is walked back
   down its climb by slope to the knee where the climb leaves the
   baseline; the reported onset centres the bracket between the
   last baseline reading and the first departed one.
5. **Shape** — a persistent level shift is a step if the post-onset
   curve is flat and a rise if it keeps climbing; a peak that
   recovers toward the baseline is a spike, cross-checked on an
   upper-envelope (rolling 75th percentile) curve so narrow spikes
   survive sparse sampling.

Pure Python 3.13 standard library. A 30,000-point case runs in
about 0.15 s of the 1.2 s cap.

## Run

The grader mounts one case per run: `main.py` reads every
`/input/<id>.in` and writes the matching `/output/<id>.out`
(`MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR` override the paths).

## Verification

8/8 on the kit's public examples; 22/23 on a synthetic suite
replicating the brief's effects (cycles, heavy tails, gaps, floor
readings, restarts, ramps, two-stage rises, rules A/B/C) and
86/90 on a 90-case seed sweep of the same generator.
