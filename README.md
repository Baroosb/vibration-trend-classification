# Vibration Trend Classification and Onset Estimation

Pure-stdlib Python classifier: reads each `.in` file (JSON `timestamps`/`values`) from `MAKEFUN_INPUT_DIR` and writes the matching `.out` file (JSON `label`/`onset_time`) to `MAKEFUN_OUTPUT_DIR`.

Design: work in log space, split off low floor readings at the largest value gap, then build a binned median baseline with rolling-median smoothing and an upper-envelope curve for spikes. Noise is estimated from MAD of residuals to set the departure threshold; a smoothed crossing that stays elevated is walked back along its slope to the onset knee, with spike, tail (rule C), confirmation-gate and shape checks deciding between `sustained_rise`, `step_stable`, `spike_recovery`, `no_change` and `insufficient_data`.

v2 change: the final onset midpoint snap is widened — sampling gap `9.0` days (was 6.0) and departure level `0.35 * eff` (was `0.5 * eff`) — and `main.py` is hand-minified for the smaller-compressed-repo tiebreak. Algorithm otherwise identical to v1.
