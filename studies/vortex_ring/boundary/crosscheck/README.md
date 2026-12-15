# Independent check of earlier saved measurements

Run `python check.py` from this folder using Python 3.12. An optional destination argument writes a fresh copy of the four result tables elsewhere. The standard-library check reads only the compact inputs here. Neither method advances a PDE. This retrospective comparison shares original fields, so replicated arithmetic cannot establish numerical convergence.

## Connectivity and warnings

- `indicators.csv` records 540 joined-state indicators per clock trajectory. A one indicates that both graph readers reported one open line without a separate ring. Every original frame passed the agreement and ambiguity tests before reduction. Times are 61 through 74 by one, then 75 through 180 by 0.2. Integrations use integer twentieths. Edge midpoints and trapezoidal integrals agree for all 99 paths. There are zero joined samples through 112, so both proposed windows yield exactly the same joined occupation times.
- `results/reconstructed.csv` includes both P1a and P2a at time 112 on both archived grids. First observed joined span is last minus first joined sample. The distinct first two-unit endpoint scans all episodes for the first with a span of at least two. A value of 1 at the final frame records a separate loop. It cannot certify identity. The six P2a rows agree in all 84 fields with the supplied comparison.
- `warnings.csv` records original held-out probabilities on the 48 primary clock branches. First-join harm starts at a two-unit advance. Both models warned at probability ≥0.2. Each missed zero harms and produced 30 false alarms. At cost four per miss and one per false alarm this cost 30, versus 8 for no warnings. Five of 46 initially neutral pulses added at least two units of joined occupancy, one exactly two. This last comparison is exploratory. A decision cost or threshold selected for onset has no established meaning for occupation time.
- `pair_deltas.csv` contains differences between the second preparation at 104 and first at 96. The P3 pair still passes the ten limits on the finer grid, where their outcomes agree. P4 retains its split but misses the 0.010 speed tolerance by about 5.28%.

## Location and reconnection

`memory.csv` contains held-out predictions from the 40 primary memory trajectories. The fixed-sector baseline uses (225 + 60 × sector) mod 240. Hits require circular error ≤15. All six rules hit the same 27/40, equivalent to 71.875% when each of the 32 parents receives equal weight. Model C beats D on reconnection Brier loss in each of four sectors. The compact check scores probabilities stored to ten decimal places. The last decimal of the corresponding loss can differ from the original full-precision result.

## Optional verification from the two original replay ZIPs

Run `python source.py /path/to/Clock_state_replay.zip /path/to/Vortex_memory_replay.zip` before `check.py` to reconstruct the four compact inputs. This optional step requires NumPy and the matching source archives. Use the original study downloads. Public Git trees use different packaging. The script verifies SHA-256 against the constants in its header and reads data members directly without executing archived code.

This step recomputes nearest distances, the late minimum from the weighted mean log J at 97–100, feature windows, and sector-held-out A/B/C/D predictions using augmented least squares. All 160 location predictions matched. The largest absolute binary score discrepancy was below 5 × 10⁻¹¹. The original clock forecast probabilities are used as saved. Their decision scoring is independent of the fitting code.
