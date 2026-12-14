# Can a vortex ring look locally restored while a disturbance persists elsewhere?

**Yes, in these synthetic Gross–Pitaevskii trajectories.** By times 56–60, the original nine sites retained 0.78–0.89% of their initial response. The whole ring retained 20.10–21.51% of its own. Whether this difference adds predictive information remains open.

This experiment studies a vortex ring and an open line in a dimensionless complex field. It uses no experimental observations or magnetic simulations. The FeGe barriers, route forecasts and physical energy scale are independent of this analysis.

![The original patch relaxes faster than the whole ring. The sign of the C minus E difference changes under grid refinement.](../data/synthetic/vortex_persistence/overview.png)

## What the comparisons establish

The original six comparisons used twelve settings. Each ran on both grids. Mesh repeats measure sensitivity to discretization. They do not increase the number of independent settings.

| Pair | Full match on both grids | Second minus first, original / finer (percentage points) | Late evidence |
|---|---|---|---|
| A/B | No | +1.27431 / +1.21357 | A returned and B was absent on both grids. Their early histories differed. |
| C/D | Yes | +0.04960 / +0.00627 | C was absent. D lacked a confirmed density tunnel. |
| E/F | Yes | +0.00251 / −0.01499 | Both remained uncertain. |
| G/H | Yes | +0.02686 / −0.01330 | G returned. H had a loop at four of eleven checks. |
| I/J | Yes | +0.00065 / +0.00149 | I passed eleven tunnel checks on the original grid and ten on the finer grid. J remained uncertain. |
| K/L | Yes | −0.03066 / +0.08090 | K went from three loops to five. L had none. K had 2.86 times the field energy of L at time 50. |

Higher persistence was the proposed warning of later absence. **No matched pair had clear opposing outcomes under the full rule. Accuracy is undefined.** A retrospective check of all 66 pairs on each grid found 17 matches per grid, again with no clear opposition. These comparisons reuse runs.

A separate, exploratory phase-only comparison counted one loop throughout the final window in E and zero in C. Both phase readers agreed. E passed the density test only seven times on each grid. C minus E changed from −0.02344 to +0.05816 percentage points under refinement. Counting the two cases as a clean predictability test would ignore both the missing density evidence and the reversed ordering.

## What the score measures

The original and probed trajectories share the same assigned phase drive. At time 48 a copy received a localized amplitude reduction of up to 4% at the ring site nearest the line. Only the unprobed trajectory continued beyond 60. The earliest detected phase gap among the twelve settings was at 85.8. All times and lengths are dimensionless.

At the vortex core, define `J = |grad(Re ψ) × grad(Im ψ)|`. Sample 240 sites, following successive nearest projections around the ring, with the initial pulse at index zero. These positions need not follow fluid particles. At each time and site, take the signed log ratio `d = log(J_probed) − log(J_unprobed)`.

- For each region, divide the mean over times 56–60 of its sum of absolute changes by the same region's sum at 48. The local region covers offsets −4 through +4, wrapping across zero. The outside score excludes those sites only in the numerator.
- The effective site count is `(sum |d|)^2 / sum(d^2)` per frame, averaged over the five measurement times. It increased from about 19 to 153–158. The far half, sites 60 through 180 inclusive, accounted for 31.1–32.3% of the residual.
- Across all sites and the five times, `|sum d| / sum |d|` was 7.44–9.14%. Signed cancellation can conceal substantial local responses. None of these ratios measures dissipated energy.

### Separating the disturbance at time 52

For C and G we retained complementary parts of the complex field difference in two new copies of the same unprobed field. A smooth weight declined from one to zero between distances 2 and 4 from the reconstructed ring. Each copy evolved to 60. C also used 1–3 and 3–5 tapers on the original grid.

![Signed responses to near and farther portions of the disturbance oppose each other in both a returning and an absent case.](../data/synthetic/vortex_persistence/cancellation.png)

Across the 27 local measurements at 58–60 on the finer grid, the isolated response norms were 5.28 and 6.27 times the full response for C, and 5.09 and 6.08 times for G. The signed vectors were nearly opposed in both. The plots show spatial means. The norm comparisons use all nine sites separately.

Adding the isolated signed responses reconstructed the opposite patch within 1% in every tested split. The original patch in C had a 13.89% error on the original grid and 2.45% on the finer one at the 2–4 taper. Varying the taper changed how well either portion alone reproduced the opposite patch. The farther field can include the open line, and masking can introduce new waves. The experiment leaves propagation along the ring versus transmission through the surrounding field unresolved.

## Design and outcome rules

The ring radius was 8, the offset ratio was 1.25, the angle was −30°, and the smooth XZ phase coefficient was +1.25. The domain measured 80 × 75 × 90 with even ghost cells. The grid spacing was 0.5 or 5/11. Both used time step 0.1. The solver used centered spatial differences and symmetric split steps. The probe profile inside radius four was `1 − 0.04 (1 − r²/16)^4`.

| Pair | Initial phase amplitude | Remote phase change at 48 |
|---|---|---|
| A/B | −1.65 / +1.65 | None |
| C/D | Both −0.40 | Ribbon −3.5 / +3.5 |
| E/F | Both −0.40 | Ramp −4 / +4 |
| G/H | Both −0.80 | Ramp −4 / shifted ribbon −4.4 |
| I/J | Both −0.35 | Ramp −4.25 / shifted ribbon −4.7 |
| K/L | Both −0.40 | Ramp −7 / ribbon −3.55 |

The −0.40 settings share the same localized initial drive. Within each pair after A/B, the two branches share a field until the remote intervention. The drives preserve instantaneous amplitude while changing phase, flow and energy. Later settings were selected in response to earlier results. K/L intentionally revisited the conditions of E and C. An additional branch M increased H's shifted ribbon magnitude to 5.60 and reused the already classified G as a reference. It missed the history match on both grids. G/M is reported separately.

**Matching** uses the componentwise RMS velocity difference over times 1–59 and 51–59 (at most 0.01), recent mean differences (0.003), and RMS and final segment separation differences (0.065). Both mean log-J slopes over 50–60 must be negative and agree within 0.0004 and 15% of the larger magnitude. Mean levels must agree within 0.015. Raw and smoothed weakening fractions must remain within five percentage points at every time from 10 through 60. Local persistence must be at most 2% for each run, with induced local responses within 2% of the larger one.

**Late outcomes** use a phase gap before 130 and eleven observations at 130–140. A return requires a single phase loop and associated interior low-density tunnel at cutoff 0.2 within one grid diagonal throughout. Absence requires an integer-time gap and no loop or detached tunnel throughout, with an open line. The detector checks phase tracing against winding and applies wall and approach gates. Mixed, multiple and unconfirmed observations remain uncertain. A returned loop has no assured identity with the starting one. Absence through 140 permits return later.

All twelve settings showed additional open arcs in at least one final frame on each grid. A strict veto on such arcs would make every case uncertain. Further tests should move the boundaries farther away, add a third grid, and control the energy of the remote interventions.

## Reproduce the analysis

From the root of a checkout, run the following commands. The numerical replay needs only the Python standard library. Plotting uses optional Matplotlib.

```sh
python -m nagdiff.vortex_persistence
python -m pytest tests/test_vortex_persistence.py
python -m pip install 'matplotlib>=3.7'
python scripts/plot_vortex_persistence.py
```

The [analysis](../nagdiff/vortex_persistence.py) starts from exported site measurements, history summaries and detector observations. It recomputes scores and matching before opening the endpoint records. It does not integrate the PDE or recover vortex cores from three-dimensional fields. The numerical tables come from synthetic simulations for this benchmark. No physical calibration is implied.

| [Data directory](../data/synthetic/vortex_persistence/) | Contents |
|---|---|
| `signed.csv.gz`, `history.csv` | Signed site differences at 48–60 and unprobed velocity, separation, mean log J and weakening histories. Edge blanks indicate unavailable centered velocities or insufficient time for a trailing slope. |
| `endpoints.csv` | Eleven terminal records per case, with pre-window gap counts, integer-gap flags and wall gates from the late detector. `low` and `high` are recorded sensitivity labels at 0.1 and 0.3. |
| [runs.csv](../data/synthetic/vortex_persistence/runs.csv), [pairs.csv](../data/synthetic/vortex_persistence/pairs.csv) | Recorded case and pair results. Suffix `f` marks a finer-grid repeat. `fixed_ring` uses fixed fractional arclength. Energy, first gap, fixed-fraction values and alternate cutoffs are recorded diagnostics. |
| `time.csv`, `phase_pairs.csv` | Early curves and retrospective phase-only contrasts. Pair deltas use second minus first. Phase contrasts use zero loops minus one loop. Both are in percentage points. |
| `split_sites.csv`, `field_split.csv`, [split.csv](../data/synthetic/vortex_persistence/split.csv) | Signed observations, nine-site means for the standard taper, and relative errors and normalized dot products. `outer` is two length units greater than the inner taper radius. |
