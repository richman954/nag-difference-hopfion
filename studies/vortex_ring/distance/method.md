# Concurrent deterioration around the ring

This is a synthetic, within-trajectory diagnostic. It uses only times 38 through 60. All choices below were fixed before inspecting its counts. The archive and alignment cases are prior evidence. The new baseline cases are a separate numerical check.

## Eligibility

On the time-48 ring take all 240 possible starts of a 30-label window. Follow these labels in both directions by successive closest normal projection. Labels respect the order around the ring. They need not be material particles. Evaluate log J at each label and take the mean over each window. Use each window's own mean from 46 through 48 as reference. At each integer time 49 through 60 require a negative fitted log J slope over the trailing 11 observations and more than 0.5% loss of the geometric mean J from reference. Sensitivity thresholds are 0.25% and 1%. This tests whether both locations weaken relative to themselves. The separate migration question also asks when one becomes weaker than an initially weak site.

Two fixed windows must qualify at the same three successive times. Thus a reported onset at 58 can only be confirmed at 60. A shared interval does not require equal first-crossing times. For the stricter simultaneous-start count, require the first qualifying three-frame interval for both sites to start on the same observation. The first onset can be left-censored at time 49.

## Distance

Use the center of each window along the tracked polygon, halfway between labels 14 and 15 from its start. Measure the Euclidean chord and the shorter of the two polygonal arclengths between these centers, including half edges at the ends. Distant windows have disjoint labels and are at least one-quarter of the current circumference apart on all three observations. Repeat at one-third for sensitivity. Distances are between centers, in simulation units. They do not represent edge clearance. For each first qualifying interval, select the pair with largest minimum loss over both sites and all three readings. Store both distances at its first reading. Arclength divided by chord measures geometric contrast. For nearly circular rings the two metrics may carry little independent information.

Distant positions can lie in the same broad weakening band. The stricter separation check requires an intervening 30-label window on *each* of the two routes around the ring which stays at or below the loss threshold on all three observations. Each witness must be disjoint from both weak regions. This qualifies a spatially interrupted pattern. A witness can still have a minor loss.

## Timing comparisons

Repeat after subtracting the ring mean of log J at every instant. This removes uniform multiplicative change in J, making all losses and slopes relative. It does not remove a spatially varying common cause.

Use the ten possible confirmed interval starts, 49 through 58. For each timing offset, count pairs of sustained windows at the two readings. Use the same eligibility mask at the first time and average both orderings of a pair. Divide by all eligible pair-times. The main lag comparison averages over nine nonzero circular shifts of the **already confirmed** start series. It preserves each window's activity count and cyclic run lengths. No new events are inferred across the time boundary. Also compare offsets of one through three, both signs, with no wrap and with a zero-lag comparator on the same time support. The denominator of each lag is the eligible mass on its time support.

Coincidence excesses describe these deterministic cases. The ten readings overlap in time, the windows overlap spatially and families share parameters. No reading, pair or lag forms an independent replicate. Neither comparison identifies propagation or establishes a causal mechanism.

## Follow-up checks

The first sample already had many qualifying windows on the earlier panel. Before examining the new eight cases, we added three checks.

- Require the first sustained three-reading interval to begin at both sites together and both to be at or below the loss threshold at the preceding reading. This removes coincident starts already over threshold at 48. We also report how many cases meet this definition after time 49.
- Require the loss to increase strictly at every reading in the common interval, relative to the prior reading at each step. This extra local test complements the 11-point slope check.
- Evaluate whether path and chord really differ enough to distinguish mechanisms. For all distant pairs in a frame compute their Pearson correlation and the median absolute relative error against the chord predicted by a perfect circle, L sin(πs/L)/π, where s is shorter arclength and L is current perimeter. Report the median over the twelve frames then across cases. A high correlation or a small circular error constrains what can be inferred from the two distances.

## Reproduction and interpretation

Run `python -B distance/checks.py` then `python -B distance/coincident.py` from the parent folder with NumPy and SciPy. Unit tests exercise a circular ring and a flattened ellipse, global weakening, isolated regions, two-unit persistence, censoring, wrapped labels, index reversal and explicit lag enumeration. The default run uses the 29 historical cases and four preceding alignment controls in history.npz, then eight named unforced G cases in the sibling raw directory. To process the preceding cohorts only, supply `--history-only`. In every case only the 38–60 spatial history and 49–60 distances enter. No reconnection outcomes enter.

The portable history.npz file contains the tracked log J in double precision, sampled 3D centerline positions in single precision, group and family codes and hashes. Reconstructing the 29 historical cases used 667 hash-checked early field snapshots. All 160,080 log J readings after tracking were checked against the earlier forecast archive, with an absolute tolerance of 1e−12. For a historical trajectory the source digest hashes the concatenation of its 23 lower-case hex snapshot checksums, oldest first. For an alignment control the digest hashes the entire early NPZ. The original workspace datasets are not needed for replay. prepare.py also documents the optional historical import. The position precision check allows 3e−6 absolute deviation on each coordinate. Calculations after import use double precision.

The three cohorts have different starting fields. The 29 historical trajectories belong to eight phase settings. Their family means are a sensitivity check. The alignment cohort contains only the four unforced fields. The new cohort contains the eight independent starting angles with no imposed intervention. The three cohorts are summarized separately.

### Tables

- pairs.csv gives one row per trajectory, common-mode removal setting, threshold and minimum normalized arclength. totals.csv gives case counts, medians and mean lag diagnostics within each cohort. Columns ending in _family average each family first. Empty distances indicate that no eligible pairs were found.
- `centered=0`, `loss_pct=0.5`, `path_min=0.25` select the original absolute criterion. Setting `centered=1` expresses each site relative to that frame’s whole ring.
- `concurrent` means at least one distant pair with a sustained common interval. `simultaneous_start` requires the first sustained intervals at both sites to begin at the same reading. `separated` and `separate_start` add the two intervening witnesses to those two tests respectively. A witness can be mildly affected but its loss never exceeds the selected threshold over that interval.
- `new_both` and `new_separate` require matching starts with observed upward crossings of the loss threshold. The variants with `later` exclude the first possible start at 49. `continuous` and `continuous_separate` require the loss to grow on all three readings and do not insist on matching first starts.
- `onset`, `confirmed`, `i`, `j`, `chord`, `path`, `perimeter`, `fraction`, `ratio` and `min_loss_pct` refer to the selected first concurrent pair. The fraction is path divided by perimeter. The ratio is path divided by chord. The separate_* position fields describe the first pair with intervening witnesses.
- `zero_pct` and `shift_pct` give simultaneous eligibility and temporally shifted eligibility as percentages of distant pair-times. `excess_pp` subtracts the second value from the first. The nearby_* fields report the nonwrapped comparison with 1–3 unit offsets. These percentages weight the many overlapping windows as a spatial measure and should not be used as event probabilities.
