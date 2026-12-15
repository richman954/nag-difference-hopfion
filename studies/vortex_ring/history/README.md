# From local recovery to whole-ring forecasts

**A decline in one part of the vortex can reverse even when the vortex later reconnects.** The experiments below ask whether transport through the surrounding field explains that temporary improvement. The strongest reason to look beyond the original weak arc came from a location test. In an earlier panel with 20 qualifying events, the chosen neighbor overlapped the next deteriorating arc in 3 cases. Searching the whole ring for the lowest declining value of J gave 10 hits. That broader search was exploratory.

![Two mesh comparisons of inward flux, and six rules for locating the next weak window](history.svg)

## What was measured

These seven studies extend the project's vortex persistence analysis in `docs/vortex_persistence.md`. They use a **synthetic, dimensionless Gross–Pitaevskii field** with a vortex ring and an open vortex line. At a zero of the complex field ψ, the geometric score is `J = |∇Re ψ × ∇Im ψ|`, the product of the two transverse singular values. Normal projection follows 240 ordered geometric labels around the ring. Individual fluid particles can move past those labels.

The moving surface measurement uses the Reynolds transport theorem. With outward normal **n**, the relative density current through the surface is `q = [Im(ψ* ∇ψ) − |ψ|² v_wall] · n`. Integrate the positive parts of −q and q separately for inward and outward transport. A local sidewall has open ends, so its flux alone cannot determine the change of enclosed mass. An increase in one-way inflow can coexist with a larger increase in outflow.

The observation cutoff was **t = 60**. Later records distinguish three questions.

- Did J recover on a selected arc? The reference window and follow-up vary by experiment.
- Did the ring reconnect? The grazing tests use two separate readers through 140. A first gap requires a sustained loss of the closed loop near the line, adequate wall clearance and transfer of length to the open line. A verified intact rebound requires a continuous loop and subsequent separation after a minimum before 130. Ambiguous cases remain unresolved.
- Was a loop present again at 130–140 after an earlier gap? The return test also requires a corresponding density tunnel. It cannot establish the identity of the loop.

## Seven experiments in order

1. **Interrupting the surrounding field.** A nine-site probe response, normalized to its initial mean absolute log-J difference, fell below 2% by 56 in 12 runs spanning two box sizes, two drives and three meshes. Removing the exterior difference lifted the response to 3.43–4.87% at 58, versus 0.62–1.19% intact. All fell below 2% again by 60. Two controls that edited only the transition shell also crossed the threshold. The editing procedure could itself generate a transient. See [Recovery_results.csv](Recovery_results.csv).

2. **Remote phase disturbances.** On a new field and its complex conjugate, a linearized forecast along the evolving control predicted all 30 signed response directions. Pooled relative error was 0.0030 versus 0.4563 for the best identical prediction for both currents. Conjugation reverses circulation as well as exterior current. In 17 of 54 trials with effectively zero added energy, changes in log J and the log of the smaller singular value had opposite signs. These tests concern short-term sensitivity. See [Remote_results.csv](Remote_results.csv) and [holdout_scores.csv](holdout_scores.csv), using 20 steps per unit time.

3. **Attribution under a uniform phase change.** A uniform phase-speed offset of +0.020 left the total predicted rate invariant while reversing the sign assigned to the far region in 139 of 360 samples. Samples include two geometric measures, repeated times and related meshes. This ambiguity motivated a phase-invariant current measurement. See [Phase_rates.csv](Phase_rates.csv) and the separate finite-probe [forecast_scores.csv](forecast_scores.csv).

4. **Whole-ring transport.** Among the tested history matches with opposing outcomes, only S14 and S15 qualified, repeated at two spacings. They shared a background but received unequal exterior work. S14 rebounded intact. S15 first lost its loop at 113.8 and 114.0 on the two meshes. The sign of their mean surface inflow difference over 56–60 reversed with refinement at radii 3 and 4. See [Flux_measurements.csv](Flux_measurements.csv) and [Flux_pairs.csv](Flux_pairs.csv). Differences are second minus first. Unprefixed flow columns use a smooth layer around the surface.

5. **Transport at the weakest arc.** Select a declining 30-label arc at 48. Five energy-matched drives per mesh all restored the arc at 70–72 relative to both 46–48 and 58–60. On each mesh, four fell below the 58–60 baseline again by 80–82, two had a later first gap and three had unresolved topology. Greater inflow agreed with greater early gain in 5 of 10 coarse pairs and 7 of 10 finer pairs. Only 3 of 10 inflow orderings survived refinement. Among separate opposite-sign pulse pairs, only the low dose passed the full screen on both meshes. Its higher inflow went with slightly less gain. See [Local_results.csv](Local_results.csv) and [Local_pulses.csv](Local_pulses.csv).

6. **Earlier arrival.** In the adaptive low-dose comparison, launches at 48 and 52 reached the moving detector at 52.0 and 56.2. Arrival required three successive readings at least 0.00005 above the control, spaced by 0.2. Neither crossed on the shared control surface. Earlier delivery reduced accumulated deficit over 60–71 by 0.455% and 0.461% relative to the later launch. All 22 trajectories began sustained recovery at the same time within mesh, 67.0 or 67.1, and held through the integer checks to 92. This study had no topology endpoint. See [Arrival_results.csv](Arrival_results.csv) and [Arrival_pairs.csv](Arrival_pairs.csv).

7. **Aiming at a predicted neighbor.** At each of four angles, compare the undisturbed branch U with three drives of added energy 0.003 aimed at the original weak arc O, the steeper adjacent arc N or a distant arc A. All 12 drives preferentially increased positive excess inflow at the assigned arc. Including decreases made cumulative excess one-way inflow negative on every driven arc in its moving frame. Targeting N beat A on the neighbor's 60–71 deficit in just one angle. No drive switched the classification. Angles −66° and −64° rebounded intact, while −54° and −60.5° reconnected. Denser sampling moved the latter first gap from 134.0 to 133.4. The adaptive launch at 43 used the known 48 geometry. Its apparent delay of neighbor weakening reversed when the threshold rose from 0.5% to 1%. See [Alignment_results.csv](Alignment_results.csv), [dense_topology.csv](dense_topology.csv) and [Alignment_earlier.csv](Alignment_earlier.csv).

## Two retrospective tests on the same 29 trajectories

The earlier −30° panel shares eight background settings. The two tests answer different questions.

**Location.** [Alignment_forecasts.csv](Alignment_forecasts.csv) compares 30-label windows selected from data through 48. A competing window must be disjoint from the original, declining, and more than 0.5% below both its own reference and the original arc for two time units. The selected neighboring window hit all four controls in experiment 7. In the earlier panel, nine runs lacked a qualifying event by 60 and have blank hit flags. The other 20 are the denominator in the chart. A hit requires at least 15 shared labels. The whole-ring rules were added after seeing poor transfer to this panel. The scores describe **where** deterioration occurred, conditional on an event.

**Loop return.** Every trajectory later had a gap. The [snapshot predictions](snapshot_predictions.csv) hold out one entire background family at a time. The Brier loss is mean squared probability error on 12 returns and 6 absences. Eleven unresolved cases are excluded. At radius 3, adding both whole-ring flow directions to geometry, velocity and deterioration features increased loss from 0.24533 to 0.27937. A separate comparison including centroid speed started at 0.18994. Adding inward transport per area on the weak arc selected at 60 reduced that loss to 0.13229. This exploratory snapshot cannot establish temporal order or forecast a first reconnection.

## Numerical limits and replay

The alignment study used one spatial grid. [Energy measurements](energy_drift.csv) show absolute drift as large as 0.007794 after 60, exceeding the 0.003 pulse. Subtracting the contemporaneous control left discrepancies below 1.16% of the pulse. Small contrasts still need refinement. Repeated times, dependent pairs, branches and mesh checks cannot count as independent backgrounds. These simulations establish no physical mechanism in magnetic hopfions.

Run from this directory with Python 3.9 or newer. Only the standard library is required.

```sh
python check_history.py
python check_history.py --write
```

The first command checks the archived measurements and figure. The second also regenerates the SVG. The importable functions in [check_history.py](check_history.py) recompute pair contrasts, dose spreads, phase identities, timing differences, energy discrepancies, Brier losses from stored predictions and location hits from cyclic indices.

The tables preserve selected columns from the study outputs. The snapshot table joins probabilities by case and family after verifying labels. Pulse pairs use the tracked arc at 48 and radius 3. Blank fields denote unavailable measurements or inapplicable tests. The study-specific solvers, field checkpoints and topology traces remain in the original replay bundles. This compact check starts from saved measurements and labels. It does not rerun the PDE, refit the forecasts or independently reconstruct connectivity.
