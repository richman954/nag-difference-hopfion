# Where does a vortex weaken next?

A synthetic Gross–Pitaevskii ring and line experiment. All quantities are dimensionless. These calculations are separate from the magnetic hopfion benchmark. They provide no experimental evidence about FeGe, no physical lifetimes and no singularity criterion.

**Several distant arcs often weakened together. Only one of eight rings showed a pair separated by healthier arcs on both sides.** A whole-ring score modestly improved a smooth probability model, although a single starting-angle threshold correctly classified all five resolved cases. The two pulse experiments also caution against equating a temporary improvement with lasting recovery.

See [the seven preceding studies](history/README.md) for the earlier measurements, including the tests of cancellation, boundary and mesh sensitivity, distant disturbances, flux, timing and spatial alignment. The older measurements have a separate standard-library replay. Repeated branches and frames are never counted as independent initial fields.

## 1. Predicting a location

At a field zero define J as the magnitude of the cross product of the real and imaginary field gradients. Smaller J can indicate a less regular zero curve. Finite positive J at sampled points cannot certify future connectivity. Closest normal projection follows 240 geometric labels around the ring. A window spans 30 consecutive labels.

Using times 38–48, rank all 240 possible window starts by present mean log J, retaining declining windows disjoint from the original weakest declining window. Score the first persistent disjoint competitor at times 49–60. It must lose more than 0.5% relative to its own 46–48 reference and fall that far below the original window, with a declining trend at three consecutive integer readings. The competitor can move between overlapping windows. A hit requires 15 shared labels at onset. See [design](design.md), [window scores](output/risk_map.csv) and [forecasts](output/locations.csv).

| Rule | Previous 20 qualifying events | Eight new starting angles |
|---|---:|---:|
| Weakest declining disjoint window | 10 | 6 |
| Steeper immediate neighbor | 3 | 8 |
| Fixed forward neighbor | 4 | 8 |
| Fixed backward neighbor | 3 | 0 |
| Steepest decline anywhere eligible | 5 | 4 |
| Six-unit projection | 9 | 6 |

All eight new runs qualified. The misses were −49° and −33°. The rankings held at 0% and 1%. The steeper neighbor and forward neighbor always agreed here. Holding orientation conventions and initial field family fixed can reward a directional shortcut. The earlier 20 events came from 29 trajectories with a different background design.

![Selected locations and a separated pair of weak regions](output/locations.png)

In the lower panel the curve gives the minimum three-reading loss at each window. Orange shading also requires a negative trailing trend. Dots mark a distant qualifying pair. The two weak arcs need not be equally severe.

## 2. Testing for multiple vulnerable regions

For this separate diagnostic each window is judged against its own history. Require the same pair to persist for three readings at least one quarter of the current circumference apart by shorter path between centers. All eight angles qualified at 49–51. Six had a pair with both loss thresholds newly crossed at the same sample, including three later than 49. Only −49° had two affected regions with a full window below or at threshold between them on **each** route, at 56–58. None met that spatial test together with simultaneous new crossings. Removing the mean log J at each time left no interrupted pairs at the primary threshold.

The first pairs had median straight-line distance 12.967 and median shorter path 14.587. The median within-frame correlation between the two metrics was 0.965. These nearly circular rings cannot discriminate propagation along the ring from transmission through the surrounding field. Simultaneous eligible pair-times accounted for 12.680%, versus 12.497% under circular timing shifts. The difference of 0.182 percentage points is descriptive. The windows and times overlap. See [definitions](distance/method.md), [individual pairs](distance/pairs.csv) and [sensitivity tables](distance/totals.csv).

## 3. Sustained signed delivery and subsequent recovery

At −63° and −59° branch from the same stored field at 48. U is unforced, T aims at the whole-ring forecast, A aims away from both vulnerable arcs. Nine phase perturbations at 48 through 56 add total discrete energy 3.526 per driven branch. The calibration field at −66° is excluded from the two tests. The unforced outcomes were known when running the trains. This comparison is exploratory.

Positive inward current is inward minus outward relative flow per lateral area of a radius-3 moving tube around the selected arc. The open ends prevent a mass-balance interpretation. For a qualifying episode, both the actual signed current and its excess over U must stay positive for at least two units at 0.2 sampling. Check the moving and common unforced surface separately.

| Angle | Targeted duration, moving / common | Distant duration, moving / common | Targeted deficit change through 60 / 68 | Outcome of U, T, A |
|---|---:|---:|---:|---|
| −63° | 3.4 / 3.8 | 0 / 0 | −19.0% / +15.6% | All intact rebounds |
| −59° | 3.2 / 3.4 | 0.4 / 0 | −18.3% / +15.9% | First gaps at 108.6, 108.8, 108.8 |

The actual integral over 48–60 remained outward in both targeted runs. The 48–68 integral was inward but smaller than U in both. The cumulative deficit integrates the positive part of the 46–48 reference mean log J minus the forecast window mean log J from 48. Compare with U over the same horizon. Relative J at 61.6 was 5.88% and 5.94% higher, then 6.74% and 6.66% lower at 64.6. These extrema were selected after inspection. A one-sample timing difference shared by both drives does not show a targeting advantage.

![Signed flow and relative local regularity at both angles](output/transport.png)

Gray shading spans the kick interval. The dotted line is the observation cutoff. Orange fill marks positive current, including later flow. The lower row compares the geometric mean J to the contemporaneous unforced value. The large reversal is visible only with follow-up.

The peak remaining energy discrepancy after paired subtraction at 60 was 0.158% of added energy. This does not bound errors in J. The targeted and distant drives matched the initial field and energy. They passed the relative velocity and separation tests but exceeded the whole-ring motion limit by factors of 1.324 and 1.328. Neither comparison passed the full deterioration and motion match. Pulse placement and later motion remain entangled. One spatial mesh was tested here.

See [train design and run exceptions](train.md), [motion criteria](motion.md), [delivery](output/delivery.csv), [motion](output/motion.csv), [response](output/response.csv) and [time series](output/series.csv). In delivery, O is the original window, N the forecast window, A the distant one and W the full ring. The dense sensitivity uses twice as many angular samples.

## 4. Independent endpoint classification

Fit the [specified models](conditional/protocol.md) on 24 resolved historical trajectories in seven angle families. Keep eight unresolved historical cases out of fitting. Freeze forecasts for the new angles at time 60. The spatial feature is the probability that two labels drawn independently in proportion to their positive J deficits are at least 60 reference labels apart. It measures arrangement after normalizing total deficit. The distance analysis above uses the actual deformed path.

The connectivity classifier reads 260 times from 61 through 140. It requires agreement of zero-line and phase-winding graphs from the same field, sustained loop loss after close approach, wall clearance and transfer of length to the line. Intact rebound requires a persistent loop and later separation. Two rings rebounded, three reconnected, and three remain unresolved. The −61° closest approach came too late. At −33° and −28° other loops appeared before the required one-unit gap persisted.

| Model | Held-out Brier loss on five resolved angles |
|---|---:|
| Historical angle cut at −62.625° | 0.00000 |
| Smooth angle only | 0.11457 |
| Add early velocity | 0.06274 |
| Add weakest window | 0.05451 |
| Add mean deficit | 0.05453 |
| Add spatial distribution | 0.05003 |

The last addition helped on just two of five angles. A fixed binary assignment of the three unresolved outcomes in every possible way still favors distribution over the weakest model by 0.00177–0.00329 averaged across eight. These are sensitivity bounds. The old matched opposite outcomes came from one field with unequal doses. No independent effect has been established. See [results and limitations](conditional/README.md) and [scores](conditional/scores.csv).

**Next test.** Use several starting fields near the outcome boundary. Split a fixed energy budget between two forecast sites and compare with one-site and distant placement. Match the motion response, vary mesh spacing and require a benefit after the rebound in the disturbance. Include an outcome-blind threshold on the presence of two separated regions. Score all randomized or assigned placements even when the desired transport fails.

## Reproduction

For the earlier record, run `python history/check_history.py` with the standard library. For the full analysis use Python 3.12 on Linux with the pinned packages. From this directory run

```sh
python -m venv /tmp/vortex-env
. /tmp/vortex-env/bin/activate
python -m pip install -r requirements.txt
sh replay.sh
```

The replay works in a temporary directory. It refits from archived features, checks locked forecasts, rereads topology traces, reconstructs concurrent weakening and compares every new analysis CSV and both plots byte for byte. Differences in numerical libraries, rendering or fonts can change bytes. The [optional solver rebuild](rebuild.md) starts the new fields from initial conditions and requires a C++17 compiler with OpenMP. The original computations ran in stages. The combined rebuild script is supplied for independent use.

The raw directory contains measured centerlines and J histories, extracted current tensors, phase and energy records, local follow-up and connectivity traces. It omits the full field checkpoints. The code uses a centered seven-point Laplacian with reflecting boundaries and symmetric splitting, mesh 0.5 and time step 0.1. Each starting angle defines a deterministic field in one common family. These are numerical case studies.

## Follow-up studies

| Study | What the comparison established |
| --- | --- |
| [Split vs concentrated](split/README.md) | At both angles on the finest mesh, splitting beat concentration over 60–80 and lost that advantage over 80–100. The control had less cumulative loss over 60–100. |
| [Dose and placement](dose/README.md) | Splitting also failed to beat half a dose at the original site over 60–100 at either angle. None of the eight driven fine-grid responses met the stability criterion. |
| [Forecast and fixed-angle contrasts](forecast/README.md) | A prior two-angle lookup found all eight primary locations. Transverse shifts changed the connectivity outcome at each of two fixed angles. One shifted ring joined before the scoring window, so its location was censored. |
| [History and hidden phase](memory/README.md) | Four geometries with two phase preparations each. The initially weak arc missed all eight late minima. A fixed location matched the six hits of the nearest arc. |

Each directory has its own replay. These are related investigations with overlapping starting configurations. Counts should not be pooled. The [next experiment](memory/next.md) is designed to change the encounter site physically and test whether earlier deformation improves prediction beyond an expanded snapshot.

## Relocated encounters and current measurements

The [completed comparison](transport_and_memory.md) includes the [field and history study](field_memory/README.md), [transport study](transport/README.md) and their individual replays. Keep forecasts of natural reconnection separate from the effect of intervening.

See [When does a pulse stop helping?](control/README.md) for the controlled timing comparison, [case table](control/results/cases.csv), [interactive response map](control/atlas.html) and pre-intervention forecasts.

## How long did the joined state last?

The [clock experiment](clock_state/README.md) tested 80 interventions against 19 controls. The [following study](persistence/README.md) counted each connectivity interval and extended the observation window in six new matched pairs on two grids. Download the [interactive explorer](persistence/results/Persistence_explorer.html) to rotate measured curves and inspect the timing of individual returns.

## Can a recovered ring retain a directional weakness?

The [boundary study](boundary/README.md) tested how moving the reflecting walls affects returns. The [directional study](direction/Findings.md) compared the two gradient strengths. Their product and ratio leave the spatial direction undetermined. The [orientation study](orientation/README.md) measured that direction directly and tested whether a rotation could be maintained while matching the surrounding field.
