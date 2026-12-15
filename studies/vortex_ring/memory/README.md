# Does the history of a weak arc locate future deterioration?

**The initially weak site recovered locally and missed every late minimum.** The closest site at time 48 hit six of eight, but it always chose start 225. A constant guess did just as well. These four geometries do not establish an independent predictive advantage for memory or for proximity.

![Early recovery and locations of late low regularity](pilot.png)

## What changed from the earlier study

The [prior experiment](../forecast/README.md) found an intriguing change of rank. We went back to the eight original controls. Their weakest initial arcs overlapped the projected approach by 19–30 of 30 labels. None dipped below its own initial mean log J at integer times 1–38. The earlier pattern could not distinguish the two candidate locations or establish an actual decline followed by a recovery. See the [retrospective audit](records/legacy.csv).

Here the two arcs are half a ring apart. We prepared the same ring at two angles and two independent transverse translations, with both signs of local phase curvature at each setting. A positive amplitude envelope depresses J locally without changing the continuum zero set at initialization. Near the back of the ring a phase perturbation proportional to squared distance to the core creates different early histories. The initial energies in opposite-sign pairs differed by 0.0088–0.0118 model units. This is not an equal-work comparison. Each run evolves freely after initialization. No imposed field pulses occur at the cutoff.

The [design](design.md) and [early forecasts](records/locked.csv) were fixed before advancing the eight fields beyond 48. We used a 240-label ring, 30 consecutive labels per window and cubic normal projection between integer samples. Half-overlap means at most 15 labels of circular start error. The target is the **lowest average log J at times 97–100**, integrated by trapezoids. It contains no subtraction of an early J reference. This differs intentionally from the old primary deficit and avoids putting the history under test into the target value. Labels track geometry and do not specify fluid particles.

## What happened

| Geometry | Angle | Offset | Projected gap, + / − | Late start, + / − | Through 140 | Conditional follow-up |
| --- | ---: | ---: | ---: | ---: | --- | --- |
| 1 | −63.5° | −0.35 | 7.064 / 7.042 | 190 / 191 | Both rebounded | — |
| 2 | −63.5° | +0.35 | 5.773 / 5.758 | 219 / 218 | Both unresolved | Both rebounded by 180 |
| 3 | −60.5° | −0.35 | 5.769 / 5.748 | 219 / 219 | Both unresolved | Both rebounded by 180 |
| 4 | −60.5° | +0.35 | 4.455 / 4.439 | 224 / 225 | Both joined at 107 | — |

The projected distance between geometries 2 and 3 differed by 0.00388 and 0.00944 units for corresponding signs. The late starts differed by zero or one label. Current ring coordinates differed by about 0.45 RMS model unit and fitted velocities by about 0.011. Only one distinct pair of geometries passed the gap caliper, repeated for two signs. A matched gap does not fix the whole field or the approach velocity.

At every initially weak arc the early drop was 0.072–0.083 in log J. The positive preparations reached their minimum at time 1 and the negative ones at 3. All exceeded their time-zero level at each of 46, 47 and 48. Every paired reversal in phase sign changed total variation by 0.043–0.055 while changing net log J by less than 0.0027. The late peak shifted at most one label within any pair. No outcome switched. This rules against a large relocation effect of these particular preparations on this grid. It cannot resolve small effects or estimate what happens without recovery.

## Which measurement did best?

| Location rule | Hits out of 8 | Median error in labels |
| --- | ---: | ---: |
| Nearest line at 48 | 6 | 6 |
| Project the ring using velocity over 38–48 | 6 | 7 |
| Prior combined rule | 6 | 7 |
| Instantaneous field comparator, exploratory | 6 | 7 |
| Initial weakness | 0 | 113 |
| Current weakness | 0 | 109 |
| Deepest earlier drawdown | 0 | 113.5 |
| Greatest total variation | 0 | 115 |
| Largest net decline | 0 | 92 |

The prior combined rule projects the ring 50 time units forward. If any projected point is within six of the initial axis it chooses the nearest projected arc, otherwise the highest 46–48 reference. **Fitting motion over 38–48 already uses history.** The [single-frame alternative](snapshot.md) uses only the field at 48 and was added separately. Its initial stencil check failed and was corrected using the original seed cells. The post hoc constant and angle benchmarks are in [posthoc.csv](records/posthoc.csv). The closest-line rule has the smallest median error, but always selects the same start. Location accuracy cannot be interpreted as ability to classify reconnection.

Neither binary threshold won a meaningful prediction contest. At 140 only four trajectories had resolved. Both binary rules got those four right. Including the separately extended cases, the angle screen got six of eight correct and the projected-gap screen four of eight. Always guessing rebound would also get six. The recovery indicator never varied. Only one geometry reconnected, leaving no basis for a calibrated probability model.

Read [the mechanism and local certificate](mechanism.md) and [the next controlled comparison](next.md). This synthetic Gross–Pitaevskii calculation on one grid makes no physical claim about magnetic hopfions.

## Verification and data

The two readers trace interpolated zero crossings and plaquette winding from the same numerical field. A join requires adjacent contact, wall clearance, length transfer and persistence. A rebound requires the closed loop to remain distinct, wall margin greater than three, and mean separation over the last ten units at least one above a prior minimum. It certifies renewed separation on sampled times only. A separate checker rereads counts, timing, contact and persistence. The 180 runs restarted at the frozen fields and reproduced all 340 earlier rows per branch. Time 140 verdicts remain intact.

- [Results](records/results.csv), [location scores](records/scores.csv), [summary](records/performance.csv), [pair diagnostics](records/pair_diagnostics.csv), [early curves](records/curves.csv) and [local checks](records/certificates.csv).
- p and m indicate positive and negative phase curvature. The outcome codes first_gap and no_gap denote verified reconnection and intact rebound. An empty follow-up field means no extension. The replay includes early curve arrays, compact field and generator patches, four late samples per label, energy readings, traces and forecasts. It omits full volumetric checkpoints. Filenames in the lock files were made repository-relative without changing the hashed bytes.
- Use Python 3.12 on Linux. From this directory install the two packages in model/requirements.txt and run the following command. The replay also needs the sibling forecast directory. Plot regeneration uses Matplotlib 3.10.8 separately.

```sh
sh replay.sh
```

To recompute the PDEs from scratch with GNU C++17 and OpenMP, use an empty temporary directory. The standalone rebuild uses a centered stencil, single precision, native vectorization, reflecting walls, spatial step 0.5 and time step 0.1. Floating-point changes near a boundary can change outcomes. Compare the data rather than elapsed times or digests on different hardware.

```sh
PILOT=$(mktemp -d)
export PILOT
sh run.sh
echo "$PILOT"
```
