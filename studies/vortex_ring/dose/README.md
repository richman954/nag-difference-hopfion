# Dose and placement in a synthetic vortex ring

Numerical follow-up, 14 December 2026. All variables use dimensionless units. The question is whether targeting a second weak region adds protection beyond withholding half of a pulse train at the first site. Read protocol.md for the decision rules and sensitivity.md for the extra spatial averaging check. These were written before inspecting the new complete contrasts. The prior benchmarks and their limitations were known. The later comparison of spatial overlap in profile.py is exploratory.

## Reproduction

The replay starts from measured arrays. Use Linux with GNU coreutils and Python 3.12. From this directory, run

```sh
python -m venv /tmp/dose-venv
. /tmp/dose-venv/bin/activate
python -m pip install -r requirements.txt
sh replay.sh
```

The script verifies checksums, unpacks the common prefixes in temporary storage, recomputes all 14 tables, runs the independent calculation and 12 tests, and checks the HTML and CSVs byte for byte. Small numerical changes on another CPU or numerical library may affect decimal comparisons. To retain the results, in a clean copy run

```sh
export OPENBLAS_NUM_THREADS=1
python pack.py unpack measurements data
python analysis.py
python independent.py
python verify.py
python maps.py
python profile.py
python explore.py Dose_explorer.html
```


For a much larger, separate calculation run `sh rebuild.sh` with a C++17 compiler, OpenMP, Python packages above and several GB of free temporary space on a filesystem allowing execution. It reconstructs the starting states, all five arms and measurements in a fresh directory and prints its location. The solver uses native compilation. Independent hardware can produce different trajectories. Rebuilding fields and replaying a measured history answer different questions.

## Provenance and codes

The dimensionless Gross–Pitaevskii model, box, vortex–line geometry, zero tracking and phase source follow the previous split experiment, which built on [the synthetic ring work](https://github.com/richman954/nag-difference-hopfion/tree/3fb95e0b55f6d7cb911dda8e9afd3fd7b36a7a37/studies/vortex_ring). The order-10 kinetic polynomial and symmetric potential steps evolve a seven-point centered Laplacian with reflecting boundaries on 80 × 75 × 90. The angles are the two earlier starting configurations, not six independent samples. B1063 means spacing 5/10 and −63°. Other denominators are 11 and 12, the other angle −59°. The finest step in time is 1/15 and both coarser steps are 1/10. This study does not establish asymptotic convergence.

- U receives zero work and is the physical baseline in the model.
- D receives 0.63468 at the original weak arc alone. The second half is withheld.
- S adds another 0.63468 at N, the neighboring vulnerable arc.
- H instead adds 0.63468 at the mirrored, relatively healthier arc.
- W receives the full 1.26936 at the original weak site. It supplies the dilution benchmark.

In this run, U, D and H were computed for each grid and angle. The S and W trajectories came from the previous study. The four available original and finest-grid starting states were reused. The two intermediate starting states were rebuilt. Each U was rerun to add the mirrored flux detector. We checked the previous U against each rerun for identical times 48 and 80 field hashes, geometry and retained target currents. The optional full rebuild computes every arm from scratch. In S and W metadata the third detector refers to the earlier distant arc and is ignored throughout. All conditions agree on the first two arcs. Fresh rebuilds use the new mirrored third detector throughout. No outcome depends on the ignored third channels.

The phase driver places compact sources outside the core at fixed centers 7.8 units outward with radius 2.6. Each of the nine kicks solves for work using the discrete field energy. Identical work at W need not imply equal local flow or identical phase increments after the branches diverge. The H control has the same 30-label offset in the opposite direction. Its earlier log J was higher and falling more slowly. Neither local physical flow nor direction was randomized. The evolving variable is a synthetic complex field. There are no magnetic data or physical lifetime estimates.

## Measurements and table guide

J is the magnitude of the cross product of the gradients of real and imaginary field components at the zero curve. We track 240 geometric labels using normal projection on periodic splines anchored at time 48. These labels do not identify fluid particles. Each extracted geometry is required to have one ring and one open line. The measurements stop before any inferred topology change.

For each label first take the positive part of the difference of its 46–48 reference mean log J and its current log J. Mean these over the ring and integrate at integer samples by trapezoids. The result is geometric shortfall integrated over time, not energy. Each window uses both endpoints with weight one half. The last interval 97–100 therefore covers three time units.

- balance.csv contains raw deficits by arm, the reduction W − D, the added cost S − D or H − D and the reduction W − S. Only the additive differences share a scale. The half_to_split_savings_pct column is 100 × (W − D)/(W − S) and is an improvement fraction only if W exceeds S. The percentage cost relative to savings has denominator W − D. An unused dose is a lower-energy comparator.
- pairs.csv uses first minus second. Percentages divide by the second arm. Left and right sums and alternate integer sampling are numerical sensitivity checks. Regional components are divided by 240 and sum to the whole contrast. Additional and avoided differences are rectified separately at each label and time.
- placement.csv checks location, slope, arc length, chord and source separation at assignment. actual.csv checks energy, mass, nearest ring–line distance and simultaneous delivery at every targeted site. Paired errors compare full-field energy against U after subtracting the assigned work at 60, 70, 80 and, on the finest grid, 90 and 100. This is no bound on J.
- transport.csv uses the moving and U-reference lateral walls of radius 3 with no end caps. Signed net is inward minus outward per unit area. A delivery episode requires positive actual and excess inward current at the same times in both frames at every assigned site for at least two units. Strict repeats the test above 0.00002. Samples are spaced by 0.2. The full-window signed integral can be negative despite a passing episode. The finite-difference current implementation is in sharp.py.
- motion.csv retains all 60 pairs. The inherited six limits in motion.py use data through time 60. Relative velocity and approach separation have distinct checks. The full_motion flag also requires agreement in evolving deterioration. Because interventions can change deterioration, no comparisons are dropped using that flag. Pre-normal sizes and cosines are U-subtracted RMS and direction comparisons over 49–60.
- curves.csv and windows.csv retain the absolute shortfall and its components. The largest share is the largest cyclic sum over 30 fixed labels of the time-integrated positive profile divided by the total. Mass is that same numerator divided by 240, in deficit units. Extra and avoided refer to pointwise differences against U. Missing shares have zero denominator.
- settling.csv and residual.csv implement protocol.md, with persistent holdout requiring the same spread cap relative to the earlier candidate mean. U is the reference. Only the fine trajectories reach this test. Blank settled data mean unresolved. A rejection in this window does not rule out a later plateau. sensitivity.csv repeats the test after cyclic averaging or ring averaging, with its own earlier peak.
- maps.csv groups five adjacent labels per tile. profile.csv compares normalized loss distributions without rotation. Overlap is the sum of the pointwise smaller normalized values. The overlap in labels between two maximizing arcs is separate. The profile comparison was chosen after observing the fine trajectories.
- independent.csv reconstructs labels from sampled xyz and J using the same geometric tracker and independently computes the deficit via the signed–absolute identity and explicit endpoint weights, plus plateau spread and shift. It is a check on the analysis, not an independent PDE solver.

The measurements folder contains losslessly packed .npz arrays and per-run JSON metadata with work, centers, field hashes and spacing. The algorithm never assigns a zero for missing post-settlement loss. No estimate of the probability of reconnection follows from these data.
