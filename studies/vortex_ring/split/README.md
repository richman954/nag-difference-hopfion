# Does splitting a pulse reduce delayed vortex deterioration?

Synthetic numerical experiment, 14 December 2026. The question is whether equal work delivered to two vulnerable regions leaves less geometric deterioration than concentrating it on the weakest region. The control has zero imposed work. J is the magnitude of the cross product of the gradients of the real and imaginary fields on the ring. J measures transverse regularity. No magnetic process, material lifetime or final topology is inferred.

## Files to start with

- `protocol.md` records the primary design, the stability correction, and the separate continuation chosen after seeing the first coarse results.
- `tables/results.csv` has one row per trajectory. `split_minus.csv` compares split with each other condition within the same starting field. Read 60–80 first. Negative differences favor the split branch. Relative percentages divide by the indicated comparator.
- `tables/geometry.csv` gives 35 selected integer observations from each field. `currents.csv` gives 61 samples at spacing 0.2 per site and measurement frame. `delivery.csv` and `strict_delivery.csv` score transport. `motion.csv` retains all 36 pairs.
- `tables/audit.csv` reconstructs labels from the exported ring geometry and measures gross additional and avoided shortfall versus control. `sensitivity.csv` compares temporal quadrature and partitions the three contributions to split minus comparator. `followup.csv` and `tail.csv` cover the separate finest-grid continuation.
- `measurements/` contains measured arrays and per-branch JSON metadata including the full-field SHA-256 before and after the primary period, dose, support clearance and geometry. Shared prefixes are stored once with U. `failed_fine.csv` retains the failed preflight diagnostic and never enters the results.
- `dashboard.html` is a template. Use the interactive HTML generated with view.py from unpacked measurements.

## Reproduce the analysis

Use a Linux checkout. Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0 and GNU coreutils were used. Keep assertions enabled. In the extracted directory run

```sh
python -m venv /tmp/vortex-split-env
. /tmp/vortex-split-env/bin/activate
python -m pip install -r requirements.txt
sh replay.sh
```

The replay checks the manifest, expands shared prefixes in a temporary directory, recalculates the tables and tests their bytes against the supplied CSVs. It runs manufactured controls and checks the energy assignment, classification of delivery, matching, time windows, spatial decomposition and consistency across independent calculations. It also rebuilds the interactive view in temporary storage. Differences in numerical libraries or CPU may affect final decimal places. To retain an independent view, use an empty working copy of the extracted folder and run

```sh
python pack.py unpack measurements data
python view.py ring.html
```

## Rebuild fields

With a C++17 compiler, OpenMP, the packages above, several GB of free space and an executable scratch directory, run `sh rebuild.sh`. The script creates a fresh working directory and prints its name. It does not use the archived measurements. It compiles the stepper, recreates all six unforced histories, applies the three assignments and the control within each block, measures the fields and reruns the analysis. It regenerates the corrected production settings only. Each drive branches from the same stored time-48 state. The full solver execution is substantially more expensive than the analysis replay. Native compilation may cause small cross-machine differences. The study ran in stages. The replay starts at extracted measurements and is a separate verification from the field solve.

The reference implementation follows the [preceding public synthetic experiment](https://github.com/richman954/nag-difference-hopfion/tree/3fb95e0b55f6d7cb911dda8e9afd3fd7b36a7a37/studies/vortex_ring). The original-spacing runs reused its two time-48 checkpoints. The optional rebuild creates fresh ones. The first fine preflight used 0.1 and was rejected before perturbations for gross energy growth. At the stable settings, concurrent work interrupted one initial field and one partial drive, which were restarted from initial conditions or the unchanged time-48 state. The suite then ran serially. No interrupted branch supplied a partial time interval.

## Definitions and interpretation

Codes take the form B, grid denominator (10, 11 or 12), absolute angle (63 or 59, both negative) and U, W, S or A. The domain spans 80 × 75 × 90 with reflecting boundaries. The ring radius starts at 8. Spatial step h equals 5 divided by the denominator. The solver advances the dimensionless Gross–Pitaevskii equation with a centered seven-point Laplacian, symmetric splitting and an order-10 polynomial approximation of the kinetic exponential. The two coarser meshes use a 0.1 time step, the finest uses 1/15. This is a sensitivity test and cannot establish an asymptotic convergence order.

U is undriven. W directs 1.26936 total energy to the weakest declining window. S divides the same energy equally between that window and the next predicted vulnerable window N at each of nine times. A directs it to a distant, initially healthier window. W, N and A in *site* columns refer to the corresponding windows regardless of intervention. The pulse train follows the earlier timing with 36% of its energy, chosen in advance of these branches to meet motion limits. It is a new dose. Each phase support is a compact ball outside the zero curves. For each dose a scalar solve uses the discrete energy change on a padded local subvolume. An unchanged outer layer makes the energy change identical to that of the entire discrete stencil up to roundoff. The later energy and mass checks independently use full fields. An energy balance does not provide an error bound on J.

The signed density current equals inward minus outward lateral current in the moving frame per area at radius 3. In the common frame every branch is measured on the undriven wall. Neither surface has end caps. Strictly positive current and positive change versus control must hold together for two time units. Durations in results.csv combine the moving and common tests at the same readings. Joint durations require both W and N at once. Delivery.csv also reports each frame separately. The strict sensitivity requires both currents to exceed 0.00002. A finite inward episode can have a negative whole-window integral.

Projection follows 240 geometric labels, without asserting material identity. Let r be the mean log J of a label at t=46,47,48. Shortfall is max(r − log J(t), 0). Averaging those shortfalls over all labels, then integrating by trapezoids on integer times, gives the primary whole-ring deficit. Each regional result in results.csv is an average over that region. The region contributions in sensitivity.csv include their fractions of the full ring. W and N each weigh 1/8. The other labels together weigh 3/4. Signed and absolute refer to the unrectified difference and its magnitude. Loss equals half the sum of those quantities when the sign is reference minus observed. The positive and avoided parts of a contrast in sensitivity.csv are computed pointwise after clipping individual deficits. Their difference reproduces the net contrast. Cancellation fraction is one minus absolute net divided by the sum of both parts. These are arithmetic decompositions, not proof of compensating physical flux.

Motion checks use only the prefix through 60. `motion_ok` tests the inherited centroid position, maximum and RMS centroid velocity, mean velocity and normal motion with and without centroid subtraction. `velocity` and `separation` test the open-line approach variables. `full_motion` further requires the early and subsequent histories of declining J and extent. Failure of that combined test can occur even for closely matched movement. The intervention itself can affect those later histories. No comparison was dropped based on that flag. Pre-normal response magnitude ratios and uncentered cosines use the motion difference from U over integer times 49–60. The post columns use 61–80 and have no role in pairing. RMS log J response is the root mean square of label-by-label differences from U. It is distinct from positive shortfall. The late endpoint is a finite-time test and does not certify relaxation. Repeated meshes, neighboring labels and times are dependent. No population probability or significance is implied.

## Additional checks on the follow-up

The primary comparison uses 60–80. The late comparison uses the finest mesh only, after an exploratory decision to continue all eight finest-grid branches through time 100. The trajectory reader required one closed ring and one open line at each integer measurement. This does not exclude events between readings. `tables/horizons.csv` gives the cumulative split difference at each possible endpoint, holding the start at 60. `horizon_effects.csv` compares the original trapezoids, Simpson integration and every-other-frame trapezoids or midpoints. These are dependent sensitivity tests. A sign change is evidence that the ranking is fragile. Neither estimated reversal times nor final snapshots should be used as forecasts.

All supplied CSVs use full precision values. The browser view works from local per-label shortfalls rounded to 1e−9 log units. Select 60–100 on the finest grid to see the separate continuation. W and N are adjacent, so they should not be interpreted as two isolated metastable regions. The second strongest causal control, dividing the same work between W and another site of different vulnerability at matched distance, has not yet been run.
