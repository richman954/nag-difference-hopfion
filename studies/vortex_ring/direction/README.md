# Directional weakening in a synthetic Gross–Pitaevskii field

This is a numerical pilot involving a ring and an open vortex line. It tests whether a pre-event estimate of gradient imbalance adds predictive value to instantaneous geometry, motion and the area factor J. All quantities are dimensionless. These synthetic runs have no physical lifetime calibration.

## Main observations

[Results and limitations](Findings.md) · [Early predictions](raw/forecasts.csv) · [Observed paths](results/paired_paths.csv) · [Complete pairs](results/complete_pairs.csv) · [Offline explorer](results/Direction_explorer.html)

Seven of eight independently seeded backgrounds passed all matching checks on both grids. The two pulse signs and two meshes per background are repeated measurements. Forecasts were fixed at 104. At 180 every verified first join was still ongoing, so the recorded duration was determined by the onset time. By 240 every scorable joiner met the sustained return criterion. Four finer paths had [unresolved frames](results/unresolved_frames.csv) during extended follow-up.

Adding the singular-value ratio to geometry, velocity and the gradient product did not reliably improve prediction. The small reduction in total-time error reversed when all four paths per background were required to be readable. None of the initially nearest tracked labels met the full residual-weakness criterion. The proposed mechanism remains untested at the encounter itself.

## Reproduce the analysis

From the checkout, enter `studies/vortex_ring/direction` and use a Linux shell. The recorded environment used Python 3.12, NumPy, SciPy, Matplotlib and an optional Node interpreter. The Python versions are pinned in requirements.txt. Keep Python assertions enabled.

    python -m venv ../direction-env
    . ../direction-env/bin/activate
    python -m pip install -r requirements.txt
    sh replay.sh

This verifies hashes and tests the measurement code. It recomputes the archive labels, pre-cutoff gates, tracked summaries, case forecasts and family holdouts from the saved measurements. It then regenerates the results CSV files and offline viewer in a temporary directory and compares their bytes. Node 18+ enables additional interface checks with a mock document. Tiny floating point differences across libraries or hardware can break a byte comparison. This replay does not integrate the PDE.

For an expensive new integration, use a nonexistent folder outside the distribution on Linux x86-64 with g++, C++17 and OpenMP, several GB of free disk space and sufficient memory. The solver uses native vector instructions, single precision, fast math, even ghost cells and a split kinetic and potential update. Expect hardware-dependent changes. The stage check copies inputs and checks imports without integrating.

    sh rebuild.sh ../direction-stage --stage-only
    sh rebuild.sh ../direction-fresh

A fresh run measures wall margins in the corrected coordinate frame from the beginning. It creates its own prospective manifest, omits the legacy wall correction comparison and leaves the inputs supplied here intact. The older training subset is included in reference. Optional `source.py` documents how to extract it from the [preceding persistence study](../persistence/README.md). There is no need to run it. The low-level scripts for a single stage assume env.sh and the original working layout. Use the two drivers above for normal work. The compact data package retains measured fields on the core, graph records, diagnostics and hashes, with no full three-dimensional checkpoint volumes.

## Reading the experiment

- design.md, screen.md and predict.md describe the choices made in sequence. The eight backgrounds have independently seeded field perturbations and deliberately varied angles and offsets. They share a common class of initial conditions. At 88, both pulse signs start from identical fields within each grid. The discrete energy increment above that state is matched. All ten pre-event tolerances must pass on both grids. Upper limits on the differences of log J and log σ₂ also imply a maximum difference of 0.044 in mean log A. N5 fails the separate-ring requirement. The first qualifying level for N2 is 0.025 and for the other admitted families is 0.4. A primary-grid failure stops the corresponding attempt. No replacements were drawn.
- raw/backgrounds.csv, trials.csv, accepted.csv and gates.csv describe the sampling. The name N2p2c means family N2, positive sign, energy level 2 and primary grid. The sign can be p or m. Levels 0, 1 and 2 mean 0.4, 0.1 and 0.025. The two meshes are c with h=5/7 and time step 0.2, and f with h=5/8 and step 0.1. Both use a 90-unit reflecting domain. For N1 only, resolution contains extra readings t with h=5/7 and x with h=5/9, both at step 0.1. These stop at 104. See resolution.md.
- Each accepted case has a pre-pulse reading at 88 and readings at 92, 96, 100 and 104. The _obs files reselect the closest contiguous 30 of 240 ring samples each time. The _ring.npz arrays contain t, xyz, gap, J, s1, s2 and A. The two gradients of the real and imaginary parts form a 2 by 3 matrix. The ratio of its nonzero singular values measures anisotropy and gives no direction vector. tracked.py separately follows geometric labels. They are not material particles. The rebound criterion is given in predict.md. At a positive threshold, a recovered log J together with a sufficiently depressed log σ₂ mathematically forces an increase in log A. These three tests do not provide three independent pieces of evidence.
- The prospective manifest SHA-256 is 7ef5244fa99617398e70850c17323d67f9112afc24c0e66b60c959030ee5b526. It covers the pre-event data, sibling groups, models, event rules and forecasts before advancing eligible states beyond 104. The digest checks integrity. It is not a third-party timestamp. No refitting on new outcomes. The subsequent correction and resolution checks have their own manifests. Results tables and derived arithmetic checks were produced after observation.
- Frozen models used 78 free historical paths in 40 parent groups in an earlier 80-unit box. There were no unforced repeats to learn from. The exploratory recurrence_transfer task includes 16 more pulsed archival paths with one positive parent. Neither counts as a reliable estimate of recurrence risk. The 180 model is scored at 180 only. The 240 extension measures later outcomes and applies the preset paired order rules. It is never counted as a second independent sample.
- Each _trace records simultaneous-zero graph and phase-winding checks from the same field. events.py never sees J, A or forecasts. One open line with a closed ring is separate. A single open line alone is joined. A direct transition needs transfer of at least half the ring length, gap at most 2, ring clearance above 3 and one unit of persistence. This operational definition cannot identify individual material filaments. A qualifying return spans at least 20 with gap at least 2 for one continuous time unit. A later verified join after a return is a recurrence. Recovery and recurrence can coexist. These criteria describe finite observed time.
- See correction.md and raw/*_wall_audit.csv for the coordinate adjustment. All 104–240 traces use the corrected margins. The original prefix files retain old margins, with a conservative five-unit subtraction in results/wall_bounds.csv. Shared wall clearance does not rule out reflected waves. N1p0c was re-integrated from its frozen 104 checkpoint for the audit when its sparse snapshots had expired. Other continuations used their retained sparse samples. Agreement of the two graph readers is an internal validation on shared numerical data.
- The original manifest and first generated checkpoints are never overwritten in an analysis replay. The measurements and tests are synthetic throughout.

## Table guide

- results/paired_paths.csv is one row per sign and grid, with outcomes for both horizons. Blank cells mean an inapplicable or unresolved quantity. first_censored is 1 when follow-up ends during the first episode. Conditional zeros indicate a criterion was not observed by that horizon. The interval table retains all runs and endpoints, including repeated windows and finer cadence checks. Count each preparation once per comparison.
- results/forecast_check.csv compares each held-out prediction to the observation at 180. scores.csv contains Brier score or mean absolute error, with equal weight per background. Each mesh is evaluated separately. Lower is better. A_delta is JA minus J. Leave-one-family-out ranges and sign swaps describe sensitivity. No correction for multiple testing is claimed. The historical, c, f and native_f slices answer different questions. A constant outcome cannot test discrimination.
- Models J and JA contain the same nine geometry and velocity summaries. JA adds mean log A to J, which already contains mean log J. J_copy duplicates log J to test effective ridge reweighting. JA_residual uses the linear residual of log A on the baseline estimated within training only. Net and total variation are signed endpoint change and the sum of absolute increments respectively. The paired net contrast equals the present contrast since the initial state is shared.
- results/rank.csv and matched.csv require a consistent predictor ordering and a consistent response of at least one sample on both grids to score the paired rule. The extra grid flag compares each response contrast to the largest between-grid shift for either arm. No resolvable comparison is different from a wrong prediction. Tables contrast.csv, rank.csv and paired_accounting.csv use positive minus negative. The matching tables report negative minus positive with absolute tolerances.
- results/episode_accounting.csv and paired_accounting.csv check the decomposition of observed duration into the exit midpoint or horizon minus the entry midpoint. This diagnostic was added during follow-up. Occupation uses trapezoidal weights. The first verified sample time is reported without a midpoint adjustment. numerics.csv compares the largest saved energy drift relative to the post-pulse energy with both total and injected energy. Drift is a numerical diagnostic and cannot by itself estimate timing error.
- results/overlap.csv gives intersection divided by union of aligned labels by pair of resolutions. Sites, signs and grids are correlated. The label counts do not enlarge the sample of backgrounds. The explorer can be opened offline. Its late timeline uses the common 0.2 interval.

## Additional conservation check

The solver wrote mass and energy at ten-unit intervals from 110 through 240. raw/conservation.csv preserves these numbers. For each arm compare the energy with its own value just after the time-88 pulse. results/paired_energy.csv subtracts the two signed drifts before dividing the magnitude by the nominal added energy. This checks whether a large common drift cancels. It cannot bound trajectory error or establish convergence.

## Missing-data sensitivity

The locked performance summaries retain each independently scorable path and average first within a family. The paired rankings require both arms on both grids. After seeing the ambiguous N6 frame, an additional sensitivity analysis required the full four records from a background for each endpoint. results/complete_pairs.csv uses those complete groups with the same fixed predictions. It excludes close calls without interpolation. results/unresolved_frames.csv identifies every unknown frame at native cadence. The unresolved measurement stays visible on the timeline. No sensitivity analysis can restore missing evidence.

## Inspect the unresolved frames

A second follow-up diagnostic replayed N6m0f, N7p0f and N8p0f from their frozen time-104 states through 120, 199 and 188 respectively. The exceptions folder includes sparse complex-field records around the events plus the retained N8m0f records at times 116.0 through 116.5. inspect_edges.py reruns the unscreened simultaneous-zero and winding checks on these frames and requires each to reproduce the recorded trace. A file such as 01986.bin denotes time 198.6. The dtype is given in solver/topcheck.py. The geometry table uses maximum Euclidean vertex separation as loop diameter. In the N7 event, four vertices form a second polygon only 0.0764 grid spacings across. Keeping it unresolved avoids interpreting that feature as a well-resolved physical ring or retroactively erasing it.

The optional diagnostic can be repeated in a completed fresh run, if the cases are still eligible on your hardware. From inside the fresh folder use the following commands.

    . ./env.sh
    export RUN="$PWD/work"
    python inspect_edges.py --retain N6m0f=1190 N7p0f=1986 N8p0f=1163,1164,1876 N8m0f=1162,1163
    python inspect_edges.py

The point of the audit is to keep the original labels and inspect what the instrument saw. No diagnostic extrapolation or sensitivity analysis changes a fixed model or outcome.

## Input transfer

results/input_transfer.csv is a post-lock check of input range using the same family weights, linear projection and standardization as the frozen models. Values are training standard deviations before clipping. The column residual measures the part of log A unexplained by the J model inputs, with definitions fitted separately to all historical paths and to the subset of joiners. For the all-path task, six primary and four finer measurements fall outside the residual feature's ±4 clipping limits. The current features for the main J and JA models were all within those limits. Performance of the residual model needs a new test on comparable backgrounds.

## Unresolved occupation times

The additional occupation_bounds tables include the unknown samples without assigning a preferred state. For each trajectory, the minimum sampled joined time is the counted joined time. The upper bound adds the unknown time. For two fixed predictions, the difference between their absolute errors is monotone over that interval, so checking both ends bounds every intermediate assignment. Average these per-arm bounds within each family, then average over families. The 180 comparison uses all wall-clear paths with no multiple-open-line events and the same frozen forecasts. This calculation bounds the effect of unclassified sampled time alone. It does not bound unseen sub-step transitions, grid effects or binary recovery. The primary scoring rules remain unchanged.
