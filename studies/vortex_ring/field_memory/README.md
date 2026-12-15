# Can ordered history improve an instantaneous forecast?

This study compares forecasts from current and historical measurements in simulated vortex encounters. No outside data or network connection is needed. Source baseline is the [prior GP study at 0a8ec67](https://github.com/richman954/nag-difference-hopfion/tree/0a8ec670266d589ebc149d0e49f5ab4c3e0b186c/studies/vortex_ring/memory/model) in richman954/nag-difference-hopfion, stored here as model/. Only the modules needed here are included. The original GP solver is transformed by simulate.py for the new line geometry, weak arc, output sampling and duration. All results use dimensionless synthetic fields.

## Short replay

Use Linux, Python 3.12, NumPy 2.3.5 and SciPy 1.17.0. With the requirements installed, run the following commands in this directory.

```sh
sha256sum -c SHA256SUMS
sh replay.sh
```

This checks the frozen protocol and the saved early observations, exercises masking and rotation tests, reclassifies all stored traces at two horizons, verifies the checkpoint comparison and late targets, refits the models with the same shuffles and rebuilds the CSVs in a temporary folder. It compares every score table byte for byte. On a different platform inspect floats if the last digits differ. No elapsed-time fields determine success.

## Full PDE rebuild

```sh
sh regenerate.sh
```

Allow several GB of temporary space and a multicore CPU. Built on Linux with g++ 14.2, OpenMP, native vectorization and single precision, 7 solver threads by default. This creates a fresh temporary path, rebuilds the solver, runs early integrations, checks the early data, evolves the fields, computes targets and repeats the scoring. Inputs can be regenerated from the seeds using designs(). The short replay uses compact measurements. Only a full rebuild regenerates the volume fields, extracted zero curves and currents. The rebuilt paths and files stay in the new temporary folder. Compiler and processor differences can change near-tie locations and near-threshold classifications. Run the short replay before the rebuild if you need the original measurements.

## Model and scope

The dimensionless model is i ψ_t = −Δψ/2 + (|ψ|²−1)ψ/2. It uses a centered seven-point stencil, mirrored boundaries, symmetric splitting and a degree-10 polynomial for the kinetic evolution. The primary mesh is 113 × 106 × 127, h = 5/7, dt = 0.2. The refined mesh is 129 × 121 × 145, h = 0.625, dt = 0.1. Both are coarser than the previous eight-run study's h = 0.5. The initial trial with h = 0.625 and dt = 0.2 was numerically unstable and abandoned before scoring. checks/unstable.csv records one example, with mass and energy only evaluated every ten units and at the final frame. The accepted simulations use different settings.

The ring lies in a plane normal to +x. Its positive transverse axes are fixed at +y and +z. At the chosen axial offset, the line initially obeys (y−y0)cos θ + (z−z0)sin θ = lateral, at four physical angles θ in quarter turns. This moves the open vortex without rotating the label convention. Configurations vary ring center and radius, line offsets, smooth phase background and a localized amplitude and phase preparation. Different sectors also change line length and wall geometry in this rectangular box. No forcing follows initialization. The 32 background draws use a blocked randomized design. Each sector has eight parents with two extra sibling trajectories. Suffix b reverses the local phase sign within that family. Suffix f is one of four planned grid checks. Suffix x is one of two additional reconnection examples chosen after seeing outcomes solely for sensitivity checks. No refined run enters the training or primary estimates.

J = |∇Re ψ × ∇Im ψ| evaluated at the interpolated core. Labels are equal arclength at 48, linked across time by normal projection, not material particles. Locations are starts of 30-label windows on a 240-label circle. One label spans 1.5 degrees of the reference coordinate. Angular positions are not labels of the final reconnection point. A half-overlap hit has cyclic error at most 15. Late low J averages log J over four samples at 97–100, trapezoid weighted. It is a *relative minimum*, which can exist even in an intact rebound.

See protocol.md for locked design, features and decisions. protocol.sha256 covers the pre-advance design, simulation and observation code, primary inputs and early measurements. Scoring code was written separately during later evolution. This is an internal design lock and grouped cross-validation, not an external preregistration or new external test cohort. Check the scripts for all post hoc choices.

## How to read the files

- records/inputs.csv lists all generated primary inputs. gate.csv lists the nearest individual point, whereas scores/cases.csv uses the nearest 30-label window. early.npz records only 0–48 observations. v contains current normal velocities of the ring followed by the line, derived from the GP generator at a single time. Tube samples use 12 directions per label. Inner and outer features are angular averages of density, radial current and radial phase gradient divided by radius. These are samples, not a closed-surface flux integral. shape.npz stores supplementary histories of ring curvature and line distance.
- Each trace.csv holds both readers' graph counts and geometry, not raw 3D fields. first_gap means a sampled, verified ring-to-line join, no_gap means intact rebound under the finite-time rule, and unresolved receives no binary score. Agreement of both readers on the same numerical field cannot exclude unsampled events. Each late.npy holds four future log J profiles for an eligible target. Restart hashes compare uninterrupted versus resumed serialized sparse field snapshots for one case.
- scores/metrics.csv, sectors.csv, predictions.csv and paired.csv contain parent-weighted scores and individual errors. A positive paired improvement favors the named model. MAE is cyclic absolute error. Brier is squared error in the clipped linear reconnection score. It need not be a calibrated probability. The learned constant minimizes training mean cyclic error. Fixed225 and Nearest reuse training frequency in the outcome column. D_shuffle and D_levels are average losses of retrained models, with no single prediction to report. counts.csv gives unweighted descriptive counts. sector −1 pools all four sectors.
- scores/shuffles.csv contains each permutation score. Interior-level permutations preserve levels and endpoints but change total variation. Increment permutations preserve signed net, total variation, endpoints, increment distributions, contemporaneous spatial structure and pairing, but the implied intermediate levels can differ. These are negative controls, not exchangeability tests. D resolves six eight-unit blocks and forgets order inside each block.
- scores/sensitivity.csv varies ridge penalties and truncates adjudication at 140, refitting on eligible training cases. scores/exploratory.csv tests geometry-only histories of curvature and line distance separately with 49 increment permutations each. margins.csv compares the lowest arc to its best completely disjoint competitor. fixed_site_audit.csv is an oracle diagnostic on the pooled sample. by_outcome.csv groups after classification for interpretation. All are supplementary.
- The four outer folds share training data. The stratified 10,000-replicate paired bootstrap resamples parent losses conditional on the trained fits and observed sectors. It does not include training uncertainty or support inference to other geometries or materials. Sibling pairs are never separate folds. A history effect could reflect incomplete observation, conditioning, regularization or noise. This comparison estimates predictive loss, not mutual information or a proof of dynamical memory.
- scores/tubes.csv is a supplementary held-out Brier comparison. Inner plus a listed channel means adding just that exterior measurement to Cinner. Radial current and phase are mathematically related. Correlated channels need fresh independent tests, preferably with equal boundary distances and current defined relative to the moving surface.

## Main finding

Of 40 trajectories, nine joined and 31 rebounded under the finite-time rule. At 140, 30 were still unresolved. Nearest distance localized every join case's later minimum to within one label but also did so in 12 rebound cases. Model C gave the lowest Brier score among the four prespecified models, 0.0630 against 0.0821 for D. The history model won against mean increment-shuffle loss but lost to C in every held-out sector. No useful location gain from chronology emerged. The numerical study does not establish that the present geometry is sufficient. In a supplementary check, distance history helped A and added little to C. This is a candidate proxy for current information.
