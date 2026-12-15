# Can we isolate a vortex’s weak direction?

**We could set the direction at one point. We could not sustain the contrast under matched conditions.** This synthetic Gross–Pitaevskii study extends the [scalar gradient study](../direction/Findings.md). It provides no evidence of a magnetic hopfion mechanism.

- The [original phase pairs](results/original_contrasts.csv) across seven backgrounds differed by at most 0.000658 in mean squared alignment at the cutoff. A value of one means the weak axis lies along projected separation.
- The [preparation experiment](DEVELOPMENT.md) used one development background, N1. Four preparations on three spatial grids plus a time-step check gave 16 short runs. The two modified orientations initially differed by 90° at the center while preserving the two local gradient strengths. Equal total work left [different density and current changes](results/preparations.csv). The nearest arc already failed the smaller-gradient match.
- At 92 one axis was unresolved. At 96 both center axes passed the [resolution checks](results/resolution.csv), but the contrast was below threshold. By 104 their separation was about 0.3°. In a retrospective [decomposition](results/decomposition.csv), the absolute alignment term was less than 0.1% of the absolute directional-strength difference on all settings.
- Neither orientation met the target rebound rule. The [frame checks](results/quality.csv) retained 35 ambiguous records and a separate [under-resolved extra loop](results/loop_check.csv) in 2,240 sampled frames. These runs cannot identify resistance to subsequent disturbance.
- A [retrospective sensitivity check](results/audit_joined_mae.csv) on earlier forecasts found that the residual model’s joined-time advantage depended strongly on cohort and penalty scaling. The original forecasts and masks remain unchanged.

Download the [illustrated numerical summary](results/Orientation_screen.html) to view offline. The analysis uses dimensionless measurements only.

## Replay the analysis

From the repository root in a Linux shell, run

```sh
cd studies/vortex_ring/orientation
sh replay.sh
```

The script uses Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, Matplotlib 3.10.8, unzip, sha256sum and diff. Other versions may change floating-point output or figure rendering. It verifies the package, checks the sibling direction directory, reads the saved arrays and traces, and regenerates the 19 files in results. It runs 16 regression tests and compares the results byte for byte. Analysis replay does not integrate a field. The earlier study has its own separate test driver. Keep Python assertions enabled.

The earlier inputs are in [direction](../direction/README.md) at commit 853c1739dc0a360434557813250d91cb1e255e2e. The archived solver/gp.cpp hash is 743f4d220213d6f37d6f40f57f7b2214cf9edc431a5ad56b8cacaf7b0c9c605c. Used g++ 14.2.0 and OpenMP with eight threads, single-precision grid state and the compile flags in prep.py. Plan hashes preserve local file versions and are not external timestamps. PLAN.md covers the older fields. DEVELOPMENT.md was written after a preliminary look at the older fields and before the new preparation trials. The forecast sensitivities, single extra-loop check and q decomposition are retrospective.

## What ran

1. The independent reader review_check.py used earlier forecasts, training rows and archived traces. It rechecked joined-time estimates, shared follow-up and the effects of clipping, scale and equivalent ridge penalties with the archived eligibility masks. No new late outcomes entered the preparation or measurement code.
2. measure.py used retained 3-D states to read the 14 initial fields and 28 cutoff fields in the seven original eligible families. The N1 time-step and finest-grid bases were regenerated through 88. recover.py evolved both original signs at four settings from 88 to 104 and required all available hashes to agree. That adds 38 distinct measured snapshots after deduplication, including the immediate kicks. Equality of saved ring positions, J, A and smaller scale was checked at extraction against archived arrays. The 80 old snapshots are separate from the 80 new ones.
3. prepare.py applied four conditions at each of four settings and ran the 16 short branches. Its work search included all 12 modified preparations before choosing the common dose. The verification script reconstructed the 16 immediate prepared fields from source fields plus changes and checked their hashes. One extra two-unit rerun of transverse f reproduced the three saved sparse-file hashes around 89.5. No post-104 evolution occurred. The original fields and earlier archives were left intact.
4. The 160 NPZ snapshots preserve checkpoints as hashes and measured arrays including cubic stencils, residuals, complex-field gradients, D, G, tangent, singular values, relative velocity, separation, directional quantities and diagnostics at radius one. Full field volumes are excluded. These arrays can reproduce the analysis without pretending to independently regenerate the entire PDE solution.
5. verify_graphs.py reads the 16 immediate sparse fields, the saved native graph records and the three local sparse snapshots of the unusual event. These two graph algorithms share a field. The replay verifies recorded classifications, not a second independent reconstruction of every sparse volume. A constant translation in the old graph coordinates is applied equally to vertices and the box when computing clearance.

## Reading the files

The [measurement bundles](data/) group the unmodified synthetic inputs by background and setting (N), or preparation and setting (P). The controls bundle contains the diagnostic frames and shared tables. The replay expands them into a temporary directory and checks the hashes of each individual file against inputs.sha256. The original three-dimensional volumes are excluded. The readable [result tables](results/) are available separately.

- c, t, f, x denote primary, halved time step, finer and finest. The same N1 state family is repeated throughout. The pre row is unperturbed. In timeline.csv, 88 means just after preparation. In original_arcs.csv the 88 row is the original pre-pulse state. Each data point is correlated with others from its family.
- original_arcs, original_contrasts and original_resolution describe all earlier accepted backgrounds. The closest arc is reselected by sampled nodes. The reference direction uses closest piecewise-linear separation. Velocity and nearest-node alternatives are recorded separately. A numerical validity flag in a single snapshot only checks degeneracy. Cross-setting eligibility is in resolution.csv.
- At a chosen point the new map uses the positive square root of (D⁺)ᵀ G_target D⁺, with D⁺ the pseudoinverse. The two nonzero target eigenvalues are prescribed on the same transverse plane. The positive map has determinant one. Apply its logarithm multiplied by a compact quintic weight, exponentiate, then apply the work-balancing phase with that weight. It is identity outside radius 4. The plateau preserves link current by the two-dimensional determinant identity. Compare the tabulated work, density and current in preparations.csv and the full changed patches in preparation. No matching of the integrated density was imposed. A global phase alone cannot perform this preparation.
- timeline and resolution use a common initial N1 reference from the primary setting, then project between adjacent snapshots. Interpolate D and directions before recomputing alignment. Never interpolate signed eigenvectors. The exact target control in preparations.csv evaluates the original interpolation point directly, so it can differ slightly from the tracked center. Restoration uses the original within-grid tracked log convention, relative to the pre-intervention field. Tracking is geometric. Only graph-valid prefixes qualify for a physical comparison.
- contrasts uses first minus second for squared alignment. match uses second minus first for signed differences and absolute values for angles and distances. worst is the largest tolerance fraction across original arc features. For the magnitude comparison it omits logsv, retaining the signed difference for inspection. decomposition is transverse minus parallel. At the tracked center, q = (1-a)σ₁² + aσ₂². The relative contribution in its final column is a ratio of absolute magnitudes, not a statistical variance or a causal fraction.
- quality and immediate record eligibility, mass and energy drift and the frame counts. The 35 ambiguous readings are separate from the one two-loop result. preparations.csv uses unknown for their union. loop_check records the short diagnostic. Current RMS is an Eulerian link diagnostic relative to the base field. The reference zero of energy is the discrete Hamiltonian at 88. Control-subtracted drifts remove the corresponding free evolution. No grid comparison is a rigorous error bound.
- audit_joined_mae, audit_equal_lag and audit_checks belong to the earlier campaign. A one-loop and one-line return does not establish identity, permanence or resistance to a later probe.

## Optional solver work

The procedure below is separate from replay and requires several GB of free disk, a compatible compiler and CPU, and a fresh directory. It regenerates earlier accepted fields in place of reading retained checkpoints. It is supplied for portability. This complete alternate regeneration route was not run end to end. The actual run used retained fields where available as described above. Exact hashes are architecture dependent and a mismatch stops the run.

```sh
set -eu
src=$PWD
work=$(mktemp -d)
cp -R "$src/../direction" "$work/direction"
mkdir "$work/orientation"
cp *.py env.sh "$work/orientation"
cd "$work/orientation"
unset PREEXISTING
export PRIOR="$work/direction" AXIS_TMP="$work/solver"
. ./env.sh
python rebuild_early.py
python prepare.py
python review_check.py "$PRIOR" results
python analyze.py
python verify_graphs.py --extract
python decompose.py
python report.py
diff -qr "$src/results" results
```
