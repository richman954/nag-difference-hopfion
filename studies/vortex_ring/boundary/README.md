# Which wall matters for a returning vortex loop?

These are dimensionless synthetic Gross–Pitaevskii simulations. The selected V2 and V6 backgrounds had late loop returns in the original cube. This is a sensitivity experiment on those cases. No magnetic material or experimental observation enters it. The separate audit of earlier predictions and the P2a pulse test use different cohorts.

## Main observations

The [forward-wall comparison](results/matched.csv) restarts V2a and V6a from the same time-104 field on each grid. Moving the forward face from 40 to 60 left first join times unchanged. Seven resolved returns shifted by 1.4–3.6 time units. The eighth was bracketed between 210.2 and 210.6. A simple fixed-endpoint echo at speed 1/√2 would add about 56.6. Other forms of boundary influence remain possible. Enlarging the domain at initialization had already changed the early state in [all 12 forward extensions](results/boundary.csv).

After the loop returned, a different boundary influenced the observed connectivity. In the [upper-face restarts](results/exit_face.csv), V2a reached multiple open lines at 297.8 and 298.2 in the original domain. With the upper face ten units farther away, a separate loop remained through 300 on both grids with both exterior fills. The new slab also changed the total energy. This late transition is distinct from another ring–line join.

The [P2a resolution check](results/p2.csv) separates a change in time step from a change in spatial spacing. For the undriven path, halving the time step changed joined time from 33.2 to 33.8. Reducing spacing at the smaller step changed it to 19.2. Numerical convergence is still open.

## Start here

* Download the [offline explorer](results/Boundary_explorer.html) and open it locally for the 22 domain timelines, rotatable polylines and the six upper-wall checks. The timelines count connected components directly. Raw changes can differ from the stricter edge criteria.
* [The endpoint index](results/endpoints.csv) covers 49 rows. Of these, 43 are fresh runs or continuations including repeated controls. The six original P2a comparisons are archival. Two extra recordings cover the early parts of the same V6 paths. They are not new cases.
* The short plans plan.md, added.md, escape.md and refinement.md distinguish the primary design from follow-ups. The extra restart checks were prompted by early drift between the original and enlarged domains. The upper wall experiment followed a late contact. Once we saw that V6 in the 90-unit cube was already joined at 104, earlier.py re-recorded both V6 enlarged cubes from 70 through 106 using identical initial fields. All 11 samples of each overlap match. Keep the prescribed 104–300 window for the primary analysis.
* reference/ contains selected data from the previous synthetic [clock and persistence work](https://github.com/richman954/nag-difference-hopfion/tree/b23081dea9beedf0895bf74567925046caf48e35/studies/vortex_ring). See [the pilot check](pilot_check/README.md) for the original eight paths and [the expanded audit](crosscheck/README.md) for the expanded cohort and 99-path duration audit.

## Replay the measurements

Use a Linux shell, Python 3.12, the packages in requirements.txt, GNU sha256sum and cmp. Node is optional for the JavaScript check. Run from `studies/vortex_ring/boundary`.

```sh
sh replay.sh
```

This validates checksums and the prior plan manifests, tests artificial cases, reads the saved traces, probes and ordered curves, then reconstructs 15 main CSVs, the HTML and six independent comparison tables in a fresh temporary directory. It checks byte equality and separately regenerates the prior pilot PNG. Exact rendering and floating-point output can depend on platform, installed fonts and library versions. The JavaScript test uses a minimal mock document. It exercises selections, time controls and geometry views without a browser.

## Recompute new fields

To stage only, or to generate new trajectories, use separate output directories that do not exist. Allow several GB of disk and a CPU supporting the compiler flags in simulate.py. The issued calculations used Linux, x86-64, g++ with OpenMP and C++17. Compilation uses native instructions and fast math. The PDE solve takes substantially longer than the saved-data replay.

```sh
sh rebuild.sh ../stage-only --prepare-only
sh rebuild.sh ../fresh-results
```

The fresh solve retains the original analysis sources. In the new directory only, it adds a copy operation to save the initial cube checkpoints and records late vertices before scratch samples are removed. It generates the 22 domains sequentially, repeats 12 forward and six upper-wall branches, runs three P2a paths at the new time step, and rerecords the two earlier windows. It uses the six previous P2a traces and does not recompute the historic comparison cohorts. Fresh mode relaxes cross-platform agreement with archived checkpoint and trace hashes. Same-run field identity, overlap and paired control checks remain in place. Compare numerical endpoints, without expecting new time logs or builds on other hosts to be identical. The full study was executed once with separate solver and extraction jobs. The serial re-solve entry point was staged and syntax checked. The saved-data replay is the reproducibility check for this checkout.

## Measurement definitions

The complex field satisfies i ψₜ = −[Δψ + (1 − |ψ|²)ψ]/2. The solver uses an even extension at boundary nodes, a centered seven-point Laplacian, symmetric splitting, and a degree-ten approximation of the kinetic exponential. Primary meshes use h = 5/7 and step 0.2. Fine meshes use h = 0.625 and step 0.1. Saved topology samples are 0.2 apart. Only the P2a intermediate setting varies the time step alone. Initialization uses the same laboratory phase coordinates and the same compact preparation adding six units. The forward and cube enlargement checks hash the initial field in the original volume. Extending the exterior changes energy. It can also introduce an initial disturbance.

Two graph readers use the same sampled underlying complex zeros. A separate state contains one loop and one open line. A joined state contains only one open line. A direct event requires a change in open length of at least half the ring length, loop-to-line gap at most two, wall distance over three and a new state lasting at least one unit. Gaps are vertex proxies. Clearance requires a gap at least two for six samples including both ends. The last observation censors any ongoing state. Unknown and multiple-open states stay distinct.

* first_join and return_sample require a direct sequence within the scoring window. independent_return checks a direct return even if the initial join is missing. supplemental_join uses the overlap-verified earlier V6 trace. first_observed_join records the first sample in a joined block spanning a unit, which might be the very start of the window. first_observed_separation can follow an unresolved sample. Blank event times indicate absent or unverifiable events.
* joined_time integrates the joined indicator by trapezoids in the stated window. delta_joined compares within the same study and mesh to the original control. first_complete_duration is the difference of the accepted first return and onset samples, including a verified supplemental onset when available. first_episode_sample_span excludes the two half-steps. observed_join_blocks counts runs of joined samples. It does not impute transitions. joined_plus_unresolved assigns all unresolved time to joined for sensitivity. Neither value bounds unsampled changes.
* Example V6a0c_B90 has a first joined sample at 98.2 and return at 200.6. The full midpoint episode lasts 102.4 while 96.5 lies in the preset window. The 5.9 difference is the interval from the estimated edge at 98.1 to 104. The first joined sample is 5.8 before 104. V6a0f_X60 has a disputed 107.4 frame. Its join remains unresolved and its independently detected return is 208.8. V6a0c_mirror has a disputed frame at 210.4. Its return lies between the last joined sample at 210.2 and the next separate sample at 210.6.
* The controls in exit_face change the upper z limit at 220 only in the two expanded branches. Their common period is 220–300. They begin separate. A terminal transition to multiple open lines is distinct from a renewed ring-line join. The force of the test is limited to the observation window.

## Table guide

* boundary, at220, intervals and states104 give time budgets and the ten individual match differences. Each 104 comparison uses the original cropped field. Gate failures remain in the dataset. early_check tracks the supplemental early recordings. matched compares the new x slabs and exit_face the new z slabs. late_faces records the nearest face for fine and enlarged cube runs.
* shifts compares loops by arclength, centering, scaling, proper rotation, cyclic shift and direction of tracing. Corresponding snapshots are at the same elapsed time from each reappearance. Shape agreement does not confer material identity. raw/ contains measured polylines, field summaries and trace data, not the entire field at every step.
* numerics describes sampled deviations from initial totals within each domain or matched restart. Diagnostic rows with zero mass are unmeasured placeholders. Conservation error is distinct from the physical change of domain and cannot certify a transition time.
* arrivals, signals and transport compare patch mean density and signed flux. Probes monitor x = 35, 30, 25, 20 at fixed transverse positions. Ordered differences require six consecutive absolute differences above the stated threshold relative to the same-grid control. Clean samples require minimum density above 0.7. Positive x flux points outward. The approximate energy current is −Re(conjugate(ψₜ) ∂ₓψ). For the descriptive transport window only, observed first joined and separate blocks define the limits, including records with an unresolved edge. The pulse source is unknown. The image-lag calculation mirrors the measured encounter midpoint in the forward face, uses the measured returning midpoint and long-wave speed 1/√2, and is retrospective.
* p2 and raw/p2_power.csv record the bridge between the prior grids. A geometry-dependent placement rule adds 35 energy units to each pulse branch at 112. The two previous grids and added bridge do not constitute a convergence study.
