# When does a pulse stop helping?

A synthetic Gross–Pitaevskii ring approaches an open vortex line. We tested one exterior phase pulse at five moments on the same independently evolving background. All four held-out cases benefited from the time-80 intervention. At 112 both pulse locations advanced the first join on all four backgrounds. The time-104 results depend on placement. These are conditional results for one actuator and one observation horizon. They establish no magnetic material result, universal loss of controllability or singularity.

**[Download the interactive response map](atlas.html)** and open the file locally. Select a cell to see the observed shift, the calls made before intervention and the field readings. The [case table](results/cases.csv) contains all 63 trials. The [frozen test predictions](raw/test_forecasts.csv) include all three scores for each model. A lower three-class Brier loss is better.

## Held-out primary grid

| Pulse time | Trials | Intact rebound | Delay ≥ 2 | Neutral | Advance ≥ 2 | Unresolved |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 80 | 4 | 2 | 2 | 0 | 0 | 0 |
| 88 | 8 | 5 | 2 | 0 | 0 | 1 |
| 96 | 8 | 2 | 4 | 2 | 0 | 0 |
| 104 | 8 | 1 | 1 | 4 | 1 | 1 |
| 112 | 8 | 0 | 0 | 0 | 8 | 0 |

At 104 the fixed pulse outperformed the recentered pulse in all three resolved pairs. In two pairs it delayed the join by an extra 3.8 and 2.2 units. In the third only the fixed placement produced an intact rebound. At 112 all shifts were negative on the primary grid, ranging from −3.4 to −2.0. The placement difference was at most 0.6 units. Requiring a four-unit advance removes every harm classification. See [placement contrasts](results/placement.csv), [timing](results/timing.csv) and [threshold sensitivity](results/sensitivity.csv).

All 36 primary test trials had a loop again at 180. A final snapshot would conceal the known joins. We used two graph readers on the same simulation. An intact rebound requires uninterrupted separation in sampled data, clearance and renewed separation. A strict join requires contact, length transfer and persistence, with a clean two-component prefix, as defined in the [parent study](../transport/README.md#what-counted-as-a-join). For D45 at time 88 the moving trial had a 0.2-unit contact. At 104 the moving trial had an ambiguous frame at 145.8 before a sustained join. Both remain unresolved in primary scoring. The development trial D04 at 112 with a fixed pulse had 0.8 units of initial contact and a later 9.4-unit join. It also remains unresolved. The [contact audit](results/contacts.csv) and [alternative labels](results/later_contact.csv) show the effect of considering later intervals independently.

## Forecast quality

The [development calls and original protocol](https://github.com/richman954/nag-difference-hopfion/commit/95f2ed4f46b4942d23ef21b75550307c686858d8) preceded those interventions. The [held-out and finer-grid forecasts](https://github.com/richman954/nag-difference-hopfion/commit/c01f21b5468189130819ab50f3e71d1f2f6d9ab8) preceded both evaluation batches. Scoring uses the compact measurements. The relevant [design](protocol.md) and [forecast definitions](forecast_rules.md) are included here. These commits document internal sequencing. No external preregistration is claimed.

| Model | Three-class loss | Correct out of 34 |
| --- | ---: | ---: |
| Pilot timing rule | 0.4603 | 26 |
| Fitted time alone | 0.4016 | 19 |
| Geometry, velocity and proposed location (B) | 0.4374 | 20 |
| B plus current field | 0.4148 | 20 |
| Add signed changes to current field model | 0.4144 | 19 |
| Add total variation to current field model | 0.3933 | 21 |
| Add both types of change to current field model | 0.3980 | 19 |
| Time and B | 0.4275 | 20 |
| Time and full field model | 0.3950 | 19 |

The full model lowered loss relative to B on [all four backgrounds](results/test_parents.csv). It called 35 of 36 trials helpful, missed all nine harmful outcomes and matched the correct count of an always-help rule. This forecast would be unsuitable as a stop signal. The pilot timing rule, which calls help through 96 and harm from 104, got the most calls right. It also made confident errors at 104. The total-variation model had the lowest probability loss among the listed models. Ranking secondary models is exploratory.

We checked several alternative explanations after predictions were locked.

- [All nine assignments of two ambiguous outcomes](results/bounds.csv) leave the full model ahead of B by 0.0273 to 0.0398. Its gain relative to time alone spans −0.0091 to +0.0053. These are completion bounds for fixed forecasts. They do not describe uncertainty across populations.
- [Zero-column controls](results/shrinkage.csv) isolate the change in ridge scaling when adding features. Padding B to the same width as the full model made its loss worse. This check cannot exclude other correlated predictors.
- [Radial gradients](results/gradient.csv) are the difference between outward-positive moving-frame net sidewall means at radii 2.5 and 1.5 divided by their unit spacing. All six primary backgrounds and the one finer repeat gave the sign sequence −, +, +, −, − at the five scheduled times. All 77 readings retained their sign with 96 directions instead of 24. The intermediate four-unit readings show additional changes. At a given pulse time the sign cannot explain differences between backgrounds. It is also negative at both 80 and 112.
- The [confusion counts](results/confusion.csv), [secondary comparisons](results/diagnostics.csv) and [constant forecasts](results/comparators.csv) distinguish probability error from choosing an action.

## Sampling and measurement limits

We screened [34 free trajectories](raw/screen.csv) in six independently seeded backgrounds. Within each background only the transverse offset changed. The first qualifying unforced join after 140 through 172 determined inclusion. The first two backgrounds supplied 18 development interventions and 17 resolved training examples. The four test backgrounds supplied 36 unique interventions at 104°, 159°, 193° and 251°. Inference is limited by four independent test backgrounds. The finer grid repeats the first of them. Do not treat branches, offset searches or grid checks as independent backgrounds.

Every pulse was applied separately on a copy of the unforced field at its own rolling cutoff. The initial time-80 location is shared. A fixed pulse stays there. A recentered pulse targets the current closest pair of samples using the same spatial rule. The center starts 12.5 units ahead instead of about 8.5 in the [earlier pilot](../transport/results/timing.csv) so the fixed support remains clear of the sampled cores. The compact negative phase pulse adds 35 energy units. Background preparation used work 6. The phase sign does not prescribe transport direction. The zero-work restart at 96 matched all 420 later sampled measurements.

The field acceleration is the Eulerian second time derivative from the semidiscrete GP generator. It is evaluated at the current core coordinates. It differs from the acceleration of a fluid particle. J is the norm of the cross product of the real and imaginary field gradients. Change features use three observations separated by four units, ending at the pulse time. The closest 30-label arc is selected again at each observation. Measured changes can include movement of this window. Signed change is the final reading minus the first. Total variation adds both absolute increments.

## Numerical checks and interpretation

The [refinement](results/refinement.csv) repeated the 104° background on the 129³ grid with step 0.1 instead of 113³ with step 0.2. The first unforced join moved from 144.2 to 149.6. All eight pairs resolved on both grids agreed on help, neutral or harm. Five early delays became intact rebounds. The refined moving pulse at 112 produced a 0.8-unit contact, followed by a later 22-unit join. The initial contact failed the persistence rule, so that ninth comparison is unresolved. This one refinement changes both time step and spacing and does not establish convergence.

The main unresolved question is whether the observed response changes reflect absolute timing, the encounter phase or propagation from the pulse location. The next experiment should vary the initial axial separation to reach comparable geometries at different times and independently change pulse travel distance. Keep time-only, geometry and velocity, and field-based forecasts as separate comparisons. Evaluate missed harmful interventions explicitly.

## Reproduce

Use Linux, Python 3.12 and NumPy and SciPy pinned in [the transport requirements](../transport/requirements.txt). The control scripts import the neighboring transport solver, current measurement and topology readers. Keep both directories together in a checkout.

```sh
cd studies/vortex_ring/control
python -m pip install -r ../transport/requirements.txt
sh replay.sh
```

The replay checks the manifest, original locks, screening sequence, both topology decision procedures, the sampled cutoff, pulse identity and work, training separation, all predictions, scores and the HTML response map. The optional old-field test needs the earlier transport solver volumes. The replay starts with compact observations and traces. It does not integrate the PDE or regenerate the full states. The [trajectory inventory](results/trajectories.csv) covers 34 screening runs, one additional refined control and 63 interventions. The [zero-work continuation](raw/zero_work.csv) is separate.

For a full solver rerun use `sh rebuild.sh` with a C++17 compiler, OpenMP support and several GiB of temporary storage. It starts in an empty location, uses the recorded generator and enrollment protocol, and prints the destination. Native compiler options, floating-point evaluation and hardware may change cases near the boundary. If a rerun loses the qualifying first refined control, the fine stage will stop instead of choosing a replacement. The program does not overwrite the published measurements.

The pulse and scoring rules are locked in [screening.sha256](screening.sha256), [models.sha256](models.sha256), [development](raw/dev.lock), [test](raw/test.lock) and [refined](raw/fine.lock). The constant forecasts, contact audit, angular check, omission checks, alternative label assignments and zero-column comparisons are secondary diagnostics. The pre-existing study indicated the direction of the early and late pulse effects on one selected encounter. It provided no observation at 96. The cutoff for the pilot timing rule was an interpolation.
