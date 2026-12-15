# Interpreting the time windows

The data do not establish that directional imbalance forecasts the loss of recovery. The seven accepted backgrounds were the independent test units. Opposite phase perturbations and mesh repeats are related observations. This pilot concerns a synthetic ring and line. The control problem for magnetic hopfions remains open.

## What was actually observed

| Grid | Through | Scorable paths | Verified joins in those paths | First returns | Sustained returns | Recurrences | Mean total joined across scorable paths |
|---|---:|---:|---:|---:|---:|---:|---:|
| Primary | 180 | 14 / 14 | 12 | 0 | 0 | 0 | 56.23 |
| Finer | 180 | 11 / 14 | 9 | 0 | 0 | 0 | 53.95 |
| Primary | 240 | 14 / 14 | 12 | 12 | 12 | 0 | 69.83 |
| Finer | 240 | 10 / 14 | 8 | 8 | 8 | 0 | 65.98 |

These are finite-horizon counts at a common 0.2 sampling interval. The finer cadence of 0.1 gives the same counts. N7 positive on the finer grid has a verified join but an unresolved return at 198.6, removing it from the 240 analysis. N6 negative and both N8 arms on that grid had an unresolved edge before 180. The eight retained finer-grid joiners are a subset of the twelve primary joiners. All 28 final frames show one loop and one line. That single final frame cannot verify every intervening transition, loop identity or irreversibility.

All scorable first episodes remain open at 180. Thus each joiner's restricted first duration and total joined time are identical to 180.1 minus the first verified joined sample. Predictions of those labels at 180 cannot independently test re-separation. Among retained joiners, the observed first return is between 187.6 and 206.6 on the primary grid and between 184.2 and 206.0 on the finer grid. Completed episode durations range from 68.2 to 95.2 and 63.4 to 95.0 respectively.

## Primary forecast and checks

Adding current log A to current geometry, velocity and log J worsened first-join Brier by 0.00330 and 0.00386. The modest mean absolute error changes for onset (−0.067, −0.076) and restricted duration (−0.083, −0.094) were smaller than the common observation step. Aggregate errors can vary by a fraction of a step. These differences alone do not establish a stable effect.

For total joined time, the main change was −0.042 and −0.055. Leaving out one background at a time spans −0.360 to +0.117 and −0.435 to +0.150. Requiring complete quadruplets through 180 retains N1, N2, N3, N4 and N7 and changes the difference to +0.149 and +0.150. In a separate worst-case sensitivity, retaining every background and varying only the ambiguous samples on the finer grid gives −0.107, to three decimals, at both extremes. The comparison set matters more than allocating the small amount of unresolved occupation time. This calculation does not resolve the event labels.

A preselected auxiliary model projects log A onto the baseline features in the historical training sample and uses the residual. Its total-time MAE gains were 4.54 and 3.49, falling to 0.61 and 1.31 with complete pairs. Residuals for the all-path task hit the clipping limit for six primary and four finer inputs. Such a coordinate change affects ridge penalization, scaling and clipping. It adds no new raw measurement beyond J and A. This model merits a fresh transfer test with training and test domains matched.

The absolute-change model beat its signed counterpart for total time in the primary analyses. Yet only two paired total-time rankings survived the directional eligibility checks at 240, with neither response contrast exceeding its grid sensitivity. Total variation got both orders right. Current or net A got one right. The residual weakness count and fraction got neither right. These are two comparisons. There was no eligible pair with opposite sustained recovery or recurrence outcomes.

## Measurement checks and next experiment

Across 28,588 post-cutoff records including the time-104 checkpoints, 244 selected samples also underwent unscreened face reconstruction during the initial pass. A later coordinate correction recomputed every available wall margin and required the other graph statistics to match. Minimum observed separate-loop clearance was 12.87 against a limit of 3. This addresses direct wall proximity only. Total numerical energy drift reached 1.734 × 10⁻⁵ of system energy, enough to exceed the small N2 pulse. Paired drift differences were at most 0.361% of the added energy. Timing errors can still matter.

Seven finer-grid samples were unresolved at native cadence. Six gave graph problems. At the seventh both readers counted two loops. The second polygon's maximum diameter was 0.04774 in a grid of spacing 0.625. The small loop was not spatially resolved, and the prespecified two-state rule leaves this reading unknown.

The strongest design lesson comes from the initial nearest 30 labels. Nine labels met the J rebound definition out of 814 dips across repeated arms and grids. None retained the required smaller-scale loss there. Whole-ring flags coincided at only 46 of 267 locations flagged on either grid. The hypothesis of a hidden weakness at the encounter was not directly challenged by these preparations.

A next study should use a separate development sample to find a pulse sequence with an early dip and genuine J rebound in the encounter arc. Freeze the preparation before evaluating new seeds. Match J, motion, geometry and energy while leaving enough room for σ₂ to differ. Require a contrast that reproduces on a third grid. Align the follow-up window to each verified join and allow equal time for a sustained return and a subsequent relapse. Include every prospective trial and keep unknowns explicit. A lack of endpoint diversity remains an inconclusive experiment.
