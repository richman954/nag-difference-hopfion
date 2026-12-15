# Spatial distribution and first reconnection

This is an exploratory synthetic test. Fix the analysis before opening any of the eight new first-reconnection traces. Earlier outcomes were known. The initial ring has radius 8, its center is offset 20 from the open line and the nominal impact parameter is 20 times the absolute sine of the initial orientation angle. All cases use spacing 0.5. Each angle defines a separate initial field in this family.

## Design

Train on seven earlier angle families. Include the 15 coarse grazing runs, four additional standard exterior variants (negative, early, reverse and shifted), and the 13 distinct alignment trajectories after dropping three repeated controls. Exclude fine repeats and the earlier remote drive which generated extra loops. The separate 29-trajectory study measured return *after* loop loss, with incompatible endpoints. Keep it out of this comparison. Score each old family by omitting that entire angle when fitting. Then refit using the old resolved outcomes only and freeze predictions for the eight new unforced angles of −68°, −63°, −61°, −59°, −49°, −40°, −33° and −28°. Do not fit any new outcome. Report the same screens using just the undriven controls as training observations.

All predictors end at time 60. Match control and driven branches by the exact initial field, and independently check sampled prefixes. Use the established two-reader classification at 260 times in 61–140. First sustained transfer of the closed loop to the open line is 1. Verified intact rebound is 0. Unresolved traces are neither. Exclude unresolved cases from fitting. Give fixed-forecast bounds on paired loss differences by allowing either endpoint for every unresolved trace.

## Features

- Threshold predicts reconnection on the less negative side of a single angle cut. Choose a midpoint between observed angles, or a constant class, minimizing training error with equal weight per angle. Average tied predictions.
- Angle alone is the orientation in degrees.
- Geometry and velocity add mean closure and transverse velocities over times 1–47 and 51–59. These computed core velocities use centered differences through 60 at the latest.
- Weakest adds the lowest mean log J over 30 consecutive time-48 labels, averaged over 58–60. Follow normal projection on consecutive ring geometries.
- Burden adds the mean positive percentage deficit in J over all 240 labels. Each label compares the geometric mean at 58–60 to 46–48.
- Distributed adds the probability that two independently drawn labels weighted by their deficits are at least 60 labels apart around the shorter ring direction. Include the same label as a possible draw. Define the statistic as zero for zero total deficit. The separation is by reference index, not current spatial distance.
- Primary contrast compares distributed to weakest. The comparison against burden isolates spatial arrangement beyond average loss. Assess against geometry and velocity too. No post hoc feature selection.

## Evaluation

For every model except threshold use logistic regression with unit ridge penalty on slopes, an unpenalized intercept and training-only weighted standardization. Each angle contributes a total weight of one in fitting and in scoring. Sensitivities use penalties 0.1 and 10. Lower Brier loss is better. Report losses by angle and leave out one test angle at a time as a sensitivity on the locked holdout scores. No significance test or claim of causal independence. Only two or more distinct angle families with verified opposite outcomes inside each family could support a replicated within-family comparison. Report the available opposite pairs, kinematics, energy differences and held-out ordering even if this condition fails.
