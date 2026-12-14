# Does distributed vulnerability predict first reconnection?

This is a synthetic, dimensionless vortex ring and line study. It investigates numerical connectivity in a Gross–Pitaevskii model. The results do not estimate magnetic hopfion lifetimes or any population probability. Read protocol.md for the frozen comparison.

## Repeat the calculations

With Python 3.12 and NumPy 2.3.5, run these commands inside this folder. No network or field solver is needed.

```sh
python -B checks.py
python -B evaluate.py --score
```

An optional second argument to evaluate.py selects a separate output directory. The code refits the historical cases, checks the saved coefficients to numerical tolerance and reconstructs predictions before scoring. The --predict option omits all holdout labels. Older families were selected adaptively. The holdout consists of eight additional angles sharing a common simulation model.

## Comparisons

- The archive contains 32 distinct simulations of seven initial fields. Twenty-four resolved, with 15 first reconnections and nine intact rebounds. Eight remained unresolved. Each family receives total weight one. The historical screen leaves out the entire test family, even when multiple interventions share that family.
- The new screen fixes every coefficient using only the older cases. Its primary results appear under `holdout_all_1` in scores.csv. Rows containing `controls` train on earlier undriven cases only. The final number is the penalty on standardised logistic slopes. No new angle is used to select a penalty.
- The simple angle threshold fitted to all earlier resolved families predicts reconnection above −62.625°. The angle-only logistic score measures a smoother relationship. The velocity model uses angle and both velocity components over two pre-cutoff windows. The weakest model adds the weakest arc, burden adds the ring mean deficit, and distributed adds the far-pair probability. The latter measures the placement of concurrent weakness after normalizing its total amount. A normalized draw from the same site twice counts as nearby.
- The six model columns in scores.csv are mean squared probability errors, or Brier losses. Lower is better. Delta names compare the distributed loss with the named baseline. Negative means improvement. The omit columns show how much the fixed difference changes when each scored angle is removed in turn. Bounds include unresolved endpoints at their best and worst labels without refitting. Neither calculation gives a confidence interval.
- The two historical opposite-outcome pairs share the same starting field and rebound case at −61.25°. Their imposed energies differ substantially. Both pass earlier trajectory and motion screens. The held-out distributed score ranks one pair correctly and reverses the other. Both differences are smaller than 0.00032. These cases cannot establish within-geometry discrimination. The angle threshold beat all fitted logistic scores on the earlier families. The modest historical benefit of adding distribution reversed at a penalty of 10.

## Files and provenance

- archive.csv and holdout.csv provide the velocities, weakest mean log J and 240 nonnegative site deficits. Labels are traced geometrically from time 48. The ordinal separation is along the shorter direction on that reference ring. It need not equal a quarter of the deformed arclength or a specified straight-line distance later. The profile values were stored to ten significant digits before logistic fitting.
- The separate labels files record the original trace SHA-256 and independent topology summary. Both zero-line and phase-winding graphs must agree on the required samples. First reconnection requires sustained loss of the loop with close approach, wall clearance and measured length transfer. Rebound requires an intact, interior loop throughout, the closest approach before 130 and at least one unit of separation gain averaged over 130–140. Inconclusive cases are explicitly retained.
- capture.py documents the optional extraction from earlier simulation archives. It needs the related motion, tracking and topology modules, those original arrays and NumPy and SciPy. Standard replay starts with the supplied compact exports. Exact duplicate earlier controls and two repeated S14 and S15 ramps are checked and counted once.
- coefficients.json holds six sets of fixed logistic transforms and angle thresholds. predictions.csv contains the six model forecasts for each case and fit variant. matched.csv holds the two admissible opposite pairs. In opposite.csv positive score differences rank the reconnecting case higher.

Protocol, implementation and coefficient hashes identify the frozen fit. These are integrity records, not third-party timestamps. Sensitivities remove or relabel evaluation cases only. No causal inference is warranted from conditional predictive performance.

## Results on the reserved angles

Five of eight outcomes resolved. At −68° and −63° the loop remained intact and separated again. At −59°, −49° and −40° the first sustained gap began at 108.6, 84.4 and 84.0 respectively. At −61° the loop persisted but the minimum gap was at 139, too late for a confirmed rebound. The first loop absences at −33° and −28° lasted less than one unit before other loops appeared. The latter two traces may include changes in connectivity. They fail this endpoint’s specific persistence test.

| Predictor | Mean Brier loss on five resolved cases |
|---|---:|
| Hard angle cut | 0.00000 |
| Smooth angle only | 0.11457 |
| Angle and velocities | 0.06274 |
| Add weakest arc | 0.05451 |
| Also add mean loss | 0.05453 |
| Also add distant-pair probability | 0.05003 |

The distributed score improved on the weakest model at −63° and −59° and worsened slightly on the other three resolved cases. The mean improvement of 0.00448 persisted when varying the penalty or fitting earlier controls alone. For all eight cases, assigning either binary class to each unresolved trace gives distributed minus weakest loss from −0.00329 to −0.00177 with forecasts held fixed. This sensitivity calculation does not turn the three unresolved traces into verified outcomes.

The hard angle cut classified all five resolved cases correctly. Four new angles lie outside the historical angle range and two of those are unresolved. The small improvement against one smooth predictive model does not establish an independent physical determinant or a general spatial advantage. The clearest next test is repeated, energy-matched opposite outcomes within several common initial fields.
