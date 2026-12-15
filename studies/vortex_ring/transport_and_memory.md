# Vortex memory and transport before reconnection

A ring approaches an open vortex line in a dimensionless Gross–Pitaevskii simulation. Which measurements help predict a join? Does the predicted outcome also tell us whether a pulse will prevent it?

The two experiments below use only synthetic fields. They provide no magnetic material parameters, hopfion lifetime estimates or experimental evidence. Every predictive input ends at time 48. The outcome readers check connectivity, contact, length transfer, clearance and persistence independently of the prediction. They use the same numerical fields. The first decision is at 140, with follow-up to 180 for undecided cases. A qualifying join can be followed by separation.

## Present measurements and ordered history

The [field memory study](field_memory/README.md) used 40 trajectories from 32 backgrounds in a rectangular box. Holding out a whole encounter sector kept variants of the same initial field together. Nine trajectories joined and 31 rebounded. Each background has equal total weight. Lower [Brier loss](field_memory/scores/metrics.csv) means smaller squared prediction error.

| Model | Information | Brier loss |
| --- | --- | ---: |
| A | Present geometry | 0.0811 |
| B | A plus velocity | 0.0837 |
| C | B plus core regularity and surrounding field | 0.0630 |
| D | C plus ordered deformation history and signed and absolute change | 0.0821 |

D beat its average increment shuffle (0.0932) but lost to C in [all four sectors](field_memory/scores/sectors.csv). The comparison gives little reason to add ordered history at this resolution. It leaves open whether any measured set is sufficient.

## Transport in a centered cube

The [transport study](transport/README.md) used 24 new backgrounds, each with opposite signs of a disturbance of work 6. The ring center started 40 units from each transverse wall. Eighteen of 48 trajectories joined and 30 rebounded. Eight additional independent backgrounds used new angles and a narrower range of offsets. Four joined and four rebounded. Their [predictions](transport/raw/external_forecasts.csv) were saved before those eight simulations advanced beyond 48.

| Model | [Grouped loss](transport/results/main.csv) | [New-angle loss](transport/results/new_angles.csv) |
| --- | ---: | ---: |
| Separation alone | 0.1016 | 0.1709 |
| Geometry and velocity (B) | 0.0856 | 0.0848 |
| B plus laboratory net current | 0.0822 | 0.1123 |
| B plus moving-frame net current | 0.0846 | 0.1015 |
| B plus moving-frame inward current | 0.0855 | 0.0975 |
| B plus moving-frame outward current | 0.0846 | 0.0828 |

These current measurements use radius 3.5 around the closest arc. The moving-frame net was inward in all 48 primary runs at [all four tested radii](transport/results/currents.csv). Outward current gave a small gain on the eight fresh cases, but [omitting one case](transport/results/retrospective.csv) could reverse that gain. All [23 matched pairs](transport/results/pairs.csv) shared the same outcome within each pair. This prevents an estimate of whether history separates opposite outcomes under those matching conditions. Keep geometry and velocity as a reference model.

## A separate intervention test

In [eight planned trials](transport/results/challenge.csv) on four naturally joining backgrounds, both signs of a time-48 pulse delayed the first join without preventing it. An [exploratory timing series](transport/results/timing.csv) then used one additional delayed encounter, G41p. Each trial branched from the unforced trajectory and added 35 energy units.

| Negative phase pulse | Primary grid | Refined grid |
| --- | ---: | ---: |
| None | Joined at 152.6 | Joined at 155.8 |
| Time 80 | Intact rebound | Intact rebound |
| Time 112 | Joined at 149.4 | Joined at 152.2 |
| Time 128 | Joined at 142.0 | Joined at 142.0 |

[Pre-pulse moving current at radius 2.5](transport/raw/timecourse.csv) was inward at 80 and 112 and outward at 128. Its sign gave no warning of the earlier change in response. Only one background underlies this series. The pulse location moved with the encounter, and both mesh spacing and time step changed in the refinement. Both unforced runs had a loop again at 180. No irreversibility threshold can be inferred from these observations.

## Reproduce the tables

From the repository root, use Python 3.12 on Linux with the pinned dependencies in an isolated environment.

```sh
python -m pip install -r studies/vortex_ring/transport/requirements.txt
python -m unittest discover -s tests -p 'test_vortex_field_transport.py'
sh studies/vortex_ring/field_memory/replay.sh
sh studies/vortex_ring/transport/replay.sh
```

The standard-library tests check the saved evidence without running a solver. The two replay scripts refit the models from saved observations and compare the resulting CSV tables byte for byte. For new PDE integrations, see the separate instructions for [field memory](field_memory/README.md#full-pde-rebuild) and [transport](transport/README.md#full-simulation).
