# Recompute the new synthetic fields

From this directory, choose an existing scratch directory where programs can execute. For example, on a Linux machine with executable temporary storage, run

```sh
OMP_NUM_THREADS=4 sh rebuild.sh /tmp
```

The script creates a **new** working copy under the chosen directory and prints its path. It leaves the checkout unchanged. Allow several GB of free disk space and time for repeated three-dimensional solves. The reference environment used x86-64 Linux, GCC 14.2 with OpenMP and C++17, Python 3.12, NumPy 2.3.5 and SciPy 1.17.0. Keep Python assertions enabled. The compiler uses native vector instructions and fast math. Roundoff, event timings and even marginal classifications may differ on another machine.

## What runs

1. Build three variants of the same solver. Recompute all eight new inclinations and the earlier −66° calibration field from initial conditions. The historical distance tracks, conditional training exports and locked coefficients remain supplied inputs. The script uses no archived holdout measurements, predictions or labels.
2. Forecast arc location from times 38–48. Evaluate it through 60, measure concurrent weakening and save the time-60 reconnection predictions before simulating later frames.
3. Run the fixed nine-kick schedule from `sustained.py`. B66 receives unforced and targeted branches. G63 and G59 each receive unforced, targeted and off-target branches. Measure signed currents through 60. The earlier linear design aid in `fit.py` does not adjust the schedule during replay.
4. Trace each unforced G trajectory through 140, classify its connectivity independently and score the conditional predictions. The script checks that predictions are byte-identical before and after scoring within this run. Follow the six G probe branches through 68 for local transport and geometric recovery. Continue the four driven branches through 140 for connectivity. Each unforced branch shares its control's time-60 state, which the solver checks by hash.

## Inspect the run

Compare `output/`, `distance/totals.csv` and `conditional/scores.csv` with the saved tables. Use `raw/` for the new measurements and traces, `logs/` for diagnostics and `fields/` for intermediate checkpoints. The solver discards selected intermediate files inside this working copy after extracting measurements. A failed check stops the run and preserves the logs. Start a fresh run after investigating a failure. Running individual stage scripts directly in a populated checkout can skip cases that already have result files.
