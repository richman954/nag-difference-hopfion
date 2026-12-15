# Can early geometry locate a later loss of vortex regularity?

Synthetic numerical experiment, 14 December 2026. All variables are dimensionless. The eight backgrounds, their 16 paired branches, and conditional follow-ups are new model outputs. No magnetic data or correspondence are included.

## Replay

Use this directory on Linux with Python 3.12 (run here on 3.12.16). Install the two packages pinned in requirements.txt. Run from this folder.

```sh
python -m pip install -r requirements.txt
sh replay.sh
python explore.py Forecast_explorer.html
```

The replay checks the study files and frozen inputs, runs the controls, regenerates forecasts using early measurements, recomputes the location scores and connectivity decisions, rereads selected decision snapshots with the face prefilter disabled, verifies the follow-up, and compares all CSVs and the HTML by bytes. It works in a temporary directory. Exact floating point strings can depend on platform and software.

## Regenerate the dynamics

Run `sh rebuild.sh` to generate new fields in a separate temporary directory. This needs g++ (here GCC 14.2), OpenMP, GNU tools, several GB of free working space and substantially more time. The program prints the directory. Set TMPDIR to choose the disk and OMP_NUM_THREADS to choose concurrency. The solver uses native vectorization, fast math and single-precision fields. Changing compiler, hardware or numerics can change results. The time column elapsed_s in early diagnostics is wall time. Compare physical measurements and classifications across systems, not elapsed time or compressed files. The analytical replay does not repeat the PDE integration.

## Experiment and audit

Read protocol.md and freeze.sha256 first. They identify the prospective rule, fixed times and checksummed early files. The earlier dose study supplied the candidate angles and two control locations. Only the eight new fields are scored. Generating the early files and writing the forecasts were separate from advancing either branch past 48. All seeds stayed in the panel. A resource interruption during early R6 generation and another during R1P propagation required restarts with the original inputs. No partial trial was counted. The conditional continuation after seeing the unresolved R3 is described in extension.md. It preserves all primary verdicts.

- setup.py, solver.cpp, earlygrid*.py and tracking.py define the fields, local zero curves and cyclic positions. The ring travels toward an initially straight line. The solver uses a centered Laplacian, symmetric splitting and reflecting walls. J is the magnitude of the cross product of the gradients of the real and imaginary components at a zero. Geometric labels follow adjacent closest normal projections. They are not material particles.
- forecast.py reads only histories through 48. The scores in risk.csv are oriented so higher wins. The angle lookup uses the common coordinate convention in which zero is on the positive transverse ray. That benchmark does not generalize automatically to other orientations. The projected distance is to the initial line axis after translating the ring by its fitted velocity for 50 time units. The fallback uses the highest recent baseline. The cutoff of six was informed by earlier work.
- drive.py and pulse.py apply nine phase increments on the challenged branch only. The center is fixed upstream of the predicted arc. The paired control has zero work. Differences between these two branches cannot identify the effect of targeting a particular site relative to other sites.
- extract.py and topcheck.py compute the topology measurements without the location predictions or J. The code identifying each branch is only a key. The graphs follow interpolated zero crossings and plaquette phase winding. Both consume the same sparse solver data. confirm.py independently implements decision logic from those measurements. Neither finite grid agreement nor the stricter confirmation proves a continuum singularity.
- score.py evaluates all 240 candidate arc starts on a time window common to both outcomes. verify.py independently sums the positive loss using signed and absolute differences. checks_extra.py reports descriptive permutations among the observed fields. The strata are designed, so the fractions are not significance tests. terminal.py is an exploratory recheck restricted to joined trajectories. It moves the scoring window to the last four tracked integer times, which are available only in hindsight. 
- extend.py and follow.sh repeat both arms of unresolved fields to 180. Every original sample must match before evaluating new horizons. Rebound means separation recovered by a specified amount with intact topology. It does not certify a stationary field.

## Data guide

U = undisturbed. P = challenged. One statistical unit is a field (R1 to R8). CSV files use empty strings for unavailable values. The internal codes first_gap, no_gap and unresolved mean reconnection, intact rebound and insufficient evidence respectively.

- raw/ contains early and late ring arrays, energy logs, pulse and state metadata, topology traces, completion markers and selected sparse complex snapshots. The full time series of volumetric fields is generated only during solver runs. For extended cases long.csv includes all original samples plus the continuation, and extra.npz contains additional check frames.
- tables/forecasts.csv and risk.csv hold inputs, predicted starts and maps. branches.csv gives primary outcomes and closest pre-event labels. Its total_loss is the integrated deficit averaged over 240 labels. The contact is the point nearest the line at the last reliable tracked integer sample. This is a proximity diagnostic.
- profiles.csv gives the 240 measured deficits per branch and their window shares. locations.csv gives individual scores per target, rule and branch. local97, local90 and local80 run from that time through 100. absolute uses the lowest mean late log J. uniform uses a single spatially averaged early reference. summary.csv groups by rule, target and arm. capture is the fraction of the best arc's deficit, while share uses the whole-ring deficit.
- pairs.csv contains displacement, normalized distribution overlap, work and response checks. retention.csv reports paired hits and misses. direction.csv scores the separate binary forecasts only on cases resolved by 140. reassignment.csv is descriptive. outcomes.csv and confirmation.csv contain the independent decisions. extension.csv records separate horizon checks. terminal.csv gives the event-aligned diagnostics, where observed refers to the primary 97–100 arc.

- visibility.py generates visibility.csv. This retrospective check uses the eventual measured arc to query the frozen early rankings. A rank of 1 is weakest for the two weakness measures, fastest decline for steep, closest for near and highest for reference. The 240 overlapping windows are correlated. Neither this nor the event-aligned diagnostic is a new prospective score.

The angle control transfers the undisturbed starts 180 and 223 for the earlier B1263 and B1259 backgrounds at −63° and −59°, from the prior dose study's profile.csv for 97–100. These two values are already embedded in the frozen code. The previous fields are excluded from the present sample. The split at −61° is a midpoint convention.

- Forecast_results.csv consolidates one row per branch. Paired shift, overlap and percent change from U to P are repeated on both rows for convenience. The pair has one independent starting field. Ranks refer to the observed late arc among all 240 possible starts, and therefore are retrospective. Primary and conditional determinations are kept separate.

## Separate fixed-angle challenge

The primary eight and their outcomes remain unchanged. After reviewing those results, we specified two matched shifts in offset.md. Both were forecast before their late runs. The two extra cases share input parameters with R3 and R5 and are deliberately outside the small initial position jitter. They serve as a test of transportability. They do not increase the independent sample size to ten. offset/freeze.sha256 preserves these new inputs. The late solver, pulse work, selection and checks use the same code. To avoid mixing these results with the primary sample, the HTML covers only the eight original pairs. See offset/tables/Offset_results.csv for the side-by-side original and shifted cases. The location sensitivity columns are arc starts. The last two timing comparisons refer to intervals ending at 100. The conditional follow-up columns are blank if no extension was needed. replay.sh and rebuild.sh include the separate challenge.

The X3 ring joined before time 97. Both X3 location scores for 97–100 remain missing. The exploratory columns in Offset_results.csv use shared.py to locate the last common four integer frames through time 100 on which the ring could still be tracked across the parent, shifted case and both interventions. This window depends on later events. It is a descriptive comparison only. For the first contrast it is 91–94. There are no labels after a join. The first R3 series became a rebound only in follow-up. The condition with the smallest projected gap in the first location group was R3. R5 was the nearest to the group boundary from the reconnecting side by angle and had the largest projected gap among the four reconnections. This corrects the loose wording about small gaps in offset.md. The two source cases and numerical shifts are as specified there.

The first X5U continuation was interrupted by a resource limit while a separate verification was running. It restarted from its frozen state with identical code, inputs and time grid. The interrupted output was excluded. The paired comparison is counted once. The numerical follow-ups use no data from the earlier dose study beyond the declared fixed design choices.
