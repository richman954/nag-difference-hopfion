# NAG Difference Hopfion Benchmark

This repository is a **research-code scaffold** for testing a NAG-Difference / endpoint-comparison state-selection idea in the FeGe laser-written hopfion case study.

## In plain language

Instead of asking "which state has the lowest standalone energy?", this benchmark asks:

- If we compare two candidate outcomes directly,
- along their barriers, observables, probabilities, and topology penalties,
- which one wins the pairwise contest?

That pairwise mindset is encoded by the antisymmetric comparison quantity
\(D_{ij}(\lambda)\), where state \(i\) beats state \(j\) when \(D_{ij}(\lambda) < 0\).

## Scientific framing

Candidate states include:

- helix/cone
- skyrmion
- antiskyrmion
- skyrmion-antiskyrmion pair
- hopfion
- bobber
- composite textures

The benchmark is based on **laser-induced hopfion nucleation in FeGe**.

## Core mathematical object

\[
D_{ij}(\lambda) =
    [\mathrm{barrier}_i(\lambda) - \mathrm{barrier}_j(\lambda)]
    + \alpha [\mathrm{observable\_mismatch}_i(\lambda) - \mathrm{observable\_mismatch}_j(\lambda)]
    - \beta [\log(\mathrm{probability}_i(\lambda)+\delta) - \log(\mathrm{probability}_j(\lambda)+\delta)]
    + \gamma [\mathrm{topology\_penalty}_i - \mathrm{topology\_penalty}_j]
\]

State \(i\) beats state \(j\) when \(D_{ij}(\lambda) < 0\).


## Why this is NAG Difference

The core object is a **difference between two candidate endpoints/paths**:

- We compare state *i* against state *j* directly through `D_ij(lambda)`.
- Shared background terms cancel when taking differences, so the model emphasizes discriminative contrasts rather than absolute baselines.
- This is why benchmark decisions are expressed as pairwise wins/losses (`D_ij < 0`) instead of a simple absolute-energy ranking.

## Seeded barriers (placeholder, provisional)

The following seeded values are **provisional placeholders** from prior notes, are **not final extracted values**, and are explicitly labeled as **raw MOESM verification pending**:

- `skyrmion_antiskyrmion_merge_to_hopfion`: `2.24e-4 pJ`
- `hopfion_collapse`: `2.86e-4 pJ`
- `hopfion_escape`: `7.32e-4 pJ`

See `data/processed/EXTRACTION_STATUS.md` for explicit extraction status.


## Authoritative barrier source data

Both publisher workbooks are included with their original filenames and SHA-256 receipts. The Figure 5 and Extended Data Figure 9 download links serve identical bytes. The extractor reproduces the three directed, sampled barriers. The workbook and plot label energy in pJ, while the spreadsheet formula would give fJ for an SI density input. Physical pJ validation remains open. The escape-to-collapse ratio is **2.56136** under either common scale. [Extraction status, cells and results](data/processed/EXTRACTION_STATUS.md) · [Publication](https://doi.org/10.1038/s41567-026-03236-0)

The scoring template gives the same ranking with every barrier assignment, including when all barriers are zero. For the two loss routes, the full template ties barrier-only at about 41.5% observed escape among resolved events and ties a prior-only control at about 35.2%. The template priors are illustrative. The benchmark also quantifies thermal sensitivity to the open energy scale and reports model performance by condition when held-out outcomes are supplied. [Benchmark results and replay](docs/benchmark_validation.md)

## Quick start

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m pytest
python -m nagdiff.extraction
python -m nagdiff.benchmark_controls > controls.json
```

[Workbook extraction protocol](docs/raw_extraction_protocol.md)

## Second track: chain certificates

A second track now adds finite-state chain-certificate utilities for antichain and hitting-probability checks, plus starter formalization files under `formal/`.

## Checkpoints and visuals

We now track progress using explicit checkpoints and a lightweight pipeline visual:

- Checkpoints: `CHECKPOINTS.md`
- Visual map: `docs/progress_visuals.md`

At each checkpoint, run tests before proceeding.

## Synthetic vortex-ring diagnostics

A separate [vortex experiment](docs/vortex_persistence.md) tests whether local recovery can conceal a disturbance elsewhere on a ring. The replay separates early measurements from later loop classifications. Five paired settings met the history criteria, but none yielded clear opposing outcomes. Predictive value remains open. The synthetic results do not enter the FeGe scores.

```sh
python -m nagdiff.vortex_persistence
```

The [whole-ring study](studies/vortex_ring/README.md) follows [seven intermediate experiments](studies/vortex_ring/history/README.md). It includes synthetic field code, measured distances, pre-cutoff forecasts, signed transport, outcome traces and an optional exact analysis replay. A distributed score improved slightly on a weakest-arc regression. A simple starting-angle rule already separated all five resolved test cases. Three additional cases remain unresolved.

The [vortex memory pilot](studies/vortex_ring/memory/README.md) separates the initially weak arc from the projected encounter. The closest arc at time 48 located six of eight later minima. A constant guess did equally well. [See the next experiment](studies/vortex_ring/memory/next.md) for how to separate location bias, hidden field information and early history.

The [field and transport experiments](studies/vortex_ring/transport_and_memory.md) relocate the encounter, hold out new angles and compare the same radial current in two frames. Equal-energy pulses changed the time of first reconnection. The synthetic studies do not identify a universal recovery threshold.

The [delayed-reconnection experiment](studies/vortex_ring/control/README.md) compares fixed and recentered interventions. The full model improved probability loss but missed every harmful primary test pulse. See the [interactive response map](studies/vortex_ring/control/atlas.html) for individual cases.

The [clock experiment](studies/vortex_ring/clock_state/README.md) and [connectivity follow-up](studies/vortex_ring/persistence/README.md) distinguish a first join from total time joined and later loop return. All four newly joined paths remained joined at time 180 and separated again by 220 on both grids. They represent two backgrounds.

The [boundary study](studies/vortex_ring/boundary/README.md) follows two returning loops. Moving the forward wall after time 104 shifted seven resolved returns by 1.4–3.6 time units. Moving the upper wall after time 220 changed the final connectivity of V2a on both grids. [Explore the timelines](studies/vortex_ring/boundary/results/Boundary_explorer.html).

The [directional weakening study](studies/vortex_ring/direction/Findings.md) compares the gradient product and singular-value ratio on seven matched backgrounds. The small gain in forecasting time joined reversed when all four paths per background had to be readable. All scorable joiners met the sustained return criterion by 240. [Replay the study](studies/vortex_ring/direction/README.md) or download the [interactive explorer](studies/vortex_ring/direction/results/Direction_explorer.html).

The [orientation experiment](studies/vortex_ring/orientation/README.md) measured the weak spatial axis directly. A 90° rotation preserved the gradient strengths at one point, but the surrounding fields differed and the contrast faded. No comparison qualified for a test of resistance to a later disturbance. [See the measured contrasts](studies/vortex_ring/orientation/results/contrasts.csv).
