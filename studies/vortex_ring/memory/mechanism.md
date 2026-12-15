# What a snapshot can miss

A deterministic next step of the implemented GP solver is a function of the complete grid field, boundary rule, numerical parameters and imposed drive. If these agree, subsequent states agree by induction in exact arithmetic. A computed disagreement at an identical restart calls for debugging. A curve and a few derivatives are a much smaller observation. It can be useful to retain history when predicting from such a projection. The effect may reflect unobserved variables.

## Local counterexample derived for this study

Use the normalization of the continuum equation behind the solver,

$$
i\partial_t\psi=-\tfrac12\Delta\psi +\tfrac12(|\psi|^2-1)\psi.
$$

Take a straight regular core in a neighborhood of the origin. Compare

$$
\psi_c(x,y,z)=(x+iy)\exp(ic(x^2+y^2)/2)
$$

at preparation parameters +c and −c. These are local initial data. One can apply the phase smoothly inside a larger tube and taper it away from the core. No claim is made about a globally uniform background or finite total energy on all of space.

The density is the same. The perturbation from the unphased field starts at cubic order, so the core position and all first and second spatial derivatives agree on the axis. Both spatial singular values there are one. The field time derivative vanishes there, so the implicit normal velocity is zero in both preparations. Yet

$$
\Delta\psi_c=(4ic-c^2(x^2+y^2))\psi_c.
$$

The gradient at the core therefore has instantaneous time derivative equal to the gradient multiplied by −2c + i/2. The imaginary part rotates the two real rows. The real part scales each by rate −2c. Their cross-product magnitude J therefore satisfies

$$
\partial_t\log J=-4c.
$$

Reversing the sign reverses the derivative. This establishes insufficiency of the listed point measurements for the local rate. It says nothing by itself about whether the ring reconnects or how a changed initial state will behave in the long run. The common magnitude is essential. Off-axis phase or flow measurements can distinguish the two preparations immediately. This is an application of the GP product rule, with no priority claim.

## Independent calculations

[phase_check.py](phase_check.py) samples a five-cubed stencil and the seven-point spatial generator, with a constant phase removed. With a = c h²/2, the computed log-area rate agrees with −2(sin(3a)+sin(a))/h². At c=1 the rates on spacings 1/2, 1/4, 1/8, 1/16 are −3.927578, −3.995445, −3.999715 and −3.999982. They tend to −4 and change sign for c=−1. This checks the generator separately from integration in time. On a curved ring a localized perturbation can also change total work.

## Local regularity check adapted from PDEAtlas

[certificate.py](certificate.py) reads the binary floating-point samples exactly as rational numbers. At labels 120 and 0 it constructs the local tensor-product cubic used to interpolate each field at time 48. It translates the polynomial to the recorded center, chooses a large central two-column minor A of the real Jacobian, and inverts that central minor exactly to obtain B. The sum of the absolute nonconstant coefficients of each derivative weighted by the box radius raised to their degree bounds its variation. If the largest absolute row sum of I − BA is bounded by q < 1, then A is invertible throughout this box. A vanishing column combination would contradict the strict contraction. A failed bound is inconclusive.

All 16 boxes passed. The largest q was below 0.0022. Each box has half-width 1/128 mesh cell, or 1/256 model unit. The result is restricted to the fixed local interpolating polynomial in that box, including any polynomial extension across its stencil boundary. This does not prove a zero exists in each box, certify a joined curve, validate the PDE discretization or exclude a later event. The calculations use exact Python fractions. **No Lean kernel verification has been performed.** The CSV rounds q only after the exact decision.

## Sources and scope

- A. J. Chorin, O. H. Hald and R. Kupferman, [Optimal prediction with memory](https://math.berkeley.edu/~chorin/CHK02.pdf), Physica D 166 (2002), especially §2 and references 14–15 on Mori and Zwanzig. This is the motivation for testing reduced observations.
- A. Enciso and D. Peralta-Salas, [Approximation Theorems for the Schrödinger Equation and Quantum Vortex Reconnection](https://doi.org/10.1007/s00220-021-04177-w). Smooth GP fields can have reconnecting zero sets. An Euler blow-up theorem cannot classify these trajectories.
- R. J. George, C. Yang, P. Song, T. Y. Hou and A. Anandkumar, [December 2026 preprint](https://arxiv.org/abs/2612.04720) and [LeanPDE](https://leandojo.org/leanpde.html). The transferable method is the [PDEAtlas approximate-inverse certificate](https://lean-dojo.github.io/PDEAtlas/Verified-Symbolic-and-Continuous-Computation/Validated-Solvers-and-Certificate-Workflows/), separate from their Navier–Stokes result.
- [PFR blueprint, lemma 2.29](https://teorth.github.io/pfr/blueprint/sect0002.html) gives the finite conditional-independence criterion. A held-out score difference between imperfect predictors cannot establish a population conditional mutual information.
