# A bounce leaves the future of the shell undetermined

**12 December 2026 · Unified Theory of Everything research program · HDblast comparison**

What happens to the part of an incident wave that a field fails to absorb? In the [HDblast calculation of 12 December](https://doi.org/10.5281/zenodo.25110959), that energy stays on a contracting shell as radiation. We built an explicit reservoir on the shell that has that pressure and found an additional pressure from the interaction itself. The extra term changes what can be inferred from a successful bounce.

**Two interactions give the same early bounce and opposite late outcomes in this model.** They agree on the wave and scalar dynamics at fixed volume. They also agree on the moving shell until well after it starts expanding. With no returning wave, the first interaction can sustain expansion at a positive limiting rate. Under the second, positive spatial curvature eventually forces contraction. Each conclusion has a proof with explicit conditions on a late state. Numerical solutions of both reference launches satisfy those conditions. The numerical trajectories have convergence checks, without rigorous interval bounds.

![A wave reflected at internal distance 2.5 needs five units of conformal time. Both base histories provide less than 4.58. Both adjusted histories provide more than 6.11 if no wave comes back.](echo.png)

[How the echo test works](ECHO.md) · [Numerical record](RESULTS.json) · [Reproduction and input sources](NUMERICS.md)

## The distinction an early observation would miss

The new term in the action is proportional to the rate of change of the volume. We deliberately made it zero through the initial bounce. It changes the pressure exerted by the interaction as the wall expands. In the base example the pressure becomes negative, and the expansion does work on the reservoir even once the field has settled. In the adjusted example that source disappears at the minimum of the potential. Neither choice has been selected by a microscopic theory.

| Model quantity | Center launch | Offset launch |
| --- | ---: | ---: |
| HDblast reference minimum radius, independently recomputed | 4.59986 | 4.60083 |
| Minimum radius with the reservoir, either interaction | 4.59927 | 4.60017 |
| Elapsed time of this minimum after the pulse | 3.65097 | 3.60471 |
| Incident energy routed into the reservoir during illumination | 0.292% | 0.410% |
| Base expansion rate at elapsed time 12,000 | 0.000063427 | 0.000063428 |
| Adjusted expansion rate at elapsed time 12,000 | 0.000050367 | 0.000050369 |

All quantities use the dimensionless HDblast normalization. The percentages compare outgoing reservoir energy with incident energy integrated over illumination. Separate friction also contributes heat. In the base calculation **12 of 17** source mixtures turn and remain expanding at elapsed time 25. Five fail to cross the barrier on the first climb. These are the same successful mixtures as the earlier calculation. The mixture count measures performance on a chosen grid, without a probability interpretation. We followed only the two reference cases into both late regimes.

A wave reflecting at an internal distance of 2.5 would need five units of conformal time to return. The base expansion gives it too little time ever to get back. In the adjusted example it comes back while the shell is still expanding. **Once it returns, the one-way equations cease to apply.** The contraction result concerns the system with no echo. The mirror is a diagnostic of the assumptions, with no measured physical distance assigned to it.

## What has been established

1. [Counting the outgoing channels](ACTION.md) gives a sharp half-power bound for a time-even single mode at a reciprocal junction with zero prompt reflection. An explicit reversible two-mode action evades this restriction for a prepared input. Dualizing its three-form reveals that the missed power can still propagate back through the bulk.
2. [An internal reservoir](WALL.md) retains the outgoing wave on the surface by construction. Its stress redshifts as radiation between injections. Variation at fixed bath coordinate gives the interaction pressure and an exact power identity. This example uses a directional coupling, separately from the reversible two-mode calculation.
3. [Continued expansion](BASIN.md) follows in a specified region of the homogeneous model. The limiting rate is $H_*=2k/(1-k^2)\simeq2.41884\times10^{-5}$ with $k=9B_*^2/16$. A change in the coupling that cancels its limiting value instead gives a [finite upper bound on the remaining expansion time](RECOLLAPSE.md). The [conformal-time estimate](ECHO.md) makes the first echo question decidable without integrating to that distant time.

## What would change the conclusion?

A microscopic theory could fix the coupling to volume, specify the bandwidth and length of the reservoir, or rule out the proposed directional interaction. The next calculation should propagate both directions in the gap when a reflected pulse returns and include the pressure of that pulse in the gravitational equations. A second priority is to test the stability of the negative-pressure state against spatial perturbations. Thermalization, a realistic incoming field with the required stress and phase, and empirical cosmology remain open.

For the unification program the result identifies an interaction that must be specified before a scalar energy-transfer calculation can predict an expansion history. No equivalence between this shell scalar and the particle-physics singlets has been derived. The result does not establish unification, an observed cosmic bounce or the origin of dark energy.

[Research context and primary papers](SOURCES.md) · [Public research archive review](ARCHIVE.md) · [Source code](simulate.py)

Ricardo Maldonado research program. AI-assisted calculations, checks and drafting. The proofs and numerical examples are open to independent scientific review.
