# What does repeated gravitational feedback reveal?

**Ricardo Maldonado · 1 January 2027 · [Research note and archive](https://doi.org/10.5281/zenodo.25863468)**

Two [collisionless clouds](../../checkpoint_2026_12_30/phase/SPHERE.md) have the same static gravity, density and pressures everywhere. Their particles move differently. Start the same weak gravitational pulse inside both clouds. It changes the particle motion, which changes the wave, which drives the particles again. Does each pass tell us something independent about the hidden orbits?

**The leading terms contain surprisingly little independent information.** For the [internal quadrupole](../front/GEOMETRIC.md), a pressure integral, a local velocity contrast and a weighted integral of that contrast determine the first arrival term at each fixed pass. After rescaling, the terms lie on a straight line. A zero of the local contrast can leave a signal in the next pass because the pulse travels through other regions of the cloud.

![Predicted lines and six extrapolated coefficients at each of three launch radii. Two lines start at zero and then separate with opposite slopes.](feedback.png)

The horizontal axis counts interactions in the calculation. A detector sees their sum as a function of time. The count does not label separately arriving echoes. The plot shows the coefficients in [equation (2)](FEEDBACK.md) in units of $10^{-12}$. The two selected zeros are at 20.97% and 48.36% of the radius of the core where the distributions can differ. The middle launch is at 33.54%. Those fractions refer to areal radius.

## What changed since the exterior signal study?

1. **We evolved the wave and the particles together.** The earlier [arrival prediction](../front/GEOMETRIC.md) used the static velocity distributions. The [evolution](SOLVER.md) uses particle trajectories and the linearized Einstein equations. At three nonzero positions, the extrapolated coefficients agree with the prediction within 2.2 parts per million on the jointly refined grid at both receivers. [Numerical controls](NUMERICS.md) include changes to individual grids and [a vacuum calculation between stations](TWO_STATIONS.md).
2. **Two cancellations are required.** For the specified sphere, a nonzero regular profile satisfying the earlier [sum rules](../front/SUM_RULES.md) must have at least two interior zeros where the feedback corrections have opposite signs. The [argument](EXTREMA.md) uses convexity of a pressure weight. A complete ideal feedback scan recovers the leading contrast. This limits how much additional information this part of the wave can supply.
3. **There is a test of the calculation.** At every fixed launch, the second differences of the properly rescaled coefficients must vanish as the delay tends to zero. We extracted [six orders](orders.csv) separately, including at both predicted zeros. A reproducible failure under refinement would require revisiting the [derivation](FEEDBACK.md), [angular reduction](ANGLES.md) or [solver](evolve.py).

## What this establishes

This is a test in four-dimensional general relativity with massive collisionless particles. It assumes regular linear solutions, an internal preparation and a known matching background. At the middle launch and the shortest sampled delay the contrast is about $1.3\times10^{-19}$ of the reference integral in magnitude. The calculation carries the difference as a separate field. It supplies no evidence of practical detectability, nonlinear stability, modified gravity or unification. The leading zero cancels a coefficient only. Other terms can dominate the total difference at finite delay.

The [literature and project review](CONTEXT.md) discusses a recent related collapse preprint, the HDblast return calculation and the [sampling cost](SAMPLING.md) of an extremely small difference. The next physical question is whether incoming radiation controlled entirely outside the sphere can produce a distinguishable return. A positive answer requires a separate scattering calculation.

The [data and reproduction instructions](NUMERICS.md) cover 128 simulations. The [verification record](../../docs/VERIFICATION.md#coupled-response-edition) identifies current and inherited checks. This AI-assisted research edition is open for independent review.
