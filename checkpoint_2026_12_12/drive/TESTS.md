# Comparing independent evolutions

The [argument over every angle](BOUND.md) uses no samples. These tests quantify the size of its margins and check the driven equations on the same 17 inputs as the [earlier comparison](../compression/TESTS.md).

## Setup

Use the [fixed dimensionless constants and two-mode launch](../wave_capture/NUMERICS.md), including the mixture $\alpha=\alpha_0+\nu(\alpha_1-\alpha_0)$ for $\nu=-1.5,-1.25,\ldots,2.5$. At first light set the wall energy, memories and response to zero. Evolve the [new equations](MODEL.md) with $v=(1,0,0)^T$, $\epsilon=1/32$, $\delta=0.001$, $g=0$. Neither the starting time nor the state of the response is a fit parameter. The assumed microscopic coupling and absence of return remain model choices.

Use donor proper time up to the source cutoff at $4\pi/\omega$. The elapsed wall time in the runs ranges from 0.0084117 to 0.0084497. After the cutoff set $j=0$. For center and offset, follow a further 0.05 of wall proper time. Only these two runs have a numerical continuation. The contraction conclusion comes from the monotone bound, without integrating to a singular endpoint.

## End of the pulse

| Quantity | Center, factor 0 | Offset, factor 1 |
|---|---:|---:|
| Radius $a$ | 4.69951014 | 4.69951105 |
| Expansion rate $H$ | −0.01344039 | −0.01343988 |
| Scalar position $\phi$ | 3.579 × 10⁻⁹ | 3.609 × 10⁻⁹ |
| Comoving bath energy $S$ | 6.347454 | 6.347424 |
| Fraction outside bath $W/e$ | 5.665 × 10⁻⁷ | 6.028 × 10⁻⁷ |
| Scalar fraction $(V+u^2/2)/e$ | 3.931 × 10⁻¹¹ | 3.967 × 10⁻¹¹ |

Across all 17 mixtures, the largest end fraction outside the bath was below $6.69\times 10^{-7}$. The largest scalar fraction was below $4.26\times10^{-11}$. The contraction margin $\mathcal M=2\mu+(4-3\sqrt2/32)S-a^2$ exceeded 21.25 at every endpoint. These are endpoint ratios of **wall** energy. The [pulse overlap test](OVERLAP.md) uses a different denominator and explains the small response. The [conditional recovery calculation](RETURN.md) uses the same endpoints to bound what a change in the bath would need to accomplish.

## Checks

- [DOP853](drive.py) uses physical energy, a donor rapidity and separate integrals for mass, elapsed wall time, bath production and incident power. Two resolutions use maximum steps of one 176th and one 512th of the source duration. The recorded run uses the finer step limit.
- [Radau](drive_independent.py) uses donor velocity, a mass integral, $a^4\rho$, $a^2 x$ and a redundant integral for $a^4r$. It reconstructs the physical state and compares 17 endpoints and two continuations with [the saved record](DRIVE.json). The maximum absolute difference across the 12 state entries was below $3\times10^{-14}$. Differences for $\mu,S,\mathcal M$ were below $6\times10^{-12}$. These independent implementations share the model assumptions.
- Separate small-time integrations for the two reference mixtures check [the leading terms](VACUUM.md) for density, first response, force, pressure deviation, scalar velocity and position. At donor times $10^{-7},10^{-8},10^{-9}$, the largest relative errors were below $0.00126,0.000126,0.000013$ respectively.
- The saved state order is $a,H,\phi,u,r,B,D,A,M,x_1,x_2,x_3$. The later state uses time since cutoff. The mass parameter $\mu$ is distinct from the memory $M$. Recorded extrema are across integration nodes. The scripts compare steps and solvers with tolerances. These estimates are not rigorous error intervals.

The [earlier input and licensing note](../wave_capture/NUMERICS.md) identifies the HDblast data and terms. Changes here include the continuous material drive, first-light limit, separate comoving solver and contraction diagnostics.
