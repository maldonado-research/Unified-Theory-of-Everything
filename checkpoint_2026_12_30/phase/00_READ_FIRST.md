# Can different particle orbits produce identical gravity?

**Yes, even in four spacetime dimensions.** In a round cloud of freely orbiting massive particles, the density and pressure tell us about averages. Two populations can have exactly the same density and pressure in every direction at every radius. They then generate exactly the same static gravitational field in our examples. A more detailed average, involving the fourth power of velocity, can still distinguish them.

This edition studies that ambiguity in ordinary general relativity with collisionless matter. We use three spatial dimensions, zero cosmological constant and an asymptotically flat spacetime. The [earlier five-dimensional shell](../solid/00_READ_FIRST.md) motivated the question. No connection to neutrino interactions or derivation of a unified physical law is assumed.

![Differences in energy-weighted fourth moments for two static spheres](velocities.png)

## What is hidden?

1. **Circular motion alone restricts the answer.** On a two-sphere at fixed radius the density determines the even distribution of orbital planes for stationary circular streams. [The great-circle calculation](CIRCLES.md) gives a sharp $13/12$ bound for the fourth direction moment in its stated norms.
2. **Radial motion changes the answer.** Start with an energy-only distribution. Change a function of two variables, pressure as a function of lapse and radius, keeping its value and both first derivatives on the physical curve. Invert that change to obtain a second population depending on angular momentum. See [the finite sphere](SPHERE.md), [explicit positivity](POSITIVE.md) and [an independent example on Buchdahl’s metric](BUCHDAHL.md).
3. **The literature matters.** Dejonghe used the pressure construction in Newtonian theory in 1987. Relativistic nonuniqueness also has precedents. Our examples give a concrete test of the necessity direction in Proposition 1 of [Gauy and Ramos-Caro, arXiv v1](https://arxiv.org/pdf/1707.08666v1). If the hypothesis concerns the final integrated pressures of one equilibrium, the examples are counterexamples at $k=1$. Imposing the same condition separately at every energy changes the question. [Read the convention and proof comparison](CONTEXT.md) before drawing conclusions about the published work. Independent verification is welcome.

## What would reveal it?

The two clouds first pass a control. In equilibrium even perfect knowledge of the static spacetime cannot separate them. Prepare the same small change in the initial rate of deformation of space inside each cloud, compensating the density to satisfy the Einstein constraints. The rate of change of the relative acceleration of nearby freely falling observers can now differ.

| Question | Calculation |
|---|---|
| Can one initial preparation recover three fourth moments? | [Mixed deformation and local tidal readout](AXIAL.md) |
| Could a single clock and a nearby mirror see the difference? | [Short radial light paths and the cubic frequency change](LIGHT.md) |
| Can we avoid taking three spatial derivatives of data? | [Exact cell averages and sharp noise bounds](NOISE.md) |
| Does the effect survive direct integration over particle velocities? | [Independent integration and sign reversals](REPLAY.md) |
| How accurate would a particular comparison have to be? | [Three-station discrimination and error model](NUMERICS.md), [data](velocities.csv) |
| What can higher moments hide? | [Sharp angular degree threshold and examples attaining the minimum sign count](MOMENTS.md) |
| Which tangential changes are possible? | [Range characterization and weighted norm](RANGE.md) |
| How far can one spherical preparation go? | [Recovery from successive initial tidal derivatives](HIGHER.md) |

For a distribution polynomial of degree at most $d\ge2$ in **squared** angular momentum, the order $2d$ velocity tensor known at all radii determines the distribution. Even all lower moments can miss a degree-$d$ difference. With matched static stresses, known geometry and differences confined to an interior core, one prescribed spherical deformation and a continuous radial array suffice in principle. Tidal derivatives through order $d-1$ distinguish this class. The derivative statement requires sufficient regularity, or is a statement about formal initial coefficients only. Errors in high time derivatives can dominate. The analysis gives no external waveform, practical detector, stability theorem for these spheres or observational confirmation.

## Reproduce the calculations

With the [pinned environment](../../requirements.txt) run `python -B verify.py --full --output /tmp/toe-replay.json` from the repository root. See [verification details](../../docs/VERIFICATION.md#hidden-velocities-edition) and [this edition’s record](../../verification/PHASE_REPLAY_LINUX.json). For this folder alone, run the following with assertions enabled.

```sh
for test in check_*.py
do
    python -B "$test" || exit 1
done
python -B sphere.py > /tmp/velocities.csv
```

The fifteen scripts check formulas, explicit examples, numerical agreement and the saved [literature inventory](CONTEXT.json). The proofs in the notes are essential. Finite tests alone cannot establish their generality. A useful next test is independent evolution of the two positive distributions after the same preparation, comparing the measured tidal slopes with the initial formulas under time, space and momentum refinement.
