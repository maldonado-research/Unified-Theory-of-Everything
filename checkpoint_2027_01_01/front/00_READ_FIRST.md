# Can a gravitational wave reveal hidden particle motion?

**Ricardo Maldonado · 1 January 2027 · [Research note and archive](https://doi.org/10.5281/zenodo.25856215)**

Two [collisionless clouds](../../checkpoint_2026_12_30/phase/SPHERE.md) have identical static gravity, density and pressures everywhere. Even a perfect map of the unperturbed spacetime cannot tell their particle orbits apart. What if we give them the same small disturbance and listen outside?

**In linear theory a difference can reach vacuum.** Start with the same quadrupolar change in extrinsic curvature inside each cloud, leaving both particle populations unchanged to first order. The outgoing gravitational waves have a common part. Subtract them. The leading tidal difference samples a weighted integral of the particle velocities where the disturbance began. The result concerns regular linear evolution through first arrival in four-dimensional general relativity. It requires control of the interior initial data and a known reference. It gives no passive way to distinguish the undisturbed spheres.

![Predicted far tidal coefficient against the radius of the internal preparation](front.png)

Moving the outer edge of the disturbance gives a falsifiable restriction. **Every nonzero calibrated contrast in this class must change sign at least twice.** Each point in the graph is a different initial value problem. The plotted coefficient includes a negative propagation factor. The [two integral tests](SUM_RULES.md) apply after removing this factor. For clouds quadratic in squared angular momentum, the whole ideal scan determines the distribution difference. The values above are tiny and use the normalized units of the model.

## Follow the argument

1. [The geometric calculation](GEOMETRIC.md) follows the change in the wave and in particle motion together. Transport along the ray cancels half the launch contribution. A separate [finite-delay calculation](TRANSPORT.md) checks this factor using a prescribed wave in flat spacetime.
2. [An alternative preparation](FRONT.md) changes the particles directly while preserving the entire initial stress tensor. A sixth velocity moment can reach the detector. [Axial equations](AXIAL.md) independently reproduce the wave-gauge coefficient. [Propagation through Schwarzschild vacuum](VACUUM.md) gives the late-radius limit at fixed retarded time.
3. [Two sum rules](SUM_RULES.md) constrain the geometric response. [How many profiles suffice?](INVERSE.md) proves a sharp count for finite polynomial degree. [The full velocity measure](NULL.md) gives a different uniqueness result for orbits sampled in an open annulus. It also explains the cancellation for a traveling null plane wave.
4. [The numerical study](NUMERICS.md) compares two methods and bounds calibration error. Download [geometric data](geometry.csv) and [particle data](front.csv). [Local counterexamples](BOUNDS.md) adapt an angular comparison from HDblast. [The literature review](CONTEXT.md) distinguishes prior results and records the [scope of the search](CONTEXT.json).

## A reproducible next test

Use the same static metric and two initial distributions in a coupled axial evolution. Run a common solution and a difference equation to avoid subtracting large rounded waves. Fix the cubic geometric edge and launch normalization before solving. Record the time derivatives of the two axial amplitudes at two vacuum radii. In the conventions of [GEOMETRIC](GEOMETRIC.md), the extrapolation
$$
 -\frac{32r_o N_o^2}{c r_*N_*^2}\,\frac{\Delta\mathcal E}{d^3}
 \ \longrightarrow\ \Delta I_*
$$
must agree across detectors and with [the table](geometry.csv). Here $d$ is the positive optical delay past first light. Resolve each delay with successively finer radial and momentum grids before taking the delay limit. A converged discrepancy would challenge the derivation. The checks published here include separate transport and exterior integrations. They leave this full coupled test open. Practical preparation, detector precision, nonlinear stability and application to real astronomical sources are also open.

From the repository root use the [pinned environment and verification instructions](../../docs/VERIFICATION.md#exterior-signal-edition). To reproduce just this study with that Python environment active, run

```sh
cd checkpoint_2027_01_01/front
for program in check_*.py; do python -B "$program" || exit 1; done
python -B geometry.py
python -B signals.py
```

[Verification record](../../verification/FRONT_REPLAY_LINUX.json) · [Previous study](../../checkpoint_2026_12_30/phase/00_READ_FIRST.md)

This AI-assisted research note makes a conditional prediction within classical general relativity and kinetic theory. It presents no experimental detection, priority claim or solution of the unification problem.
