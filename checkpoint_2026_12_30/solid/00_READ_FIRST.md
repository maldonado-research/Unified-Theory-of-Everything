# What can a gravitational echo reveal about hidden orbits?

Ricardo Maldonado · 30 December 2026 · [Zenodo](https://doi.org/10.5281/zenodo.25775545) · [Interactive comparison](https://maldonado-research.github.io/projects/unified-theory-of-everything/#hidden-orbits)

A static cloud can look perfectly spherical even if its particles favor certain directions. Imagine nudging it with a gravitational wave, first stretching it along one axis, then stretching along a different pattern. What do the two echoes tell us about the orbits?

**Two independent shear inputs suffice for one specific reconstruction.** In the [linear model](INVERSE.md), knowing the static geometry and measuring all five return components over time recovers the fourth angular moment as a function of depth. This moment describes correlations among four components of particle direction. We construct distributions that defeat any one fixed input. Finer angular changes can escape even the full five-pattern experiment.

This is a mathematical study in five-dimensional Einstein gravity with negative cosmological constant. The word “echo” refers to a calibrated reflected wave amplitude on a prescribed interval. There is no astrophysical data set or four-dimensional detector prediction.

## What changed since the pressure study?

The [earlier layers](../../checkpoint_2026_12_28/response/00_READ_FIRST.md) could grow unstable even while dissipating energy in compression. Here massive particles move freely on circular orbits. Their spherical stress supports the same static geometry. The [example populations](CONTEXT.md) can even give opposite signs for a local contribution to the shear wave potential while leaving the entire static stress unchanged.

- **Feedback matters.** In a [fixed reflecting cavity](ENERGY.md), the wave and particle displacements have a positive conserved energy for mass parameter 7 on our annulus. At 9 a tapered outer edge permits exponential growth from some wave data alone. These results cover five tensor modes and their radial particle response.
- **Reflection and transmission differ.** In a separate [two-port experiment](EXPERIMENT.md) the leading transmitted contrast cancels for some mass parameter between 1.12 and 1.13. The reflected contrast retains its leading term. See the [computed data](shear.csv) and [independent radial grids](GRID.md).
- **Scalar waves need their own test.** We derive the [free orbit response](STABILITY.md), [two ways to compute the conserved source](RECIPROCITY.md), [the orbit frequencies](SUM.md) and [the leading scalar return](SCALAR.md). The last calculation is perturbative in cloud mass and uses a soft fluid control. The full coupled scalar problem remains open.

![Simulated tensor contrasts for a tapered annulus. At mass 7 reflection has the larger contrast. At mass 1 transmission changes sign as the time weighting varies.](shear.png)

## Reproducing the results

See [verification](../../docs/VERIFICATION.md#hidden-orbits-edition) and [the research inventory](CONTEXT.json). The ten new scripts check the orbit motion, angular averages, energy and inverse identities, scalar source, poles and front, numerical table, independent grids and transmission zero. The interval bound concerns the leading coefficient only. Run `python -B shear.py > /tmp/shear.csv` here in the pinned environment to recalculate the table. The numerical experiments, proofs and code are AI-assisted research subject to independent review.
