# What can gravitational waves reveal about matter?

Ricardo Maldonado · Unified Theory of Everything research program · [Edition 45](https://doi.org/10.5281/zenodo.25400740) · 18 December 2026

A cloud changes both when a wave arrives and what the receiver measures. Our [previous study](../budget/00_READ_FIRST.md) showed that two spherical clouds can give the same travel times over part of the cloud. Here we send **two angular patterns** through the cloud to see whether we can tell those cases apart.

**In the mathematical model the distinction exists. In a finite simulation it can be too small to use.** This work uses general relativity in five dimensions, a static cloud, a moving dust shell and a reflecting receiver. All the new pulse comparisons are controlled calculations with known inputs. There are no observational data.

## What the receiver sees

![Wave differences fall from about 889 to 0.01772 parts per million after adjusting the launch of every ray. The shear comparison ranges from 0.018 to 0.958 parts per billion.](medium.png)

The left panel compares the wave at the wall with the same test in an empty core. We adjusted the launch to match one arrival, then two, then all the arrivals. The right panel keeps the geometry and launch fixed and changes only how strongly the cloud resists shear. A and B use short and long preparations. Static and clock refer to two density estimates from the previous study. All four shapes are rescaled to the same mass. Each difference is divided by the peak reference wave.

- [Propagation and data definitions](PROPAGATION.md) derive the tensor equation, cross the moving shell and give values for all four profiles. [A second numerical method](TRANSPORT.md) checks propagation on the same paths. [Download all traces](waves.csv).
- [Two angular patterns](TWO_MODES.md) separate the effect of the geometry from an unknown local resistance to shear. In the earlier timing example, the recovered integral differs by only about $5.9\times10^{-15}$.
- [A test that rejects a precise-looking answer](PRECISION.md) uses the known total mass and the optical rate at the outer end of the band. In one simulation this test rules out every finite wave estimate we tried. Farther inside, a 12-pulse test passes this necessary condition. We also derive a choice of pulse lengths that minimizes the worst effect of bounded reading errors for a given polynomial extrapolation order.

## What is still missing

The [earlier expansion calculation](../synchronization/00_READ_FIRST.md) used a scalar-type gravitational perturbation. A tensor perturbation stretches and compresses different directions with zero linear change of volume. Its small waveform errors cannot be added to an expansion contrast.

- [A counterexample](SCALAR.md) holds every tensor result fixed while changing the local scalar curvature response. It also tests a separate choice of matter in a small region. The next test is a coupled scalar calculation with a specified, stable matter law and a moving boundary.
- [An elastic action](ELASTIC.md) supplies the local shear law, but has a high angular frequency instability near a vacuum edge in the fixed-metric scalar analysis. [Free streams](STREAMS.md) can retain memory. [A thin layer](THIN.md) can reflect even when its concentrated potential vanishes.
- [HDblast comparison](RELATED.md) gives an example with an oscillating radius, an oscillating tensor quadrupole and a growing scalar quadrupole. [Primary references](SOURCES.md) and the [search record](SOURCES.json) document a bounded literature review.

## Reproduce the calculation

Use the [pinned environment and verification instructions](../../docs/VERIFICATION.md#tensor-wave-edition). From this directory, run `python -B check_identify.py` for the inverse problem and the failing consistency test. The test passes when it correctly rejects the inconsistent estimates. Run `python -B experiment.py > /tmp/waves.csv` for the plotted data. The [full record](../../verification/MEDIUM_REPLAY_LINUX.json) distinguishes reruns and verified earlier results.

AI-assisted working research. The derivations, code and interpretation require independent review. This study establishes neither a new fundamental law nor a unified theory.
