# Do the oscillators give back more than they absorb?

**Yes, during a specified interval of the model.** The [previous study](../tensor/00_READ_FIRST.md) proved that a shrinking shell can bounce, keep expanding for at least 5.5 units of its own time and receive some energy back from internal oscillators. It counted only the times when energy was coming back. The present calculation subtracts everything that goes the other way in the same window.

| Internal spectrum | Minimum net return from conformal time 5.9 to 6.056 |
|---|---:|
| Original group with at least 16,384 frequencies | More than $3.2\times10^{-6}$ |
| Allowed mixture of groups, each with at least 16,384 frequencies | More than $2.3\times10^{-6}$ |

These are lower bounds in comoving model units, measured from the end of the incoming pulse. They concern energy exchanged between the internal oscillators and the scalar field. They give neither a percentage of all stored energy nor the change over a full cycle. Time here follows the oscillators. The shell measures the 5.5 duration from its minimum using proper time.

![Two overlapping ideal return profiles and quadratic lower bounds for the net work](net.png)

The left panel shows the positive echo terms used in the estimate for two groups with incommensurate periods. The right panel shows the lower bounds as functions of final scalar momentum. Both minima lie above zero. The [plotting script](figure.py) uses Matplotlib. The proof checks the minima with rational arithmetic.

**Why the extension matters.** Even groups with no common period can return energy together for a while. The proof allows a finite mixture of groups with return times between 5.994 and 6.006. It also allows very small independent changes in the frequencies and weights. A broadly disordered reservoir would require a different analysis. The construction gives a sufficient condition and provides no evidence that nature supplies such a spectrum.

**Method.** Start from the unknown final momentum. Running an inequality backward limits how much energy the scalar could have taken from its potential during the interval. The energy balance then gives a quadratic lower bound on the net return. Minimizing that quadratic removes the unknown final momentum. The method applies to every launch in the [two-mode family with the prescribed receiver](../../checkpoint_2026_12_13/bath/TURN.md).

- [Spectrum, explicit aperiodic example and error bounds](SPECTRA.md) · [Rational checks](check_spectrum.py)
- [Backward comparison and work inequality](NET.md) · [Rational checks](check_net.py)
- [Reproduction instructions](../../docs/VERIFICATION.md) · [209-stage record](../../verification/NET_REPLAY_LINUX.json)
- [Gravitational wave analysis and HDblast comparison](../tensor/00_READ_FIRST.md) · [Sources and search scope](../tensor/SOURCES.md)

This is a conditional result in an assumed homogeneous model. It does not require adding a gravitational perturbation. It leaves the coupled density and gravitational perturbations, the late evolution, the microphysics of the spectrum and observational calibration open. AI-assisted analysis and drafting. Independent scientific review remains open.
