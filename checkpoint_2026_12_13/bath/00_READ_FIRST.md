# Can a reversible reservoir support a bounce?

**13 December 2026 · Ricardo Maldonado · Research hypothesis and reproducible model**

Yes, under the stated homogeneous equations. A contracting shell can reverse even when energy transferred from the scalar remains recoverable. The same expansion history can also conceal a physical problem. Two ways to realize one oscillator give identical homogeneous equations but very different speeds for small disturbances. One fails the local speed test in every nonzero center case examined.

![Three single-mode radius histories and energy returned by one oscillator](bath.png)

At left the red curve reaches a radius below which contraction cannot reverse in these equations. The blue curve reaches a minimum, expands briefly, then reaches a maximum. The green curve continues past the plotted window. At right, the green case returns 73.8% of its first peak comoving oscillator energy during the first decline. Orange marks periods of energy return. Both horizontal axes give time since the incident pulse ended, in model units. [Plot source](figure.py)

## What changed

The [previous study](../response/00_READ_FIRST.md) assigned scalar friction and varied the response of the transfer mechanism. Here we return to instantaneous guarded transfer, remove that friction and its associated heating, and let the scalar exchange energy with internal oscillators. Their energy enters the gravitational equations. Work can change sign while that energy remains nonnegative. Storage leakage and the loading rule remain imposed. The rapid response limit changes the drag by a factor of the local number density.

1. [Action and stress](ACTION.md) derives the reversible matter equations. A chosen density law gives the reservoir radiation pressure. The [turn proof](TURN.md) gives a sufficient integrated error bound on the force kernel and an explicit set of 16,384 frequencies satisfying it. Every angle of the specified two-mode launch gives a first bounce within 4.824 time units of cutoff. The proof bounds feedback on unknown trajectories.
2. [Numerical comparison](NUMERICS.md) covers 83 exponential and 51 single-oscillator cases. All crossed the first potential crest and 91 reached a radius minimum. The grid is exploratory and includes symmetry-related launches. [Exponential response](RADAU.md) and [one oscillator](DIRECT.md) give separate conformal-time calculations. Both solvers agreed on all 43 common first events.
3. [A physical exclusion](FIELD.md) gives the local characteristic test. Giving the oscillator its own conformally coupled wave equation changes the material inertia. All six nonzero center cases exceed the speed limit before the first event. The material carrying an internal oscillator has squared sound speed $1/3$ for positive enthalpy on a prescribed metric. Neither test establishes full gravitational stability.
4. [Spectral resolution](SPECTRUM.md) compares mean work with vacuum work variance on one prescribed drive. [Quantum limits](QUANTUM.md) derives a necessary action scale for a specified rms precision and discusses the continuum limits. It does not assign a probability of a bounce.
5. [HDblast comparison](RELATED.md) relates the finite line before its first echo to an exponential response, then bounds their disagreement on 32 published histories. [Literature](SOURCES.md) distinguishes established oscillator formulas from the shell calculations. The [Zenodo inventory](INVENTORY.json) covers 168 public versions across nine concepts at search time, 158 with matching name and ORCID. Ten name-only results remain unconfirmed. The review selected texts and tables for relevance.

## Reproduce and challenge the result

From the repository root use the pinned dependencies and run `python -B verify.py --full`. The [replay record](../../verification/BATH_REPLAY_LINUX.json) covers 198 stages including the payload check. The [turn checker](check_turn.py) verifies numerical inequalities in rational arithmetic. The continuity, convolution and Fourier arguments require mathematical review. Regenerating the illustration separately uses Matplotlib 3.10.8.

The strongest next test is to perturb the finite internal oscillator model together with the metric and the shell displacement, keeping the material pressure and flux fixed by the same equations. A negative kinetic coefficient, a growing mode on the crossing time scale or a failed junction condition would limit the construction. Deriving the spectrum and initial state from one microscopic medium is a separate open problem.

This is an AI-assisted analysis of an assumed shell model. It neither establishes a physical origin for the shell nor supplies evidence for unification or an observed cosmological bounce.
