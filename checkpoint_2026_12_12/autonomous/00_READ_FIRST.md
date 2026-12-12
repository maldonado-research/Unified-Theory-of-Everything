# Can the shell reverse without a scheduled release?

**Yes, for a specified homogeneous material.** The [previous receiver](../coherent/MODEL.md) knew when to rotate stored energy into the scalar. Here a small continuous loss feeds a radiation component. Its density starts the field moving. Field position then controls the rest of the transfer. The same equations run throughout. The incoming pulse still has a prescribed end, and the shell is isolated thereafter.

The [HDblast comparison](ARCHIVE.md) shows why timing matters. Two pulses that differ in shape can end on opposite sides of a potential crest when a model switches at the same instant. This study asks whether a material can make that decision from its own state.

## What follows from the equations

1. [Capture](WRITE.md) uses the instantaneous input power and the stored amplitude. At coupling cap 220 or greater, more than 99.55% of the excitation energy at cutoff is in the store for **every mixing angle** of the specified two modes with zero initial velocities.
2. [Release](TRIGGER.md) starts after illumination and carries the scalar over the crest and past the shoulder in less than 0.044 model time units after cutoff. This includes the stated range of heat exchange and a reserve of up to 4% of the transfer interval for the starter alone.
3. [Gravity](RETURN.md) gives a first minimum of the radius by 4.604 units after cutoff, with $a_b>4.54965$ and $\dot H_b>0.00242$. Under continued isolation and the specified damping, the radius accelerates for at least 18,000 units after the minimum and grows by more than 495 e-folds over that interval. The logarithm of the radius ratio at the subsequent maximum lies between 980 and 1,112. The shell then contracts again.

The bounds concern dimensionless model quantities. They require the chosen pulse family, energy scales, laws and initial state. No fit to a cosmological data set or independent scientific review has been performed.

## What can go wrong

- [A small initial displacement](SENSITIVITY.md) can bypass the starter. In 15 matched tests, early passage through the transfer interval fell from eight cases to zero when the starter had the first 4% to itself. An energy inequality explains the protection while the gate is closed. The tests stop at the first event.
- [Pressure and entropy](THERMO.md) constrain the choice of material. The scaled law admits a reversible fluid energy with the specified pressure. It requires a conserved marker even at zero excitation. The unscaled law fails this test within the stated class. Neither result supplies a complete dissipative action.
- [Spatial variations](SPATIAL.md) expose a difficulty at the onset of illumination. Characteristic speeds at positive radiation density on a fixed metric do not resolve a vacuum boundary or establish gravitational stability.
- [A gauge field comparison](GAUGE.md) produces magnetic energy on a three-sphere. The specified smooth scalar-only interaction cannot restart the field after holding it exactly at rest throughout capture.

## Reproduce and compare

Read the [model and initial data](MODEL.md), [independent numerical comparison](LONG.md), [literature review](SOURCES.md) and [project inventory](ARCHIVE.md). The two solvers agree within $2.8\times10^{-10}$ on the first turn time in 39 nominal cases. Of 96 controls, 78 parameter endpoint tests and six moderately delayed starts turn. Six starts with zero starter force stay locked and six with a much higher threshold contract past the limiting radius. The numerical runs use zero bath exchange. Six long integrations use the two unguarded rules. The late maximum follows from bounds beyond the reach of those runs.

From the repository root, follow [installation and verification](../../docs/VERIFICATION.md) and run `python verify.py --full`. The [release receipt](../../verification/AUTONOMOUS_REPLAY_LINUX.json) covers the manifest and 174 subprocesses.

| Question | Files |
|---|---|
| Which inequalities were checked? | [Capture](check_write.py), [trigger](check_trigger.py), [turn and return](check_return.py) |
| What material assumptions were tested? | [Thermodynamics](check_thermo.py), [propagation](check_spatial.py), [gauge fields](check_gauge.py) |
| How were the trajectories checked? | [DOP853](autonomous.py), [saved values](AUTONOMOUS.json), [Radau](independent.py), [displacements](test_pretrigger.py), [gauge sample](gauge_sample.py) |

[Archived edition](https://doi.org/10.5281/zenodo.25135889) · Ricardo Maldonado · 12 December 2026 · AI-assisted analysis and drafting. This conditional shell calculation leaves the particle-physics questions and the proposed unification open.
