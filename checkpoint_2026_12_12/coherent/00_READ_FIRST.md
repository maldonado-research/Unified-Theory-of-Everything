# How a closed shell can bounce, expand and still recollapse

**Ricardo Maldonado · December 12, 2026 · [Zenodo edition](https://doi.org/10.5281/zenodo.25135184)**

The [previous material](../drive/00_READ_FIRST.md) cannot stop the contraction. Most of the incident energy goes into radiation and stays there. This edition changes the receiver **from first light**. It stores part of the pulse in a form that can drive a scalar field. Once the field climbs a barrier, its potential energy can slow the contraction and reverse it. The choice of when to dissipate the field's motion matters.

**The main result is a conditional existence proof for a specified homogeneous shell.** It covers every initial angle of the two donor modes with unit total squared position and zero initial velocities. The construction uses a signed input, a prescribed rotation at cutoff and stronger damping after the climb. It also assumes that radiation stays on the shell, no wave returns and the late potential is quadratic with zero minimum. Those assumptions can change the outcome. There is no observational calibration, microscopic realization or proof of unification.

## What follows from the equations

| Question | Answer for the stated model |
|---|---|
| What prevents a turn? | For any first turn more than 94.452% of the comoving pulse energy must be available. Reaching the barrier by the first turn requires more than 97.090%. A coupling cap of 34 or less cannot meet even the first requirement. |
| What suffices? | At least 99.36% available at cutoff, immediate finite rotation and the specified staged damping. A signed controller at cap 200 or two real amplitudes using the donor clock and radius at cap 250 suffice. These caps are upper bounds on what is needed. |
| How soon does the turn occur? | Within 4.449 wall time units after cutoff, at radius above 4.56029. |
| Does expansion persist? | For at least 18,000 units after the turn the radius accelerates and grows by more than 495 e-folds. An e-fold means a factor of $\exp(1)$ in radius. |
| Does expansion last forever? | Under the unchanged isolated law the radius reaches a strict maximum, then contracts again. The total logarithmic growth from minimum to maximum is between 980 and 1,112 e-folds. Only the earlier interval is certified as accelerated. |

These are dimensionless bounds. The very large numbers highlight the consequences of the imposed friction, retained heat and long isolation. They are **not estimates for the age or growth of our universe**. In particular the radiation term eventually matters even though it becomes numerically tiny during rapid expansion.

## Reading the proof

1. [Equations and changing the material](MODEL.md) and [enclosures at cutoff](ANGLES.md) specify the initial-value problem.
2. [A necessary test from the entire contracting trajectory](GATE.md) and [all-angle thresholds](UNIFORM.md) separate gravity from capture. [Applying the test to the preceding material](RETRO.md) clarifies the different meaning of bath depletion.
3. [Optimal bounded capture](CONTROL.md) derives a sharp ramp bound. [One real amplitude can miss a direction](RELATED.md). [Two coordinates with clock information](TWO.md) give a constructive remedy. Both approaches start with empty stores.
4. [Rotation, climb and first turn](TURN.md) uses a finite sequence of rational inequalities. [Accelerated expansion](EXPANSION.md), [eventual recollapse](LATE.md) and [sharper growth and time bounds](BOUNDS.md) give the later history. The last result uses heat deposited during just one time unit near the end of the certified accelerated interval.

## What could break the construction?

![Thermal drag at cap 500 gives a temporary turn for one pulse and none for the other. With constant drag both expand to time 120.](capture.png)

- [Thermal control and near-threshold tests](TESTS.md). With damping tied to the residual heat, maximizing coherent storage can suppress a turn. Swapping just the heat fractions between two cases swaps their fates.
- [Fixed wall-time receiver](GRAMIAN.md) and [release of one or two amplitudes](FIXED.md). Sharing one preset schedule works on the sampled arc with two outputs. Rotating the inputs by a quarter cycle makes the same schedule ineffective.
- [Long numerical check](LONG.md). Three signed-controller examples give about 523 e-folds by time 18,000 measured from cutoff. The proof of recollapse does not extrapolate these integrations.

## Reproduce and challenge

Use the [pinned environment and full verifier](../../docs/VERIFICATION.md). The [two-phase replay](../../verification/COHERENT_REPLAY_LINUX.json) combines 144 inherited subprocesses, 20 new checks and the root manifest. The scripts verify algebra, constants and numerical comparisons. The accompanying proofs still need independent scientific review. Figure rendering is optional with Matplotlib 3.10.8.

[Source review and equation comparisons](SOURCES.md) · [HDblast and Zenodo inventory](ARCHIVE.md) · [Related project methods](RELATED.md) · [Research roadmap](../../docs/ROADMAP.md)

The next physical test is to replace the scheduled control with a local dynamical receiver that accounts for its clock, switching work and stress. Spatial stability and returning radiation could invalidate the homogeneous example. A useful test of necessity would be to construct a receiver that succeeds without access to the donor clock over the whole circle.

AI-assisted calculations and drafting. Original contributions follow the repository license. Linked sources retain their own terms.
