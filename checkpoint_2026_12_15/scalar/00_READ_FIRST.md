# Can the shell bounce while a small region turns the other way?

**Yes, in the specified model.** A minimum of the whole shell's volume can coincide with a maximum of the volume carried by a small patch. At the chosen instant the expansion is zero everywhere. The proper derivative of that expansion can have opposite signs in different places.

This distinction was invisible on the [homogeneous backgrounds](../../checkpoint_2026_12_14/net/00_READ_FIRST.md). This study includes local density gradients and five-dimensional gravity. It also shows how to evolve a linear scalar gravitational wave and the responding material through the minimum. The local examples start with specified data near the turn. Whether the original launch produces them is open.

![The degree 20 profile creates a local volume maximum near a density dip while other regions have a minimum](turn.png)

The left panel shows part of the initial sphere for angular degree 20 and log amplitude $1/220$. At the pole the **material** energy density is about 0.454% below its homogeneous value. The scalar field and tension are excluded from that percentage. At right the bands bound the proper derivative of one third of material expansion. Orange guarantees a local maximum, green a minimum and gray leaves the sign undetermined by these bounds. Both measures of total volume have strict minima. [Figure calculation](figure.py)

## How sharp is the threshold?

Write $L=\ell(\ell+2)$ for the angular eigenvalue and $B=12a_b^2\dot H_b$ at the homogeneous minimum. In the stated family the critical log amplitude lies between $B/L$ and $B/(L-0.00083)$. The bracket also holds when total particle count is fixed. Its relative width is below 0.0104% for every degree from two upward. This is a bound on a threshold given the background. It gives no growth rate or observational precision.

- [Nonlinear construction](BULK.md) gives analytic wall and vacuum solutions in a neighborhood of the turn and compares the two volume measures.
- [Threshold proof](THRESHOLD.md) locates the first reversal and explains why the amplitude and its first spatial derivative alone cannot protect the sign.
- [Intrinsic test](INTRINSIC.md) gives a sufficient condition for continued expansion along a material trajectory. It assumes bounds on the driving terms throughout the interval.

## Can we evolve the disturbance?

- [Material response](MATERIAL.md) keeps the internal oscillator clocks. The pressure changes even where the total density momentarily stops changing. A single pressure law depending on density alone fails. Two preparations with identical initial stress can give different curvature derivatives.
- [Junction conditions](JUNCTION.md) and [vacuum test](BULK_TEST.md) check the moving interface and all 15 components of the linearized five-dimensional vacuum equations in the reconstruction.
- [Gravity and matter together](MASTER.md) supplies a regular evolution system for each fixed degree on a vacuum triangle bounded by light rays and the moving shell. The missing gravitational data enter along one light ray. [Nine numerical examples](NUMERICS.md) cross the turn at three resolutions for the exponential response. These simulations use a different spectrum from the nonlinear threshold proof.
- [Project comparisons](RELATED.md) explain why the later flat approximation from HDblast cannot simply be continued through zero expansion. [Literature](SOURCES.md) records equation-level comparisons. The [Zenodo inventory](INVENTORY.json) covers 178 public metadata versions in nine collections at search time, with 168 matching the creator name and ORCID. Ten match only by name. Only selected texts were examined.

## Reproduction and limits

Follow the [root instructions](../../docs/VERIFICATION.md). The [218-stage receipt](../../verification/SCALAR_REPLAY_LINUX.json) includes eight new algebra and inequality checks plus the numerical evolution. The figure separately requires Matplotlib. The checks accompany the proofs and cannot replace independent scientific review.

The calculations use a reflection-symmetric shell, a prescribed material law and an ideal continuum description of space. A real material may have a short-distance cutoff. The local extension is analytic and permits different bulk initial data. The wave evolution assumes an incoming characteristic profile. Neither result establishes global stability, instability from the launch, an observed cosmic bounce or a unified physical theory. AI-assisted analysis and drafting.
