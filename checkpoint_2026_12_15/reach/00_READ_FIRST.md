# Local contraction during overall expansion

Can a shell that begins contracting everywhere expand as a whole while a small region continues to shrink? **Yes, in the local model studied here.** We exhibit initial data and evolve the material without an imposed driving force. A related family even has a local volume maximum simultaneous with a minimum of the whole synchronized slice.

These are short-time results near a nearly stationary state of a three-dimensional closed shell in five-dimensional gravity. We choose local gravitational data and start on the branch after the scalar field has crossed the shoulder of its potential. The original incoming pulse has a nondegenerate turn. Whether its evolution can enter the regime studied here is open.

## The main example

1. Start with uniform stress, scalar field, scalar velocity and contraction. The internal oscillators are at equilibrium. Vary the density of the material markers, compensating the energy assigned to each marker so the physical stores stay uniform.
2. The material equations turn the marker difference into a force difference. Geometry and pressure gradients both enter. The first angular difference in the local expansion appears at **third order in elapsed time**. [Derivation and examples](MARKER.md)
3. With a single pattern and a particular adjustment of the initial contraction, two polar caps keep shrinking. In the short-time limit their combined initial volume fraction approaches **11.14%**. This describes the fraction of material affected. The change in its volume is much smaller.
4. In a numerical case, the whole Gaussian slice grows by about $4.07\,10^{-22}$ of its volume while the polar rest element shrinks by about $8.08\,10^{-22}$ of its volume. Without the variation the pole expands at the comparison time. [Series calculation](SERIES.md) · [Direct oscillator calculation](SECOND.md)
5. A separate preparation starts with nonzero stored energy at release. Three vanishing sums over the oscillators preserve the leading early response. The signs persist in a numerical evolution after release. The preceding scalar drive is imposed. [How to prepare it](MOMENTS.md) · [Numerical test](PREPARED.md)

The very small effect and the tuning matter. These examples establish a possibility within the model. They provide no evidence for an observable cosmic bounce.

## What the original launch cannot do

**Correction to [Edition 38](https://doi.org/10.5281/zenodo.25221373).** The radiation label increment in the earlier two-pulse preparation omitted the oscillator energy $E_b$ of the reference solution. The required increment is $E_b+c_b^4\,10^{-6}-E$. The [corrected note](../memory/TRANSLATION.md) and [direct check](check_repair.py) recover the intended density and opposite signs. In the central example the original expression would give a density of about $0.00000502$ instead of $0.00037408$.

The corrected label exceeds what the earlier [writing prescription](LABELS.md) can supply. Independently, [a displacement bound](DISPLACEMENT.md) rules out those low-energy records and the exact quiet reset at the field value used here, for a quiet start at zero field under the stated duration and variation limits. A [joint force and energy test](BUDGET.md) inspired by [HDblast](RELATED.md) restricts what even freely chosen phases can achieve after such a start. These exclusions concern particular histories and data. They leave open the same local motion via other histories.

## How much depends on gravity and the choice of clock?

| Question | Calculation |
|---|---|
| Which equations evolve freely, and what is supplied? | [Local equations, conserved currents and vacuum extension](LOCAL.md) · [Boundary geometry](BOUNDARY.md) |
| Can the two definitions of total volume turn at different times? | [Clock comparison and ordering of the extrema](CLOCKS.md) |
| Could the surrounding gravitational field conceal the marker variation? | [Cancellation by initial tidal data](TIDES.md) · [Unique minimum change of the mean](COST.md) |
| Can scalar variation produce opposite motion with a uniform marker? | [A second local family](FIELD.md) · [Two turns merging as the variation vanishes](NEAR.md) |
| Has local collapse alongside expansion been studied before? | [Prior work and search scope](SOURCES.md) |

The next test is to determine the tidal data from the incoming and returning waves and to enforce the original loading constraints at the same time. A global solution must also connect to the donor. The local analytic extension gives neither condition.

See the [reproduction instructions](../../docs/VERIFICATION.md). The derivations, computations and writing are AI-assisted and await independent scientific review.
