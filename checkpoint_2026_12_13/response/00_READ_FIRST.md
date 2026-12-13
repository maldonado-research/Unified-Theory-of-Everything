# When does a delayed response prevent a bounce?

**Crossing the scalar barrier is insufficient.** If the shell spends too long contracting before the scalar moves, even a successful climb can come too late. A second failure is possible when the force continues after its target has vanished. It can put energy back into the store and stop the climb itself.

[Research report and source archive](https://doi.org/10.5281/zenodo.25163715) · Ricardo Maldonado · 13 December 2026 · AI-assisted calculations and drafting. Independent scientific review remains open.

## Which part of the material is slow?

Both comparisons start from the [guarded receiver](../../checkpoint_2026_12_12/autonomous/MODEL.md). An incident pulse writes energy into a store. Some energy leaks into an internal radiation component. Its density sets the starter force. Field position controls the main transfer. The incoming pulse still has a prescribed end and the shell is isolated afterward.

| Delayed quantity | Conditional result for every mixture of the two specified donor modes |
|---|---|
| **Measured radiation density only.** The force responds immediately to this reading and the field. The sensor carries no assigned energy. | A first minimum occurs for $0<\tau\le0.15$. For $0.551\le\tau\le3.2$ the field clears the barrier yet a bounce is excluded. For larger $\tau$ a bounce is also excluded. [Proof](SENSOR.md) |
| **Entire release coefficient relative to the material density.** Tracking error carries energy and produces heat. | A first minimum occurs by 4.604 time units for $0<\tau\le10^{-6}$ and $0\le\kappa\le5\times10^{-14}$ at nominal area. [Proof](FAST.md) |

These are sufficient ranges under different equations. Neither upper endpoint of a success range is a measured speed limit. The statements assume homogeneous evolution, zero initial donor velocities, cap at least 220, no bath exchange, an unexcited field at rest, and the specified potential and damping. The incident power response is instantaneous. Times and rates are in model units.

## What changes near the boundary?

![The center input keeps contracting. At the same sensor delay the orthogonal input turns at 11.634 model time units.](split.png)

At sensor time 0.388, six of thirteen sampled directions turned and seven did not, although all passed the barrier. For a delayed force, reducing its integrated target strength restored first-climb success at two selected slow response times. The [results and controls](NUMERICS.md) separate a first stall from a demonstrated failure to bounce and explain how the test points were selected.

## What else was checked?

- [Pressure and time](PRESSURE.md) adapts a method from [HDblast](RELATED.md). Under its stated hypotheses a first turn needs less than 0.095 units of initial rest after cutoff on the nonnegative climb. A sensor time constant differs from this actual time at rest.
- [Energy, pressure and local sound speeds](THERMO.md) give a reversible fluid construction for the normalized response. Relaxing the physical coefficient instead changes the pressure when tracking errors carry energy.
- [Thermal fluctuations](NOISE.md) impose a separate work requirement in an ideal driven Gaussian model. This benchmark supplies no temperature or physical cost for the shell.
- [Literature](SOURCES.md) covers 26 bounded paper-index searches, 197 distinct identifiers and selected primary sources. The [public Zenodo inventory](INVENTORY.json) covers 165 versions in nine concepts at the time of review, including ten name-only matches. The [cross-project review](RELATED.md) uses selected public files and tables. No claim of an exhaustive web search or priority follows.

## Reproduction and limits

Use the [repository instructions](../../docs/VERIFICATION.md) and run `python verify.py --full` from the root. The [187-stage receipt](../../verification/RESPONSE_REPLAY_LINUX.json) includes the payload check. The six analytic and data checks cover [work](check_work.py), [pressure](check_pressure.py), [sensor delay](check_sensor.py), [thermodynamics](check_thermo.py), [finite transfer](check_fast.py) and [thermal work](check_noise.py). The six numerical checks cover [LSODA](response.py), [Radau without](radau.py) and [with](positive.py) a controller energy, [solver agreement](check_comparison.py), [sensor dynamics](sensor.py) and [the split](check_split.py).

These are results about effective equations. The construction still lacks a microscopic derivation of its damping, an explanation of the material reference at zero excitation and a demonstration of stability with evolving gravitational perturbations. This study ends at the first radius minimum or a specified stopping event. It does not extend the earlier recollapse proof to every delayed model or establish unification.
