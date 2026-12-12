# What carries the heat on an expanding shell?

**12 December 2026 · Unified Theory of Everything research program · material stress and the first reflected pulse**

A closed shell can store some of an incoming pulse in a field, send some into a wave reservoir and convert some into heat. The [first echo calculation](https://doi.org/10.5281/zenodo.25113578) specified the rate of heating. It left the carrier of that energy unspecified. We tested what changes when the carrier is a second set of waves moving with the same material.

**All 12 early bounces among the 17 selected mixtures survived. The time available to the returning wave changed.** In the original base model, neither reference history had enough conformal time to receive an echo from internal distance 2.5. With the new heat carrier, both receive it during expansion. In the adjusted model, both echoes now arrive while the interaction is still changing. The earlier contraction theorem applies to a different heat law and late state.

![Deficits in comoving wave energy at the end of the first returning pulse. Center 12.2 and 49.1 percent, offset 2.1 and 21.5 percent, for the base and adjusted interactions respectively.](reservoir.png)

The percentage compares the energy left in **one wave reservoir** with the corresponding value in a run without a return. In all eight reflected histories the shell is still expanding at the end of the returning launch pulse, with a slightly lower expansion rate than the matched control. The comparison stops there and assumes no prompt reply from the exterior.

## What is derived and what is chosen?

1. [The material current](CURRENT.md) gives a test of motion transverse to compression. For a minimal current carrying only the first reservoir and its interaction, the kinetic coefficient goes negative during each reference launch. This rules against that specific material completion. The homogeneous equations alone do not fix the transverse sector.
2. [A bound on the pressure response](HEAT.md) shows why a simple conservative wave carrier cannot implement the old heating law at every volume with zero interaction pressure. The bound is attained by one heat channel. We chose a semi-infinite line, a common material current and zero extra contact pressure at an empty endpoint.
3. [The trajectory comparison](HISTORIES.md) includes 17 mixtures and 12 return calculations for two reference launches. With both reservoirs moving together and the extra stress included, the combined kinetic coefficient was positive at the positive-time samples tested. It is zero at first light. Spatial stability remains open.
4. [A separate restriction on the earlier interaction](DENSITY.md) gives a sufficient density-slope bound for contraction with the **original** heat law. It also explains why an incident field shift symmetry can make two proposed quiet states incompatible. The numerical bound is illustrative and depends on the material normalization.
5. [The HDblast comparison and public inventory](ARCHIVE.md) cover the moving switch and stretching donor channel. [Primary sources](SOURCES.md) check the material action and half-line assumptions.

## Reproduce

Use the [repository environment](../../requirements.txt). Run from this directory with assertions enabled.

~~~sh
python check_material.py
python check_density.py
python material.py
python kinetic_independent.py
python reflection.py
python return_independent.py
~~~

[Launch and arrival data](RESULTS.json) and [reflected pulses](REFLECTION.json) are checked by default. The two producer scripts accept an optional output path via `--output`. [The chart](figure.py) uses Matplotlib 3.10.8. The [upstream inputs and license](../wave_capture/NUMERICS.md) also apply here. The new code changes the variable choices, heat coupling, pressure, stopping tests and return calculation.

This study tests effective actions in a homogeneous model. It supplies no measurement of a cosmic echo, identification of the heat carrier with fundamental particles, or confirmation of unification. The next physical test is the joint motion of the material, scalar and wave endpoints under spatial compression. The next dynamical test is to propagate the later emission and exterior response through the rest of the first return.

Ricardo Maldonado research program. AI-assisted calculations, checks and drafting. Independent scientific review remains open.
