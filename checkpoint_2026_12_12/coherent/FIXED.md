# Fixed timing, with no access to the donor clock

The [two-coordinate guarantee](TWO.md) uses the donor's clock rate. This separate test asks whether we can use the **same prescribed wall-time controls** for every pulse. Set wall time to zero at first light. Design the two write functions from the two endpoints of the test arc, exactly as in the [Gramian calculation](GRAMIAN.md). End writing at wall time 0.01. At that time, begin the same finite rotation as in [the release equations](MODEL.md) with **constant** damping 1. The window does not follow each pulse's endpoint.

## Why the number of outputs matters

In the fixed linear write problem any one real passive linear amplitude obeys the two-input bound $(1+|\langle p,q\rangle|)/2$ on the smaller accessible fraction of two normalized pulses. The two computed endpoints give approximately 96.907%, below the [uniform lower limit](UNIFORM.md) of 97.090% for a climb followed by a turn. Thus the numerical overlap points to an obstruction for **every fixed linear projection** on this pair when all remaining energy stays radiation. The overlap uses floating-point integrals. Only the inequality relating it to the accessible fraction is exact. A turn without first reaching the barrier lies outside this particular argument.

A stronger test allows unequal required fractions $b_p,b_q\in(0,1)$. An abstract real contraction can beat both strictly exactly when
$$
\arccos\sqrt{b_p}+\arccos\sqrt{b_q} > \arccos|\langle p,q\rangle|.
$$
Normalize its Riesz vector, choose the signs giving positive projections and apply the angular triangle inequality. Conversely a unit vector along a shortest great-circle arc between the sign-aligned inputs can be chosen within both open caps. Finite coupling and bandwidth remain separate constraints.

## Releasing one or both coordinates

- **First coordinate.** Use only the first, positive coordinate in the original arc. The second remains radiation. This is a fixed projection.
- **Both coordinates.** Use the same rotation on each coordinate with the radial scalar potential. The invariant line argument in [MODEL.md](MODEL.md) avoids a measured direction or a pulse-dependent switch. It requires the two-component scalar.

Between the individual cutoff and 0.01 the memory may still couple to its bath even though $J=0$. The sum redshifts as radiation. Thus it is exact to propagate this sum to 0.01 and then apply the final stored fraction. The [calculation](fixed.py) implements the equivalent operation of back-scaling the final pieces and redshifting each for the wait. No individual fraction during that wait is inferred. It independently compares all cutoff times and incident energies in [TEMPLATES.json](TEMPLATES.json) and [RECEIVER.json](RECEIVER.json).

| Readout | First climb stops short | Expanding at 120 | First turn times |
|---|---:|---:|---:|
| First coordinate | 6 | 11 | See individual rows |
| Both coordinates | 0 | 17 | 4.13747–4.14236 |

Times in [FIXED.json](FIXED.json) run from each physical cutoff. All two-coordinate turn radii lie between 4.58585 and 4.58595. Two release resolutions agree on these classifications. The 17 shifted controls in the write calculation retain less than 77%, ruling out the proposed climb followed by a turn on those inputs under the floor assumptions. We did not simulate their release. The templates are specialized to a small arc, and the finite tests provide no guarantee between grid points. The [all-angle proof](TURN.md) uses different inputs to the controller, a different clock, immediate readout and a different damping law.
