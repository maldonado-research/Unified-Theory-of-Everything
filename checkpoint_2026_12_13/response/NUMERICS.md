# Two ways for a delayed response to fail

An excursion ends when the field first reaches the crest or when its velocity first returns to zero after becoming positive. A shell turns when its expansion rate $H$ crosses zero from below. A stalled first excursion need not settle the shell's fate. For the normalized equations and the sensor comparison, reaching $a=\sqrt{2\mu}$ with $H<0$ excludes a later turn under the same regular equations. At and below this radius $\dot H=a^{-2}-2\mu a^{-4}-(1+e)3(e+p)\le0$ because $e+p\ge0$.

## Delay in the force

Use the [normalized energy model](THERMO.md) with cap 220, $\kappa=5\times10^{-14}$ and the guarded launch, without bath exchange. Replace 0.161 in the main profile of [FAST.md](FAST.md) by area $A$. Each entry below counts first-crest passages followed by a first radius minimum among the **same 13 directions**. The other entries in each block of thirteen stalled on the first excursion.

| Response time | $A=0.161$ | $A=0.120$ | $A=0.060$ | Time of radius minimum in the successful column |
|---:|---:|---:|---:|---:|
| 0.000001 | 13 | 0 | 0 | 3.17624 to 3.18466 |
| 0.000100 | 0 | 13 | 0 | 3.17847 to 3.18717 |
| 0.001000 | 0 | 0 | 13 | 3.19459 to 3.20405 |

These are selected grid points. The smaller areas were chosen after a pilot scan of the center input. The table establishes neither uniqueness nor optimality. At the center with $\tau=0.0001$, areas 0.110 and 0.130 also work. At this delay and area 0.161 the store has $x=0.00596$ when the target vanishes at $W$, but $x=-0.05649$ at the first stall. Once the amplitude becomes negative, further depletion returns energy to the store. The [rotation estimate](RADAU.md) explains the mechanism in the zero-cost comparison.

We followed the center input past its first stall for both slow times at 0.161. The radius reached $\sqrt{2\mu}$ in contraction at times 1.64151 and 1.60606, in order of increasing delay. These are the only two stalled trajectories in this table followed to the geometric limit. There is no inference of eventual contraction for every other stall.

[LSODA](response.py) starts from the [archived cutoff states](../../checkpoint_2026_12_12/autonomous/AUTONOMOUS.json). The exact pre-activation evolution of $d$ sets the first integration break. We also break at $W$, the crest or first stall, and the shoulder on a successful climb. The [142 two-resolution results](RESPONSE.json) include 117 matrix entries, five extra center times at the nominal area and twenty extra center areas at the slow times. The maximum absolute junction residual at fine solver samples was below $5.0\times10^{-10}$. Stored extrema of the controller energy and stability margins are sampled diagnostics.

A [separate comparison](check_comparison.py) uses all 24 [zero-cost Radau runs](RADAU.md), all 13 [positive-cost Radau runs](POSITIVE.md) and two additional normalized Radau runs at area 0.060 and time constant 0.001. The largest difference in first-event time across these 39 matched pairs was below $8\times10^{-11}$. The 27 turns agreed within $2.5\times10^{-8}$ in time and $6.4\times10^{-10}$ in radius. The matched pairs overlap the matrix. They are numerical cross-checks of models with common launch inputs.

## Delay in the measurement alone

Here [only the density sensor](SENSOR.md) has a lag. We chose $\tau=0.388$ after a scan located a change between 0.385 and 0.390. At 0.388 all 13 mixtures cleared the shoulder. Six shells reached a minimum and seven reached the limiting radius in contraction. For example,

| Input | Activation | First crest | Final event | Time from cutoff |
|---|---:|---:|---|---:|
| Center | 0.079972 | 0.098567 | Limiting radius | 23.42935 |
| Orthogonal | 0.079677 | 0.098508 | Radius minimum | 11.63387 |

![At the same sensor time two nearly coincident contractions separate. The orthogonal input reaches zero expansion rate while the center input remains negative.](split.png)

[The physical-variable calculation](sensor.py) integrates the readout in wall time throughout the pulse using the earlier donor equations. It repeats 16 time constants at three directions and adds ten directions at 0.388, giving [58 runs](SENSOR.json). The three common inputs all turn at 0.385 and all reach the limiting radius at 0.390. The [comoving Radau replay](check_split.py) takes the saved initial sensor values at cutoff and the preceding edition's launch states. It evolves the energy separately. All 13 outcomes at 0.388 agree, with final times differing by less than $1.1\times10^{-6}$. [Figure code](figure.py) uses that replay.

All times are in dimensionless model units. These are deterministic, adaptively selected tests, with repeated and sign-related directions. The counts have no probability interpretation. A numerical split inside the gap between sufficient bounds does not locate a universal critical point.
