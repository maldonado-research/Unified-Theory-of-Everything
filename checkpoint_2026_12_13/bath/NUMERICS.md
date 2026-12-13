# Two reservoirs, two independent numerical checks

Every trajectory starts at an archived [guarded cutoff state](../../checkpoint_2026_12_12/autonomous/AUTONOMOUS.json). Each reaches the first crest. We count a turn when the contracting wall reaches $H=0$ with $\dot H>0$. Otherwise the solver stops at $a=\sqrt{2\mu}$ with $H<0$. Times are wall proper times from cutoff. The [Drude](ACTION.md) rate $\Lambda$ and the one-mode squared coupling $\lambda^2$ at frequency $1/4.7$ describe different models, even when their numerical values coincide.

## Full grids

The three core inputs are center, offset and orthogonal. The full set adds cubic, antipode and sectors 0 through 7. Each table entry counts turns divided by launches **at each listed value**. Recrossings count all later passages through the crest in either direction before the first endpoint, per launch.

| Reservoir | Parameter values | Turns | Recrossings |
|---|---|---:|---:|
| Drude | 0.01 | 0/3 | 0 |
| Drude | 0.05 | 0/13 | 2 |
| Drude | 0.055 | 5/13 | 2 |
| Drude | 0.06, 0.1 | 13/13 | 2 |
| Drude | 1, 10 | 3/3 | 0 |
| Drude | 100 | 13/13 | 0 |
| Drude | 1,000, 10,000, 1,000,000 | 3/3 | 0 |
| One mode | 0 | 0/3 | 0 |
| One mode | 0.05 | 0/13 | 0 |
| One mode | 0.055 | 13/13 | 0 |
| One mode | 0.06 | 3/3 | 0 |
| One mode | 0.1 | 13/13 | 2 |
| One mode | 0.3 | 3/3 | 2 |
| One mode | 10 | 0/3 | 38, 38, 39 |

The [Drude grid](BATH.json) gives 59 turns in 83 runs. At 0.055 only orthogonal and sectors 2 through 5 turned. The [one-mode grid](SINGLE.json) gives 32 in 51. The absence of turns at weight 10 rules out a simple monotone success rule for the sampled one-mode dynamics. Counts reflect selected inputs and give no population probabilities.

## Saved cross-checks

The proper-time implementations [bath.py](bath.py) and [single.py](single.py) use LSODA. The independent conformal-time Radau calculations cover [all 33 core Drude cases](RADAU.md) and [10 one-mode cases](DIRECT.md) with center and orthogonal at 0, 0.05, 0.055, 0.06 and 0.1. All shared first events and recrossing counts agree. The table gives rounded maxima of absolute differences and the absolute acceptance limits used by [check_match.py](check_match.py).

| Quantity | Drude | One mode | Limit |
|---|---:|---:|---:|
| Initial crest time | 5.17e-12 | 5.44e-12 | 1e-10 |
| Subsequent crest times | 7.41e-10 | 5.56e-10 | 1e-8 |
| First endpoint time | 1.89e-7 | 6.83e-8 | 1e-6 |
| Radius | 1.30e-9 | 8.80e-10 | 1e-8 |
| $H$ | 6.29e-11 | 3.76e-11 | 1e-9 |
| $\dot H$ | 8.93e-11 | 8.02e-11 | 1e-9 |
| $\phi$ | 3.03e-9 | 7.79e-10 | 1e-8 |
| $u$ | 2.90e-9 | 1.11e-9 | 1e-8 |
| Comoving reservoir energy | 3.42e-11 | 1.14e-11 | 1e-9 |

From this directory run `../../.venv/bin/python -B check_match.py` for the saved records. For fresh integrations run each of `bath.py`, `radau.py`, `single.py` and `direct.py` with the same interpreter. Each runs two resolutions with the maximum steps halved on refinement. Relative solver tolerances in that order are 2e-11 to 2e-12, 4e-9 to 2e-10, 3e-11 to 3e-12 and 1e-9 to 2e-11.

The LSODA replay comparisons use relative and absolute tolerances of 2e-5 and 2e-9 for Drude and 3e-5 and 1e-8 for one mode. For the highly oscillatory weight 10 case, the latter **absolute** tolerance on final $\phi$ increases to 3e-8. Its 38–39 recrossings have only the two LSODA resolutions. Event detection can miss closely spaced crossings. The displayed differences measure agreement, without rigorous bounds on exact solutions.

## After a turn

Only the center one-mode LSODA runs below continue past the first turn. The continuation stops at the first downward zero of $H$, radius 100 or time 100.

| Weight | Turn time | Later endpoint | Time | Radius |
|---|---:|---|---:|---:|
| 0.055 | 7.355229 | Maximum radius | 9.203252 | 4.514277 |
| 0.1 | 5.276448 | Expanding | 40.594541 | 100 |
| 0.3 | 4.338226 | Expanding | 36.344437 | 100 |

A first turn can be temporary. Reaching radius 100 leaves the subsequent fate open. These are homogeneous trajectories. The [local sound test](FIELD.md) fails before the first turn for the conformal field interpretation of all three, despite identical homogeneous equations for the internal oscillator.
