# Three numerical trajectories through model time 18,000

For the [signed receiver](CONTROL.md) at cap $F=200$ with [staged damping](TURN.md), all three sampled launches turn once and remain expanding through $t=18000$. Here $t$ starts at **donor cutoff**. The last sample therefore falls about 3.13 model time units short of 18,000 units **after the turn**. The [uniform analytical estimate](EXPANSION.md) uses the latter clock.

The launch angle is the center plus the listed factor times the difference between offset and center. The growth column gives $\log[a(18000)/a_{\min}]$. All quantities are in the [dimensionless model](MODEL.md).

| Factor | Accessible fraction | Turn time | Minimum radius | $\dot H$ at turn | Growth in e-folds | $H(18000)$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.99992162 | 3.128869 | 4.604894 | 0.00387218 | 523.01628 | 0.000684004 |
| 1 | 0.99982163 | 3.128303 | 4.604914 | 0.00387290 | 523.01802 | 0.000684006 |
| 2.5 | 0.99960302 | 3.127380 | 4.604944 | 0.00387416 | 523.02162 | 0.000684010 |

## How the calculation handles large expansion

Run `python long_run.py` in this directory. The [script](long_run.py) recomputes the three launches with the [comoving Radau solver](receiver_independent.py). It uses $N=\log(a/a_0)$ with $a_0$ the cutoff radius, so the solver never needs $a^4$. It takes the release through the rotation, crest and shoulder with DOP853, finishing each segment at its boundary. After the shoulder, $\gamma=8$ and the drive has ended. Combining the redshifting store and radiation in $B=x^2/2+\rho$ gives

$$
\dot B=8u^2-4HB,\qquad
\dot H=y-2\mu y^2-(1+e)(3u^2+4B),
$$

where $y=a_0^{-2}\exp(-2N)$ and $e=V+u^2/2+B$. Radau evolves $H$ directly through the turn and up to the endpoint. The accepted samples from the turn onward have $\dot H+H^2>0$. As an additional check, a separate integration starting at $t=20$ uses $H=+\sqrt{e(2+e)+\mu y^2-y}$ after the expanding branch has been established.

Two release resolutions gave growth values within $4\times10^{-7}$ e-folds. The fine runs had maximum absolute Friedmann residual below $3\times10^{-14}$ at sampled points. The positive-branch comparison differed by less than $6\times10^{-8}$ e-folds and $1.7\times10^{-11}$ in final $H$.

These are numerical checks on three trajectories. They provide no interval enclosure or observational calibration. At large $N$ the curvature terms become smaller than floating-point resolution and eventually underflow. They are negligible at the reported endpoint relative to $H^2$ but can matter on much longer timescales. The calculation stops at $t=18000$ and cannot decide the fate of the shell by extrapolation.
