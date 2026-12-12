# Independent integrations of three autonomous readouts

All three readouts give a first turn in all thirteen sampled directions. The table shows the five named directions. Six trajectories continued to $t=18000$ remain expanding, with about **523 e-folds** of radius growth from the first minimum. Time is measured from donor cutoff in dimensionless model units. These are numerical checks of the proposed material laws.

| Direction | Readout | Turn time | Minimum radius | $\log[a(18000)/a_{\min}]$ | $H(18000)$ |
|---|---|---:|---:|---:|---:|
| Center | Standard | 3.178766 | 4.602778 | 523.00230 | 0.000684004 |
| Center | Volume | 3.178861 | 4.602774 | 523.00231 | 0.000684004 |
| Center | Guarded | 3.184795 | 4.602524 | — | — |
| Offset | Standard | 3.178643 | 4.602781 | 523.00333 | 0.000684005 |
| Offset | Volume | 3.178738 | 4.602777 | 523.00334 | 0.000684005 |
| Offset | Guarded | 3.184671 | 4.602527 | — | — |
| Orthogonal | Standard | 3.170435 | 4.603038 | 523.02993 | 0.000684034 |
| Orthogonal | Volume | 3.170528 | 4.603034 | 523.02994 | 0.000684034 |
| Orthogonal | Guarded | 3.176441 | 4.602785 | — | — |
| Cubic | Standard | 3.178693 | 4.602783 | — | — |
| Cubic | Volume | 3.178788 | 4.602778 | — | — |
| Cubic | Guarded | 3.184722 | 4.602529 | — | — |
| Antipode | Standard | 3.178766 | 4.602778 | — | — |
| Antipode | Volume | 3.178861 | 4.602774 | — | — |
| Antipode | Guarded | 3.184795 | 4.602524 | — | — |

The eight additional directions are $i\pi/8$ for $i=0,\ldots,7$. The orthogonal and antipodal directions shift the center by $\pi/2$ and $\pi$. The cubic direction cancels the incident signal's linear term at first light. Dashes indicate runs stopped at the first turn.

In the [earlier timed rotation](../coherent/LONG.md), the center and offset turned at 3.128869 and 3.128303 and accumulated 523.01628 and 523.01802 e-folds. The standard autonomous runs turn about 0.050 model time units later and accumulate about 0.014 and 0.015 fewer e-folds. The capture law, continuous loss and release mechanism all changed. This comparison does not isolate any one cause. Switching between the standard and volume readouts at fixed input changes the measured growth by less than 0.00002 e-folds in these three pairs.

Across the thirteen paired angles, the guarded readout shares the volume trigger time. Its first turn comes 0.00591 to 0.00594 model time units later, at a radius smaller by 0.000249 to 0.000250. The guarded integrations stop at that turn.

## Reproduction

Run `python independent.py` in this directory. The [script](independent.py) uses Radau, donor velocity and a bulk-mass integral during illumination. With $c=a/4.7$, it evolves $\log c,H,\phi,c^3u,c^2x,c^4D,c^4\rho$. Thus $c^4 D$ is exactly the volume readout $D/M^2$ for $M=c^{-2}$. With $q$ equal to $\phi/0.00004$ clipped to $[0,1]$, the guarded law uses the volume marker, delays the main transfer until $q=0.04$, and keeps the starter on its original $q$ scale. All three readouts stay below threshold during reception. They use the same numerical launch. The script also integrates the energy identity
$$
\frac{d}{dt}(c^4e)=c^4[j^2+H(4V-u^2)]
$$
and checks it against the component sum. Near the high-order initial zero of the cubic launch, the numerical $c^4D$ can be slightly negative, below $10^{-60}$ in magnitude in the sampled runs. No clipping is applied to this energy variable.

The script compares 18 numbers per case against [AUTONOMOUS.json](AUTONOMOUS.json) from the [DOP853 solver](autonomous.py). Across 39 comparisons, the maximum absolute differences were $6.81\times10^{-13}$ in the accessible fraction, $2.76\times10^{-10}$ in turn time and $7.43\times10^{-12}$ in minimum radius. The two Radau resolutions agreed in turn time to within $2.75\times10^{-9}$.

After the turn, $b=j=0$ and $\gamma=8$ on the continued trajectories. The leakage cancels in $R=x^2/2+D+\rho$, giving $\dot R=8u^2-4HR$. The integration evolves $\log(a/a_{\min})$ and $H$ directly. All accepted samples from the turn have $\dot H+H^2>0$. A separate integration starting at $t=20$ uses the positive square root of the junction constraint after expansion has begun.

Two Radau resolutions differed by less than $1.2\times10^{-6}$ e-folds and $3.3\times10^{-10}$ in final $H$. The separate positive-branch check agreed within $1.3\times10^{-7}$ e-folds and $3.5\times10^{-11}$ in final $H$. The maximum sampled absolute junction residual after the turn in the fine runs was below $6\times10^{-14}$.

The finite samples give no interval enclosure or observational calibration. At high expansion the curvature terms become negligible at floating-point precision and eventually underflow. The long integrations end at $t=18000$ from cutoff, roughly 3.18 units short of that duration from the turn. The [argument for later recollapse](RETURN.md) uses analytic bounds beyond this numerical horizon.
