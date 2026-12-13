# Checking one mode with canonical position and momentum

A single undamped oscillator can give a first shell turn even while returning much of the work it received. In the six turning examples below, the return accounts for 51% to 78% of gross comoving work into the mode. A first turn alone gives no evidence of thermalization or sustained expansion. The [local sound test](FIELD.md) is a separate requirement for interpreting the oscillator as an independent conformal field.

## First events and returned work

Use the two named [guarded cutoff states](../../checkpoint_2026_12_12/autonomous/AUTONOMOUS.json), with capture cap 220, zero delay and no bath exchange. The mode starts at $q=p=0$ with $\Omega=1/4.7$. Each row gives the same event type for both launches. Times are proper time after cutoff. The limit is $a=\sqrt{2\mu}$ reached in contraction. A turn has $H=0$ with $\dot H>0$.

| $\lambda^2$ | First event | Center time | Orthogonal time | Center return | Orthogonal return |
|---:|---|---:|---:|---:|---:|
| 0 | Limit | 5.537577 | 5.621322 | No transfer | No transfer |
| 0.050 | Limit | 12.863729 | 13.900658 | 39.43% | 44.67% |
| 0.055 | Turn | 7.355229 | 6.941008 | 57.59% | 51.29% |
| 0.060 | Turn | 6.585045 | 6.341756 | 53.06% | 52.68% |
| 0.100 | Turn | 5.276448 | 5.065471 | 74.86% | 77.82% |

With primes denoting conformal derivatives, $E_b'=\lambda gY\phi'$. The calculation integrates $J_-=\int\max(0,-E_b')\,d\eta$ as a separate state. The reported fraction is $J_-/(E_b+J_-)$ at the event, using $E_b(0)=0$. Repeated exchanges count each time. These percentages measure the direction of energy exchange in comoving units. They do not establish a universal threshold for turning.

At weight 0.1, the center trajectory crosses the crest downward at 4.343679, passes below $W$ at 4.360223 and crosses the crest upward at 4.377362. The orthogonal times are 4.380009, 4.396832 and 4.414254. Their respective field minima are approximately $9.4044\times10^{-6}$ and $9.3525\times10^{-6}$, both inside the main transfer interval $0.04W<\phi<W$. Permanently disabling transfer after the first exit would change the model.

## Independent formulation

[The Radau solver](direct.py) uses only the saved initial states and parameters from the prior launch. It reimplements the potential, [guarded profile](../../checkpoint_2026_12_12/autonomous/MODEL.md), and [oscillator dynamics](ACTION.md). It uses $d\eta=dt/c$, $N=\log c$, $c=a/4.7$, $U=c^3u$, $X=c^2x$, $d=c^4D$ and constant $r=c^4\rho$. Let $I$ be the integral of $c^2 b$ in field position at fixed $d$, with $I(0,d)=0$. Evolve $A=X+I$ and recover $X=A-I$ even upon reentry. With $L=0.01$ the leakage rate, the material and scalar equations are
$$
d'=cLX^2,\qquad A'=I_d d'-cLX,\qquad
\phi'=U/c^2,\qquad U'=I_\phi X-c^4 V_\phi-\lambda gY.
$$

The mode uses $q'=p$, $p'=\Omega Y$ and algebraic $Y=\lambda G-\Omega q$. Set $G=\phi$ up to $h=0.0012$. On the shoulder of width $w=0.00003$, use
$$
G=h+\frac{2w}{21}\left[\left(1+7\frac{\phi-h}{w}\right)^{3/2}-1\right].
$$
Continue linearly with slope $\sqrt{8}$. The radiation density is $R=c^{-4}(X^2/2+d+r+E_b)$ with $E_b=(Y^2+p^2)/2$. No separate scalar friction or heating remains. Evolve $N'=cH$ and the post-cutoff shell equation $H'=c[a^{-2}-2\mu a^{-4}-(1+e)(3u^2+4R)]$.

## Numerical checks

Run **.venv/bin/python -B checkpoint_2026_12_13/bath/direct.py** from the repository root. This compares two Radau resolutions, [saved Radau results](DIRECT.json) and the matching [proper-time LSODA results](SINGLE.json) through the first event. It does not rerun the donor or validate any later continuation.

The peak discrepancies between the fine solvers were below $7\times10^{-8}$ in first-event time, $9\times10^{-10}$ in radius and $1.2\times10^{-11}$ in comoving oscillator energy. At the fine Radau mesh points in this run, the largest absolute junction residual was below $9\times10^{-13}$. The oscillator energy differed from integrated net work by less than $5.4\times10^{-15}$. The corresponding residual for the integrated identity $(c^4 e)'=c^5 H(4V-u^2)$ was below $4.5\times10^{-13}$. These are numerical checks on the selected trajectories, without rigorous error enclosures.
