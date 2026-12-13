# When a passive bath can give energy back

The [conformal-time calculation](radau.py) resolves two different questions. Did the scalar pass the potential crest? Did the contracting wall turn before reaching $a=\sqrt{2\mu}$? The scalar passed the crest **in all 33 cases**. The wall turned in 25. At $\Lambda=0.055$ even the three launch states gave different outcomes.

## Endpoints and returns

Each cell gives the first endpoint and elapsed wall proper time from cutoff. **T** means a turn with $H=0$ and $\dot H>0$. **C** means arrival at $a=\sqrt{2\mu}$ with $H<0$. Integration stops there. The rates are in units of inverse conformal time.

| $\Lambda$ | Center | Offset | Orthogonal |
|---:|---:|---:|---:|
| 0.01 | C 6.224845 | C 6.228792 | C 6.339100 |
| 0.05 | C 12.631009 | C 12.680930 | C 14.541481 |
| 0.055 | C 16.232081 | C 16.432645 | T 12.285455 |
| 0.06 | T 10.213840 | T 9.809630 | T 7.133838 |
| 0.1 | T 5.208993 | T 5.203294 | T 5.068516 |
| 1 | T 3.381957 | T 3.381452 | T 3.363774 |
| 10 | T 3.213693 | T 3.213569 | T 3.205340 |
| 100 | T 3.196343 | T 3.196249 | T 3.188742 |
| 1,000 | T 3.185793 | T 3.185676 | T 3.177623 |
| 10,000 | T 3.183109 | T 3.182987 | T 3.174808 |
| 1,000,000 | T 3.182991 | T 3.182869 | T 3.174682 |

We added 0.055 after exploratory runs. The sample gives no universal or sharp transition rate. The [individual records](RADAU.json) distinguish a downward recrossing of the crest from a scalar reversal anywhere. At rates 0.05, 0.055, 0.06 and 0.1, each trajectory re-entered the transfer region and crossed the crest upward a second time. At 1 and 10 there were reversals with energy return but no crest recrossing.

For example, the center case at 0.1 crossed the crest downward at 4.660761, then upward at 4.696214. By the turn at $a=4.557171$, the cumulative positive work on the bath was 0.0006428744. It returned 0.0004364746 to the scalar, leaving 0.0002063997 in comoving units. A passive reservoir can have intervals of negative input power. The result concerns the net force on the scalar, with no need to resolve individual microscopic modes.

## Independent evolution

The only external numerical input is the three guarded [states at cutoff](../../checkpoint_2026_12_12/autonomous/AUTONOMOUS.json). This calculation does not retest the incident pulse. We implement the [guarded transfer](../../checkpoint_2026_12_12/autonomous/MODEL.md) with gap 0.04, area 0.161 and zero bath exchange. The scalar starts at rest at zero, so the [new bath](ACTION.md) starts unexcited. No term proportional to $\gamma u^2$ heats the unmatched radiation.

Use $c=a/4.7$, $d\eta=dt/c$, primes for $d/d\eta$, $K=c^2H$, $P=c^3u$, $X=c^2x$, $d=c^4D$, $r=c^4\rho$, $h=c^2b$ and $g=\sqrt{\gamma}$. Here $r$ and $\mu$ are constant. The evolution uses
$$
\begin{aligned}
t'&=c, & c'&=K, & \phi'&=P/c^2,\\
P'&=hX-c^4 V_\phi-gZ, & X'&=-0.01cX-h\phi', & d'&=0.01cX^2,\\
Z'&=\Lambda(g\phi'-Z), & J'&=Z^2, & B'&=gZ\phi'.
\end{aligned}
$$

We use $E_b=J+Z^2/(2\Lambda)$ in the energy and radiation pressure, and integrate $B$ separately to test the work identity $B=E_b$. Thus
$$
R=c^{-4}(X^2/2+d+r+E_b),\qquad e=V+u^2/2+R.
$$
Eliminating $\mu$ from the evolution via the junction constraint gives
$$
K'=c^3\left[2e(2+e)-(1+e)(3u^2+4R)\right]-c/4.7^2.
$$
The independent checks at accepted steps are the junction residual $H^2+a^{-2}-\mu a^{-4}-e(2+e)$, $c^4 e-T$ for $T'=c^5 H(4V-u^2)$ with $T(0)=c(0)^4e(0)$, and $E_b-B$. Maximum absolute residuals in the saved fine runs were below $3.6\times10^{-12}$, $1.3\times10^{-12}$ and $2.2\times10^{-14}$ respectively.

The closed gate has $X(t)=X(0)\exp(-0.01t)$, so we split at the exact proper time when $d$ reaches threshold. Integration then locates the transfer exit, crest and far shoulder with a stop for premature scalar stall. After the shoulder the full equations still allow transfer on re-entry. To get `returned`, we sum all decreases of $B$ between endpoints and detected extrema at $P=0$ or $Z=0$. Work was nondecreasing before the first shoulder. The fields `total_gain`, `bath` and `dissipated` give cumulative positive work, net work $B$ and $J$ respectively. The latter is the monotone part of the Drude identity.

## A sufficient bound against reversal

There is a conditional result between samples. Suppose the scalar rises monotonically from zero to the crest $w=0.0012$ before either endpoint, with $0.0068\le P\le 0.18$ at the crest. Assume $0.92\le c\le 1$ up to the endpoint, as follows during contraction here from $\mu>9.391$ and the [previous bounds](../../checkpoint_2026_12_12/coherent/ANGLES.md). For $\Lambda\ge 38$ the scalar cannot reverse after the crest in this interval.

Let $q=\phi_*-\phi$, with $\phi_*=w+\Delta/2+\sqrt{2V_b/m^2}$, $\Delta=0.00003$, $V_b=0.01272$ and $m^2=0.0025$. For $w\le\phi<\phi_*$, $h=0$ and $0\le f=-V_\phi\le0.00251q$. Indeed on the shoulder $q>3.17$ and $f\le m^2\sqrt{2V_b/m^2}\le m^2(q+\Delta/2)$. Beyond it $f=m^2 q$.

Set $\beta=\Lambda/(2\sqrt8)$ and $\epsilon=0.06$. The following inequalities hold initially at the crest and are preserved
$$
0<P\le 0.1q,\qquad 0\le Z\le\beta P,\qquad Z\ge P-\epsilon q .
$$
At the crest $Z\le\Lambda w$ by the convolution with $g=1$ and $\phi'\ge0$ before arrival. Also $2\sqrt8 w<0.0068$ and $0.18<\epsilon q$. For the boundary checks, $q'=-P/c^2$, $P'=c^4 f-gZ$ and $1\le g\le\sqrt8$.

* At $Z=0$, $Z'>0$. At $Z=\beta P$,
  $(\beta P-Z)'\ge \Lambda P(\Lambda-32/0.92^2)/(4\sqrt8)>0$.
* At $Z=P-\epsilon q$,
  $(Z-P+\epsilon q)'=[\Lambda(g/c^2-1)+g-\epsilon/c^2]P+\epsilon(\Lambda-g)q-c^4f>0$.
* At $P/q=0.1$,
  $(P/q)'\le0.00251-(0.1-\epsilon)+0.1^2/0.92^2<0$.

Finally $P'\ge-\sqrt8\beta P$ and $q'\ge-0.1q/0.92^2$ exclude reaching zero in finite time. Thus $B'\ge0$ after the crest under these hypotheses. This argument neither guarantees arrival at the crest nor decides the wall turn.

## Replay

Run `../../.venv/bin/python -B radau.py` from this directory. Only `--write` regenerates the saved rows. The script checks the numerical inequalities of the bound with rationals and runs SciPy Radau at relative tolerances $4\times10^{-9}$ and $2\times10^{-10}$ with componentwise absolute tolerances and a halved maximum step. The two passes agreed on the endpoints and event counts. The largest absolute changes in endpoint time, radius, net work and cumulative returned energy were below $5.2\times10^{-6}$, $1.1\times10^{-9}$, $8.7\times10^{-10}$ and $2.3\times10^{-10}$ respectively. Event finding uses sign changes within resolved steps. These checks estimate numerical sensitivity and supply no rigorous exclusion of unresolved events.
