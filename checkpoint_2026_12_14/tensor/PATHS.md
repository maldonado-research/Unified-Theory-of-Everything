# How long can the two shells communicate?

**In the stated pressureless continuation, signals sent from the wall at or after 0.79 units of wall time, up to its first turn, cannot overtake the donor outside its horizon.** The first turn itself requires more than 1.97 units. An earlier signal can reach the donor and a reply can return. A round trip through the center is excluded. These statements concern causal access. A signal in an allowed interval can still have zero amplitude.

## Match the clocks

Adopt the two-region completion in [DUST.md](DUST.md) and the [tensor junction law](JUNCTION.md). After last emission, take the donor rest energy $m$ constant and its surface pressure zero. Write $s$ for its proper time, $R$ for its radius, $F_i=1+r^2$, $F_o=1+r^2-\mu/r^2$. The inner and outer static times are $T_i$ and $T$. Let
$$
\beta_{i,o}=\frac{\mu}{4m}\pm\frac{m}{R^2},\qquad
k=-\frac{dR}{ds}=\sqrt{\beta_i^2-F_i(R)}=\sqrt{\beta_o^2-F_o(R)},\qquad
\frac{dT_{i,o}}{ds}=\frac{\beta_{i,o}}{F_{i,o}(R)} .
$$
Here $T_o=T$. The collapsing root agrees with the [launch](../../checkpoint_2026_12_12/coherent/ANGLES.md). Put $p=r_h$ at the positive zero of $F_o$ and $q=\sqrt{1+p^2}$. The exterior tortoise coordinate normalized at infinity is
$$
x(r)=-\frac{p\,\operatorname{atanh}(p/r)+q\arctan(q/r)}{p^2+q^2},\qquad
\frac{dx}{dr}=\frac{1}{F_o}.
$$
Inside use $\chi(r)=\arctan r$ with zero at the center.

Set $T=t=0$ when the last direct ray reaches the wall, with $t$ wall proper time. If $R_e$ is the donor radius at last emission, that event has **negative** $T_e=x(R_e)-x(a(0))$ by the outgoing null law. Evolve the donor from $T_e$ to zero before synchronizing $T_i=0$ at the donor on this initial slice. The speed $w=dx(R)/dT=-k/\beta_o$ and the wall speed $v=dx(a)/dT=H/(1+e)$ are generally distinct.

## Uniform exclusion for all launch angles

Use the [pulse bounds](../../checkpoint_2026_12_12/coherent/ANGLES.md), with $9.391<\mu<9.402$, $4.6931<R_e<4.6966$, $m_0\le m<m_0(1+10^{-6})$ and $m_0=0.9781151496823585/2$. These imply $r_h>1.61$, $\beta_i>c=4.82$, $4.59<\beta_o<5$ and $k>\sqrt{c^2-1-R^2}>0.4$ for $r_h<R\le R_e$. Thus $w<-0.08$ throughout. On the wall the [finite-reservoir proof](../../checkpoint_2026_12_13/bath/TURN.md) gives $-0.017<H\le0$, $e<0.016$, $4.542<a\le4.7$ through the first minimum. In particular the shells separate in $x$. The conditional bounds below apply to that family, including the exact exponential at rate 100.

**Exterior advanced time.** Along the donor, the incoming null coordinate $V=T+x(R)$ satisfies
$$
\frac{dV}{ds}=\frac{\beta_o-k}{F_o}=\frac{1}{\beta_o+k}.
$$
Although $T$ diverges as the donor approaches the horizon, the remaining increase from emission is bounded by
$$
V_h-V_e=\int_{r_h}^{R_e}\frac{dr}{k(\beta_o+k)}
\le\int_{1.61}^{4.6966}\frac{dr}{K(r)(4.59+K(r))}<0.1625,\qquad
K(r)=\sqrt{c^2-1-r^2}.
$$
The [checker](paths.py) takes 256 right-end rectangles on the increasing upper integrand, rounding $K$ downward. At emission $V_e=2x(R_e)-x(a(0))<x(a(0))$. On the wall
$$
\frac{d}{dt}\big[T+x(a)\big]=\frac{a(1+e+H)}{F_o(a)}
=\frac{1}{a(1+e-H)}\ge\frac1{4.7(1.033)}.
$$
Thus a signal sent at $t\ge0.79$ through the first turn starts beyond $V_h$. Causality forbids a decrease in $V$. Even at earlier times an overtake need not allow a reply by the turn. For comparison, $\dot H\le a^{-2}-2\mu/a^4\le 4.7^{-2}-2(9.391)4.7^{-4}$ since $a^2<4\mu$. The initial $H<-0.01340$ implies a first minimum later than 1.97. The communication bound says nothing about free waves already in the exterior or their scattering in the intervening geometry.

**Interior light travel.** From last emission to the horizon,
$$
\Delta T_i=\int_{r_h}^{R_e}\frac{\beta_i}{(1+r^2)\sqrt{\beta_i^2-1-r^2}}\,dr
\le\left[\arctan\frac{c r}{\sqrt{c^2-1-r^2}}\right]_{1.61}^{4.6966}<0.501 .
$$
The integrand decreases in $\beta_i$ and the square bracket differentiates to its value at $c$. In the interior $|d\chi/dT_i|\le1$. An initial source at $r\le0.56$ cannot reach the donor outside the horizon because $\arctan(1.61)-\arctan(0.56)>0.501$. Even allowing emission as the earliest entry, a two-way path entering the donor region from the exterior and returning outside the horizon has minimum radius **greater than 1.36**. Indeed, $\chi(R)+T_i$ increases on the donor and $\chi(R)-T_i$ decreases. At any interior point on such a path the sum of the two null coordinates gives
$$
2\chi \ \ge\ \arctan(R_e)+\arctan(r_h)-\Delta T_i
>2\arctan(1.36).
$$
These comparisons use the tangent difference formula and alternating Taylor bounds on $\sin(0.501)$ and $\cos(0.501)$ in the checker. They assume vacuum continuation to the horizon and future-directed propagation at most at light speed. Changing the donor law or injecting waves from another boundary requires a new test.

## Numerical domain of dependence by the first minimum

The [calculation](paths.py) replays the donor through last emission and imports the [guarded wall states](../../checkpoint_2026_12_12/autonomous/AUTONOMOUS.json). It evolves the [exponential reservoir](../../checkpoint_2026_12_13/bath/ACTION.md) at conformal rate 100. It compares the turn against [BATH.json](../../checkpoint_2026_12_13/bath/BATH.json). This numerical section concerns the exponential model. The previous inequalities also apply to the specified finite spectra.

Let $X(T)=x(R(T))$, $A(T)=x(a(T))$ and $T_b$ be the first minimum. Solve four strictly monotone radial null equations,
$$
T_1+X(T_1)=A(0),\quad T_2-A(T_2)=T_1-X(T_1),
$$
$$
T_3-X(T_3)=T_b-A(T_b),\quad T_4+A(T_4)=T_3+X(T_3).
$$
The pair $T_1,T_2$ describes first causal contact with the donor and earliest possible reply to a launch at cutoff. The pair $T_3,T_4$ gives the last donor event and the last wall launch allowing such a return by the turn. No reflection coefficient is assumed. For the center input the [saved results](PATHS.json) are

| Event | Exterior time $T$ | Clock on the relevant side |
|---|---:|---:|
| First contact $T_1$ | 0.000238053 | $T_i=0.000235816$ |
| First possible reply $T_2$ | 0.000469848 | $t=0.002236360$ |
| Last qualifying wall launch $T_4$ | 0.139649988 | $t=0.661926447$ |
| Last qualifying donor contact $T_3$ | 0.411677337 | $T_i=0.368317304$ |
| Wall minimum $T_b$ | 0.681004487 | $t=3.196343325$ |

Put $L=\chi(R(T_3))-T_i(T_3)$ and $P=\chi(R(T_1))+T_i(T_1)$. An initial interior perturbation affecting the wall by the turn must start at radius at least $\tan L\approx0.952476$. A path from the wall through the interior and back by that time must stay at radius at least $\tan((L+P)/2)\approx1.789036$ inside the donor. This follows by adding the two interior causal inequalities as above. The wall radius falls from 4.699510 to 4.602156. At the turn the donor radius is 1.693137, still outside $r_h\approx1.614249$.

Across all 13 sampled launches the earliest possible replies have $0.00221<t<0.00288$ and the last qualifying launches have $0.6612<t<0.6620$. These numbers depend on the direction of the incoming pulse in mode space. The samples include symmetry-related inputs and provide no uniform enclosure.

The solver uses DOP853 in exterior time with transfer events split, followed by cubic Hermite interpolation using the geometric derivatives. The independent donor clock quadratures use radius as variable. Two resolutions compare the event rows and both interpolants at 2,049 common times. The fine sampled maximum of $|a_T/F_o(a)-v|$ is below $3\times10^{-11}$ and of $|R_T/F_o(R)-w|$ below $5\times10^{-10}$. These diagnostics check numerical consistency, without rigorous error bars. To rerun in this directory use the repository's pinned Python environment with `python -B paths.py`.
