# A time limit on keeping the scalar at rest

How much delay can any release mechanism afford? For the [radiation launch](../../checkpoint_2026_12_12/coherent/ANGLES.md) and post-cutoff equations specified below, keeping the scalar at rest for **0.095 model time units** rules out a first turn on the initial ascent branch. A turn by 3.2 requires rest for **less than 0.011**. A response time in a material equation need not equal the actual duration of rest.

This adapts the [HDblast pressure comparison](https://github.com/maldonado-research/HDblast/blob/fe42cb27dc696b9aee982cb3bd25ce8af0e96b0d/research/HDBLAST_AFTER_CREST_20261213/pressure.md). We use the shell equations here, including the kinetic cost of moving through the rising potential. The two projects use different incoming signals, flux assumptions and clocks.

## Necessary conditions

Set time zero at cutoff. Let $T$ be the first zero of $H$ after contraction and $d$ any time through which $\phi=u=0$ continuously from cutoff. The limits on $d$ below are strict. Even for $d=0$, a shell turn for the nonnegative initial ascent requires $T>2.977$. Allowing either sign gives $T>2.930$.

| Turn by time $T$ | Rest must end before, initial ascent | Rest must end before, either sign |
|---:|---:|---:|
| 3 | 0.00116 | 0.00365 |
| 3.185 | 0.01030 | 0.01278 |
| 3.2 | 0.01100 | 0.01349 |
| 3.6 | 0.02804 | 0.03053 |
| 4.604 | 0.05800 | 0.06048 |
| Any finite time | 0.09500 | 0.09749 |

Assume regular evolution with the [homogeneous equations](../../checkpoint_2026_12_12/autonomous/MODEL.md), no external flux after cutoff, a canonical scalar and nonnegative total nonscalar excitation $R$ with pressure $R/3$. Any added material degrees of freedom must be included in that stress and energy balance. Require $0\le V\le p=0.01272$ through the proposed first turn. Use the original cubic $V=p s^2(3-2s)$ for $s=\phi/w\le1$, $w=0.0012$. The initial ascent column assumes $\phi\ge0$ until it first reaches $0.90w$ or time $d+0.240$, whichever comes first. It permits motion back and forth in that interval. The second column drops this sign assumption. The proof gives upper limits on waiting, with no assertion that shorter delays succeed.

## Gravity weights early losses more strongly

Let $X=(a/a_0)^2$, $a_0$ the cutoff radius, $A_0=a_0^{-2}\ge A=4.7^{-2}$ and $Y=XH$. By the radiation launch, $a_0^4 e_0>6.344$ and $1+e_0+H_0<0.99960$. Thus $e_0>E=0.01300084$ and $H_0<-b=-0.01340084$. During contraction $\dot e=-H(3u^2+4R)\ge0$. With $u=\dot\phi$, put

$$
C=4p+2p^2-2(E-p)^2,\quad k=\sqrt{2C},\quad g=C-A .
$$

Substitution of the junction constraint and $\dot H$ gives the exact identities

$$
\dot X=2Y,\qquad \dot Y=CX-A_0-XL,\qquad
L=(1+E)[4(p-V)+u^2]+(e-E)[2(e+E-2V)+u^2].
$$

Both terms of $L$ are nonnegative. The quantity $B=CX-A_0+kY$ obeys $\dot B=kB-kXL$. At a first zero, $\dot H(T)\ge0$ and hence $B(T)\ge0$. Integrating backward gives $B\ge0$ throughout the approach. Thus $\dot X\ge-2g/k$ since $X\le1$.

Solving the forced linear equation for $Y(T)=0$ gives

$$
\int_0^T X(t)\frac{\cosh(k(T-t))}{\cosh(kT)}L(t)\,dt
=H_0+\frac{C-A_0}{k}\tanh(kT)
<\frac{g}{k}\tanh(kT)-b .
$$

The kernel multiplying $L$ is at least $X(t)e^{-kt}\ge1-mt$ with $m=0.3571>k+2g/k$. This follows by differentiating $X e^{-kt}$ and using $\dot X\ge-2g/k$, $0<X\le1$. Also $\dot H=C-A_0/X-L-2H^2\le g$ and $H$ decreases while the scalar is held at zero. A turn during that hold is impossible and $T-d>b/g>0.240$.

## A moving field must also spend time or kinetic energy

For each row below, $\int_d^{d+h}L\,dt>J$. Write $\epsilon=1$ in the initial ascent case and $\epsilon=-1$ for either sign. Until $|\phi|=rw$ the upper bound on $V/p$ is $r^2(3-2\epsilon r)$. For the second column the negative side of the cubic allows faster access to high potential at the same distance.

| Case | Window $h$ | Distance $r$ | Cumulative lower bound $J$ |
|---|---:|---:|---:|
| Initial ascent | 0.010 | 0.50 | 0.00024595 |
| Initial ascent | 0.096 | 0.84 | 0.00033883 |
| Initial ascent | 0.240 | 0.90 | 0.00034590 |
| Either sign | 0.039 | 0.475 | 0.00021630 |

If the field never reaches the stated distance in the window, the integral is at least $4(1+E)ph[1-r^2(3-2\epsilon r)]$. Otherwise $L\ge4(1+E)|u|\sqrt{p-V}$ by the arithmetic and geometric mean inequality. Integrating up to first passage gives a lower bound

$$
4(1+E)w\sqrt p\int_0^r(1-\epsilon s)\sqrt{1+2\epsilon s}\,ds .
$$

The integral equals $\epsilon[z^{3/2}(5-z)/10-2/5]$ for $z=1+2\epsilon r$. Both lower bounds exceed the tabulated $J$.

## Combining the limits

During rest $L\ge4(1+E)p$. Use the rows for the selected case in order and set $J_0=0$. For the tested values of $d$ all window weights $1-m(d+h_i)$ are positive. A necessary condition for a turn is

$$
4(1+E)p(d-md^2/2)+\sum_i (J_i-J_{i-1})[1-m(d+h_i)]
<\frac gk \tanh(kT)-b .
$$

The sum follows by summation by parts. First weight each disjoint window increment by the weight at its right endpoint. Then each actual cumulative integral has a nonnegative coefficient because the weights decrease. Replacing those cumulative values with their lower bounds avoids counting the same motion twice.

The [exact checker](check_pressure.py) verifies the algebra, travel estimates and excluded pairs using rational arithmetic. If the left side is $D$, write $z=k(D+b)/g$. Values $z\ge1$ exclude every finite turn. Otherwise $T>\operatorname{atanh}(z)/k$ and the first 80 positive series terms suffice for the stated deadlines. To exclude a longer hold, apply the test to its initial segment ending at the tabulated limit. These are conservative restrictions on the stated model. They do not determine a critical response coefficient.
