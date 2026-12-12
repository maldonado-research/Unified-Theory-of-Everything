# Expansion must end under the isolated staged law

Continue the [first turn](TURN.md) with exactly the same closed shell, constant bulk mass, no new signal, no further rotation and the staged damping left on. The [long expansion](EXPANSION.md) then reaches a **strict maximum radius in finite wall time**. From that maximum the shell contracts with $\dot H<0$ down to $a=\sqrt{2\mu}$ in finite additional time. We stop there. The conclusion depends on continuing this particular material and geometry, including dissipation into radiation and a quadratic minimum of zero potential.

Let $s=t-t_b$ start at the first turn, $a_b=a(0)$ and $s_m$ denote the time of the first subsequent zero of $H$. Conservative upper bounds are

$$
s_m<\exp(1113),\qquad \log\frac{a(s_m)}{a_b}<1112 .
$$

These are existence bounds in model units. They do not estimate the actual lifetime.

## A decaying scalar limits the growth of the radius

Write $D=\phi_*-\phi$, $m^2=0.0025$, $r=u/D$, $R=\rho+x^2/2$, $W=3u^2+4R$ and $z=a^{-2}$. While on the far quadratic branch,

$$
V=m^2D^2/2,\quad e=V+u^2/2+R,\quad
\dot D=-u,\quad \dot u=m^2D-(8+3H)u,\quad
\dot R=8u^2-4HR .
$$

The shell equations are

$$
\dot e=-HW,\quad H^2=e(2+e)+\mu z^2-z,\quad
\dot H=z-2\mu z^2-(1+e)W .
$$

The first turn has $4.56<a_b\le4.7$, $9.391<\mu<9.402$, $e<0.016$, $3<D<3.2$ and $0<u<0.028$ by the bounds in [TURN.md](TURN.md). On expansion $e$ decreases, $a^2>2\mu$ and $H<0.18$ by the constraint. The ratio satisfies

$$
\dot r=m^2-(8+3H)r+r^2 .
$$

The vector field points inward at $0$ and $0.01$. Thus $0<r<0.01$, and $D=D(0)\exp(-\int_0^s r\,dt)$ stays positive and decreases. This also keeps the field on the quadratic branch. The bounds ensure regular continuation for any finite interval of expansion. Comparing $\dot r$ with $m^2-8.54r$ from below and $m^2-7.99r$ from above gives, for $s\ge1$,

$$
0.00029=\lambda <r<0.0004,\qquad
V\le 0.01272\,\exp[-2\lambda(s-1)] .
$$

The first unit of expansion follows from [EXPANSION.md](EXPANSION.md).

Use $y=a^2$. Combining the constraint and the evolution of $H$ eliminates $\mu$ from

$$
\frac{\ddot y}{2}=y(\dot H+2H^2)
=-1+y\left[(1+e)(4V-u^2)-2e^2\right].
$$

The constant $-1$ comes from positive spatial curvature. For $s\ge1$ let $k=0.322\exp[-\lambda(s-1)]$ and $F=\dot y+ky$. Since $8(1.016)(0.01272)<0.322^2$,

$$
\ddot y\le k^2y-2,\qquad \dot F\le kF-2 .
$$

Now $y(1)\le4.7^2\exp(0.36)<35$ and $F(1)<24$. Put $B=0.322/\lambda$. The integrating factor, together with $0\le\int_v^s k\,dt\le B$ for $1\le v\le s$, gives

$$
0<F(s)\le F(1)\exp\left(\int_1^s k\,dt\right)
-2\int_1^s\exp\left(\int_v^s k\,dt\right)dv
<24e^B-2(s-1).
$$

Perpetual expansion would violate this inequality. At the first subsequent zero, $F=ky>0$ still holds. Hence $s_m<1+12e^B$. Integrating $\dot y\le F$ up to the maximum of the resulting parabola gives $y(s_m)<35+144e^{2B}$. These imply both displayed upper bounds. The same argument covers a hypothetical finite limiting radius.

## The zero crosses downward

Approach from $H>0$ implies $\dot H(s_m)\le0$. At $H=0$ both $\dot z$ and $\dot e$ vanish, and

$$
\dot W=2u(3m^2D-8u)-H(18u^2+16R),\qquad
\ddot H(s_m)=-(1+e)\,2u(3m^2D-8u)<0 .
$$

Here $r<0.0004$ and $u>0$. If $\dot H(s_m)=0$, Taylor expansion would give $H<0$ just before arrival, a contradiction. Thus $\dot H(s_m)<0$.

## No second turn before the stated radius

During contraction while $-0.5\le H\le0$, the same ratio equation keeps $0<r<0.0005$. Its derivative is negative at the upper boundary even at $H=-0.5$. Consequently $\dot W\ge-4HW$. As $z$ grows at rate $\dot z=-2Hz$ and $e$ increases, $(1+e)W/z$ increases. In particular

$$
\frac{\dot H}{z}=1-2\mu z-\frac{(1+e)W}{z}
$$

stays at or below its strictly negative value at the maximum. Since $z\ge z(s_m)>0$, the shell reaches $a=\sqrt{2\mu}$ or $H=-0.5$ within finite time.

If $H=-0.5$ comes first, $e(2+e)\ge0.25$ implies $e>0.11$. At that instant $V\le0.01272$, $u<0.0005(3.2)$, hence $R>0.09>z$. On further contraction $R/z$ increases since $\dot R\ge-4HR$ even if the field leaves the quadratic branch. So $\dot H\le z-4R<-3z$ and $H$ remains below $-0.5$ until the radius reaches $\sqrt{2\mu}$ in finite time.

There is no finite-time obstruction within these contraction bounds. Throughout the staged law the potential and radiation are nonnegative, $W\le6e$ and $e\le e(s_m)[a(s_m)/a]^6$. The constraint then bounds $H$ on the stated radius range, and the regular matter equations admit continuation there. This argument does not assume validity through a horizon, a singularity or any subsequent change in the bulk model.

[check_late.py](check_late.py) verifies the differential identities symbolically and the constants with rational arithmetic.
