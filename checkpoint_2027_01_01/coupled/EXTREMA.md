# What survives when the leading contrast vanishes?

**Two launch radii must exist.** Consider any regular pair on the [finite sphere](../../checkpoint_2026_12_30/phase/SPHERE.md) with identical static stress, a continuous bounded geometric profile satisfying the [two sum rules](../front/SUM_RULES.md), and the [feedback expansion](FEEDBACK.md). If the geometric profile is nonzero somewhere, at two distinct interior launch radii its value vanishes while the first feedback slopes are nonzero and of opposite signs. The feedback slope itself must reverse sign at least twice over a complete scan.

These are statements about the same pair with the launch location varied. Feedback here compares the coupled linear calculation with a computational control that allows only one passage through the particles. A physical receiver sees the total signal. At a leading zero, a higher term from the first passage can contribute at the same order as feedback.

## Two scans

Write $y=r^2$, $x=X(y)=N^2$, and let $b$ be squared surface radius. Use the pressure $P=P_t=P_r$ common to both clouds. With optical radius $z$ and a fixed vacuum observer at $z_o$, put

$$
\begin{aligned}
 W&=xP,\qquad g(y)=x\Delta I(y),\\
 J_o(y)&=\int_{z(y)}^{z_o}W\,dz=\int_y^b w(s)\,ds,\\
 H_o(y)&=\int_{z(y)}^{z_o}Wg\,dz=\int_y^b w(s)g(s)\,ds,\\
 w(y)&=W\frac{dz}{dy}=\frac{NP}{2\sqrt{yF}},\qquad F=1-\frac{2m}r .
\end{aligned}
$$

Indeed $dr/dz=N\sqrt F$. In this note $W$ denotes weighted pressure. The particle energy was also denoted by $W$ in the earlier moment calculation. Let $d$ be the delay and use the normalized, time-integrated tidal contrasts in [the evolution](evolve.py). For the cubic preparation the leading contrast is $g/x$, and the first feedback slope is

$$
 \mathcal F(y)=\lim_{d\downarrow0}\frac{\mathrm{full}-\mathrm{first}}{d}
 =-\frac{Q(y)}{5x},\qquad Q=J_o g+2H_o .                                      \tag{1}
$$

## Why the pressure weight is special

All primes in this section are derivatives in $y$. On $0<y<b$ take $D=m/r^3$, $A=D+P/2$ and $B=1+\rho/P$. The [background equations](../../checkpoint_2026_12_30/phase/SPHERE.md) and pressure conservation give

$$
 x'=xA/F,\quad P'=-(\rho+P)A/(2F),\quad
 D'=(\rho-6D)/(4y),\quad F'=D-\rho/2 .
$$

For the specified sphere $P=(2-x)^4/(11x^2)$ and $B=4(2+x)/(2-x)$, with $1<x<2$. Since the density decreases, $6D\ge\rho$, $D'\le0$ and $F'\ge-2D$. The logarithmic derivative simplifies to

$$
 M=-2w'/w=\frac1y+\frac{BD}{F}>0.
$$

Thus $w$ is positive and strictly decreasing. It is also strictly convex, since

$$
\begin{aligned}
 \frac{4w''}{w}=M^2-2M'&=\frac{3}{y^2}+\frac{2BD}{yF}-\frac{2BD'}{F}\\
 &\quad+\frac{B^2D^2+2BDF'-32xAD/(2-x)^2}{F^2}.
\end{aligned}
$$

In the last numerator use $F'\ge-2D$ and $B(B-4)=32x(2+x)/(2-x)^2$ to bound it below by

$$
 \frac{32xD^2}{(2-x)^2}\left(2+x-\frac{A}{D}\right)>0 .
$$

Here $A/D\le1+3P/\rho\le1+3/11$. This proves convexity for this background. Applying the next argument to another star requires checking its weight and endpoint conditions.

## Transferring both cancellations

The earlier sum rules say $\int_0^b g\,dy=\int_0^b yg\,dy=0$. Since $H_o'=-wg$, integration by parts gives

$$
 \int_0^b H_o(1/w)'\,dy=0,\qquad
 \int_0^b H_o(y/w)'\,dy=0 .                                              \tag{2}
$$

At the center $w$ grows as a constant times $y^{-1/2}$, so $H_o$ is finite and $H_o/w\to0$. At the surface $|H_o|/w\le(b-y)\|g\|_\infty$ by monotonicity. Both identities hold as absolutely convergent integrals. To see this, replace $g$ by $|g|$ and $H_o$ by its corresponding positive tail on truncated intervals, integrate by parts and take the two endpoint limits. Both derivative weights are positive.

The first weight in (2) is positive and the ratio of the second to the first is strictly increasing,

$$
 \frac{(y/w)'}{(1/w)'}=y-\frac{w}{w'},\qquad
 \left(y-\frac{w}{w'}\right)'=\frac{w w''}{(w')^2}>0 .
$$

The tail $H_o$ cannot be identically zero because $g$ is nonzero somewhere in the interior. With one sign it would violate the first integral. With a single reversal, subtract from the second weight the first weight times the ratio at the reversal. The product of this difference with $H_o$ would have a fixed sign and a nonzero integral. A zero interval between signs permits any separating point there. Hence there are three ordered interior points where $H_o$ has alternating nonzero signs.

The second and third points lie in opposite sign intervals of $H_o$. Each interval has a zero on its left, and a zero on its right since $H_o(b)=0$. Each therefore has a nonzero interior extremum. At both extrema $g=-H_o'/w=0$, and (1) gives $\mathcal F=-2H_o/(5x)$ with opposite signs. This proves existence without assuming isolated or simple zeros. It does not imply that every leading zero has nonzero feedback.

For the final claim, $J_o^2 H_o$ has the same three alternating signs, vanishes at $b$, and

$$
 (J_o^2H_o)'=-wJ_o Q .
$$

Apply the mean value theorem between the three successive points and then from the third to $b$. The derivative takes alternating nonzero signs in those three intervals. Thus so does $\mathcal F$. The reversals of the two scans need not coincide.

## Recovering the leading contrast from feedback alone

Use $t=J_o(y)$ as a coordinate, increasing inward from zero. Write $G(t)=g(y(t))$ and $q(t)=Q(y(t))$. Then $H_o=\int_0^t G(s)\,ds$ and $q=tG+2H_o$. Multiplying by $t$ gives $(t^2 H_o)'=tq$ with derivative now in $t$. Boundedness at the surface fixes the integration constant. Consequently

$$
 \boxed{G(t)=\frac{q(t)}t-\frac{2}{t^3}\int_0^t s q(s)\,ds,\qquad t>0 .}         \tag{3}
$$

If the uniform absolute error in $q$ is at most $\epsilon$, the error in (3) is at most $2\epsilon/t$. This bound assumes exact pressure, clock and integration coordinate. Near the surface the estimate deteriorates. It also excludes the error of extracting a slope from finite delays. This gives a consistency check between complete ideal scans without differentiating the measured feedback profile.

[Symbolic and numerical checks](check_extrema.py) test the background identities, the inverse and sign changes in the example. The extremum argument itself applies to the whole class specified above.

For the [matched example](../front/NUMERICS.md), the [static pressure calculation](limits.py) gives the following estimates using two selected brackets.

| Squared lapse $x$ at a leading zero | Overlap $H_o$ | Feedback slope $\mathcal F$ |
|---:|---:|---:|
| 1.009833907080 | $-1.0112631\times10^{-13}$ | $+4.0056610\times10^{-14}$ |
| 1.051300610793 | $+1.4367227\times10^{-14}$ | $-5.4664583\times10^{-15}$ |

The zero locations are numerical estimates with no exhaustive root count. Evaluating (3) with 32 and 48 quadrature nodes at $x=1.005,1.025,1.070$ reproduced $g$ to within $2\times10^{-12}$ relative difference in the pinned calculation. This tests internal consistency of the static formulas. It uses ideal slopes evaluated from (1), so the test leaves uncertainty in the dynamical slope estimates unmeasured.
