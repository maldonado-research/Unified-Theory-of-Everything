# Capture bounds for every launch angle

For the specified two-mode launch, the [cutoff thresholds](GATE.md) lie in the following intervals over the full circle of donor angles.

| Required outcome | Lower bound on the threshold | Upper bound on the threshold |
|---|---:|---:|
| A first turn in the ideal class | 94.452% | 94.625% |
| Passing the additional test for a climb to $V_b=0.01272$ by the first turn | 97.090% | 97.181% |

The accessible fraction at cutoff must **strictly exceed** the applicable threshold. Above the upper endpoint, every angle passes the corresponding test. Clearing the barrier test does not prove that a given field evolution can climb or turn.

During illumination assume the [radiation receiver](CONTROL.md), with total pressure $e/3$ and all incident energy retained. After cutoff use the [stress and energy conditions](GATE.md), in particular a fixed radiation floor, no bulk exchange and nonnegative material energy above the floor and scalar potential. We first sharpen two estimates in the [launch enclosure](../drive/GEOMETRY.md). These estimates stand independently of the tighter [cutoff bounds](ANGLES.md) used below to enclose the thresholds. The argument needs no sampled trajectory.

## Energy from the mass loss

Set $B=1+e+H$ and $J=a^2 j$. During illumination the terms in $j^2$ cancel from the equation for $B$. The junction constraint then gives

$$
\dot B=a^{-2}-2\mu a^{-4}-4eB=-a^{-2}-2(e+H)^2 .
$$

Thus $B<1$ from first light onward. In fact $B>0.99948$ since the initial $H$ exceeds $-0.00005$, the duration is below $0.01$, $a>4.699$ and $|e+H|<0.017$. Let $\mu_c$ be the mass parameter at cutoff. The comoving energy $E=a^4e$ there obeys

$$
22.09-\mu_c=2\int_0^T B J^2\,dt,\qquad
\frac{22.09-\mu_c}{2}\le E=\int_0^T J^2\,dt
\le\frac{22.09-\mu_c}{2(0.99948)} .
$$

## A uniform lower limit on the final mass

Use the donor notation of the launch enclosure. The outward initial root gives $l(0)<1.822$. On the entire pulse,

$$
\lambda'=-\frac{R\beta_R}{1+R^2}-\frac{2m}{R^3}
\le-\frac{R}{\sqrt{1+R^2}}<-0.97 .
$$

Since $0.0083<4\pi/\omega<0.00832$ and $R'>-0.54$, at cutoff
$l<1.822/(1+0.97\times0.0083)<1.808$ and $R>4.6953-0.54\times0.00832>4.6908$. Write $h=m/E_0\ge1/2$. Then

$$
\mu_c=2E_0\sqrt{1+R^2}\left(lh^2+\frac1l\right)
-\frac{4E_0^2 h^2}{R^2}>9.3868 .
$$

Indeed the coefficient of $h^2$ is positive using $l>1.79$. Substitute $h=1/2$ for a lower bound, use the decrease of $l/4+1/l$ below 2 and take $\sqrt{1+R^2}>4.7962$.

## Bracketing the two thresholds

From the [angular enclosure](ANGLES.md), use

$$
9.391<\mu_c<9.402,\qquad 6.344<E<6.353,\qquad
0.01300<e_0<0.01303,\qquad 0.01340<|H_0|<0.01349.
$$

Set $y=a_0^{-2}$ with $4.699<a_0\le4.7$, $z=a^{-2}$ and $S=(1-\eta)E$. Use the displacement $x=z-y\ge0$ so that all launches have the same starting point in this coordinate. Substitution of the cutoff constraint into the ordinary polynomial gives

$$
P=H_0^2+\left[\mu_c+2(1+e_0)S\right]d-x+S^2d^2,\qquad d=x(2y+x).
$$

For fixed $x,\eta$ this is nondecreasing in each of $|H_0|,\mu_c,e_0,E,y$. Use all five lower endpoints for a lower polynomial and all five upper endpoints for an upper polynomial. Correlations among the parameters cannot weaken these comparisons.

For the barrier use the second polynomial at fixed $z$,

$$
Q=(V_b+Sz^2)(2+V_b+Sz^2)+\mu_c z^2-z .
$$

This is nondecreasing in $\mu_c,E$. The two barrier brackets below exceed the upper ordinary threshold. Thus only the barrier polynomial needs checking there. Each witness $z$ is ahead of every cutoff and below $1/(2\mu_c)$.

| Polynomial | Bound | $\eta$ | Evaluation point | Certified sign |
|---|---|---:|---:|---|
| $P$ | lower | 0.94452 | $x=0.004215$ | positive minimum |
| $P$ | upper | 0.94625 | $x=0.004246$ | negative value |
| $Q$ | lower | 0.97090 | $z=0.051203$ | positive minimum |
| $Q$ | upper | 0.97181 | $z=0.051203$ | negative value |

For either lower polynomial $U$ the curvature is at least $2(9.391)$ on the entire relevant domain. The supporting quadratic at the stated point $v$ gives $\min U\ge U(v)-U'(v)^2/[4(9.391)]>0$. For an upper polynomial a single negative evaluation suffices. The [rational checker](check_uniform.py) verifies the four signs and the preceding constant comparisons.
