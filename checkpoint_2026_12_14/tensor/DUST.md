# A transmission bound for two moving shells

**Result.** Retain the donor. Turn off emission at its prescribed end and continue the remaining mass as spherical dust surrounding a regular anti-de Sitter interior. Use the [junction laws](JUNCTION.md), with no imposed tensor stress, on the [oscillator backgrounds](../../checkpoint_2026_12_13/bath/TURN.md). For any regular solution of the linear tensor equations, set $\mathcal E_0$ equal to the sum of the initial static wave energies in the two regions on the synchronized cutoff slice. The following upper bounds hold on **every prefix** of the indicated interval. Times after the first radius minimum are wall proper times.

| From cutoff through | Annulus energy divided by $\mathcal E_0$ | Squared wall amplitude divided by $\mathcal E_0$ |
|---|---:|---:|
| First minimum | 1.279 | 0.150 |
| 0.48 after it | 1.317 | 0.155 |
| 5.5 after it | 4.053 | 0.480 |

The first row applies under the original kernel condition. The later rows use the [finite spectrum and first echo proof](ECHO.md). No angular truncation or fit to a background trajectory enters these constants. Use the normalization of [ENERGY.md](ENERGY.md) for each real harmonic, then sum with orthonormal angular tensors. Squared wall amplitude means the squared angular $L^2$ norm of the tensor in $\delta g_{ij}/(2a^2)$. The energy estimate bounds the exterior annulus using the **total initial** budget. It also controls a weighted interior energy. It does not bound the later unweighted energy all the way to the horizon by the displayed factors. If initial energy vanishes the corresponding tensor solution stays zero.

## Pairing the clocks

Write $T,x$ for the annulus time and tortoise coordinate and $T_i,x_i$ inside, with $x_i=\arctan r$. Pair constant-time slices at the same dust event. Set both times to zero on the slice whose outer edge is at reception of the last ray. This puts the donor slightly after its last emission. See [PATHS.md](PATHS.md). Only post-pulse perturbation data satisfying the junction conditions are under consideration.

Here $R$ means donor radius. Write $s_d$ for donor proper time and
$$
F_i(r)=1+r^2,\quad F_o(r)=1+r^2-\mu/r^2,\quad d=2m/R^2,\quad
\beta=\beta_i=\mu/(4m)+d/2,\quad \beta_o=\beta-d,
$$
$$
p_*=-dR/ds_d=\sqrt{\beta^2-F_i(R)},\quad l=R(0)-R,\qquad
\tau=dT_i/dl=\beta/[F_i(R)p_*] .
$$
The [launch bounds](../../checkpoint_2026_12_12/coherent/ANGLES.md) put $9.391<\mu<9.402$, $0.489057<m<0.489059$, with $m=E_0(1+z_{\rm last})/2$ in the notation there. Thus $1.61<r_h<R<4.697$ throughout finite exterior time. The donor tortoise speed $-p_*/\beta_o$ starts below $-0.05$ and becomes more negative, whereas wall speed $v\ge-0.017$ ([bounds](DIAGNOSTIC.md)). There is no collision. The dust continuation is an extra choice after the pulse. The earlier launch calculation alone did not specify it.

## Matching the flux

Use the exterior multiplier of [ENERGY.md](ENERGY.md), $X_o=\cosh y\,\partial_T+\sinh y\,\partial_x$ with $y=\operatorname{atanh}v$. In the dust orthonormal frame its components are
$$
\alpha=\cosh y\,(\beta_o+v p_*),\qquad
\xi=\cosh y\,(v\beta_o+p_*).
$$
Require these same components on the inner side. In the interior extend the vector as
$$
X_i=a_m\partial_{T_i}+zb_m\partial_{x_i},\qquad z=r/R,\qquad
a_m=(U+V)/2,\quad b_m=(U-V)/2,
$$
$$
U=e^y\left(1-\frac d{\beta+p_*}\right),\qquad
V=e^{-y}\left(1-\frac d{\beta-p_*}\right).
$$
Indeed, at $z=1$ these null combinations are $(\alpha\pm\xi)/(\beta\pm p_*)$. Both are positive because $\beta_o>p_*$ outside the horizon. The extension is regular at the center. In the notation $E,P,S$ of the exterior estimate, the interior energy and flux are $M_i=a_m E+z b_m P$ and $J_i=a_m P+z b_m S$. Hence the moving interface terms cancel by (5) of that estimate after converting both time integrals to $ds_d$. The outer edge has zero multiplier flux. The inner endpoint is the regular center.

Let $\mathcal M$ be the sum of both multiplier energies on these paired slices. Initially $\mathcal M(0)\le e^{|y(0)|}\mathcal E_0$ because $U,V\le e^{|y|}$. In the annulus at any endpoint $\int E\,dx\le e^{|y|}\mathcal M$. As $V$ can approach zero, the same conversion is unavailable uniformly deep inside.

## Bounding the interior without dividing by a vanishing weight

Use $p=h_{T_i}, q=h_{x_i}$ and normalize the kinetic and gradient forms by $r^3/2$. The energy matrix on $(p,q)$ is
$$
M_k=\begin{pmatrix}a_m&zb_m\\zb_m&a_m\end{pmatrix}.
$$
The potential weight is $a_m$ after dividing by $LrF_i(r)/2$ with $L=\ell(\ell+2)$. A change of rapidity costs at most $|dy|M_i$, since $(a_m)_y=b_m$, $(b_m)_y=a_m$ and $|b_m\pm za_m|\le a_m\pm zb_m$. Now hold $y$ fixed and denote $d/dl$ by a subscript $l$. At fixed $x_i$, hence fixed $r$, $z_l=z/R$. Put $f=1+R^2z^2$, $k=\tau b_m/R$. The remaining growth forms from $\tau(\partial_{T_i}M_i-\partial_{x_i}J_i)$ are
$$
K=\begin{pmatrix}
(a_m)_l-4fk & z[(b_m)_l+b_m/R]\\
z[(b_m)_l+b_m/R] & (a_m)_l+2fk
\end{pmatrix},\qquad K_V=(a_m)_l+2(2f-1)k .
$$
For example the radial terms are the sum of $-\tau(zb_m)_{x_i}S$ and the coefficient derivatives in (2) of the energy calculation. Here $(r^3)_{x_i}/r^3=3f/r$ and $(rF_i)_{x_i}/(rF_i)=(1+3r^2)/r$. This gives the displayed signs also for $b_m<0$.

For each radius interval seek $C\ge0$ with $CM_k-K$ positive semidefinite and $Ca_m-K_V\ge0$.

* The diagonal and potential tests are affine in $z^2$. The determinant is concave in $z^2$ since its quadratic coefficient is $-8R^4k^2$. Testing only $z=0,1$ suffices. At $z=1$ rotate to the sum and difference basis. The energy weights are $U,V$ and the growth diagonal is $U_l+b_m/R-fk, V_l-b_m/R-fk$ with off-diagonal $-3fk$.
* Multiply both sides by $e^y$. Each matrix becomes affine in $(1+v)/(1-v)$, so the two extreme speeds suffice by convexity. This scaling is only for the fixed-rapidity tests. The derivative in $y$ was handled separately.
* [Integer interval arithmetic](check_dust.py) covers 3,087 radius cells of width 0.001 and the full mass boxes. With $J=\beta+p_*$ use $V=e^{-y}(1-dJ/F_i(R))$, $\beta_l=d/R$, $J_l=\beta_l+(\beta\beta_l+R)/p_*$. The checker rounds outward on a $10^{-14}$ grid. Since $V\ge0$ on the physical portion of each cell it may intersect this energy weight with the nonnegative axis. Cells entirely below the horizon have no physical points. The two matrix minors are tested without dividing by $V$. Each coefficient bound is rounded up in multiples of $10^{-4}$.

The nonnegative cost $C$ integrates against the inward radius loss only once. The sums of the cell bounds over the entire possible donor path are

| Speed interval | Upper sum for $\int C\,dl$ |
|---|---:|
| $[-0.017,0]$ | 0.1119682 |
| $[-0.017,0.007]$ | 0.1298721 |
| $[-0.017,0.074]$ | 0.5107332 |

These intervals follow from $v=H/(1+e)$ and the expansion bound $H\le0.01332(t-t_b)$ after the turn. Adding the two integrated current inequalities gives
$$
d\mathcal M\le\mathcal M\left(|dy|+3\cosh y\,|H|\,dt+C\,dl\right).
$$
Both regions share the same rapidity cost. Apply Gronwall, convert to the exterior static energy and use the three [outer estimates](ENERGY.md) multiplied by $\exp(0.112),\exp(0.130),\exp(0.511)$ respectively. This proves the first column of bounds, and the same factors bound $\mathcal M/\mathcal E_0$.

## Getting a bound at the wall

The initial annulus is extremely thin. Use the whole collar $3\le r\le a$ instead, joining the two tortoise coordinates continuously when it crosses the donor. On its interior portion $R\ge3$ implies $\beta<5$ and $d/(\beta-p_*)=d(\beta+p_*)/F_i(R)<0.11$. Hence both multiplier densities dominate $0.82 E$ there and on the rest of the collar. Also $r^3>26$, $rF_j>26$ and the joined length is at least
$$
\arctan(4.542)-\arctan(3)>0.104 .
$$
For a continuous piecewise smooth function on an interval of length $b$ ending at the wall, the minimum of $\int(h_x^2+Lh^2)\,dx$ for given wall value is $\sqrt L\tanh(\sqrt L b)|h_{\rm wall}|^2$. The minimizer is proportional to the hyperbolic cosine from the free endpoint. Subtracting it and integrating by parts gives the inequality. Thus
$$
|h_{\rm wall}|^2\le
\frac{2\mathcal M}{0.82(26)\sqrt L\tanh(0.104\sqrt L)} .
$$
Use $L\ge8$ and $\tanh s\ge s-s^3/3$ at the smallest argument to obtain the second column. This is a trace estimate on displacement. It does not give a pointwise curvature or strain-rate bound. The [packet examples](DIAGNOSTIC.md) show why a finite upper bound should allow actual amplification.
