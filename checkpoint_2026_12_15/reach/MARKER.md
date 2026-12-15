# Starting with uniform stress and uniform contraction

Can a variation that initially costs no energy distinguish a local turn from a global one? In a specified analytic family, **yes**. All material elements start contracting at the same rate with the same stress. The scalar field, scalar velocity and physical energy stores start uniform. The only angular variation in the physical preparation is in the marker count density, with the labels adjusted to keep the physical stores fixed.

We give two results. With one angular pattern, a polar cap can keep contracting through a short period of overall growth. With two patterns, an element at the pole can expand and then shrink while the whole shell is at a minimum. The marker does not prescribe a drive. The scalar, material, oscillator and trace equations evolve together.

We start **after the shoulder** of the potential with new initial data. We select a class of local vacuum extensions. We impose neither the original loading history nor a condition of no incoming gravitational waves. The [displacement bound](DISPLACEMENT.md) excludes the exact quiet reset used here after a short ordinary launch from zero field.

## Data and conventions

Use [the local construction](LOCAL.md) with unit lapse, zero shift and spatial metric $h=a^2 e^{2b(t,x)}\gamma$, $\gamma$ the unit three-sphere metric. Set $b(0,x)=0$, $b_t(0,x)=H_0$, $U=\partial_t$ initially, and write $H=b_t$. The time-independent conformal class is a choice of gravitational data. The [tidal calculation](TIDES.md) examines changes of this choice.

Initially take $\phi=.006$, $u=\mathcal D\phi=.001$, $R=.00037$ and all $Y_j=\pi_j=0$. Write $g=\sqrt8$, $v=-V_\phi>0$, $m^2=V_{\phi\phi}=.0025$, with the [quadratic potential](../../checkpoint_2026_12_12/autonomous/MODEL.md). Set
$$
 e=V+u^2/2+R,\quad p=-V+u^2/2+R/3,\quad l=1+e,\quad
 \mathcal L_0=e-e^2-3lp,\quad a_*=\mathcal L_0^{-1/2},\quad \kappa=6luv .
$$
Then $a_*\simeq4.426$, $\kappa\simeq4.84016\,10^{-5}$. Quantities in formulas for initial coefficients take their initial values. Fix a finite spectrum, $K_0=\sum_j\lambda_j^2>0$, $B_0=g^2K_0$ and
$$
 B(x)=B_0 n(0,x)^{4/3},\qquad \langle n(0,\cdot)\rangle=1 .
$$
Brackets denote the normalized round mean. This fixes the same total marker count for comparisons at the same radius. One can take $X=0$ and positive $d,r_0$ in a fixed ratio with $d+r_0=R/n^{4/3}$. Quiet means zero displacement relative to the field-dependent equilibrium. The material equation of state has no marker rest mass. Adding one would change this comparison.

Let $\Theta=\nabla_a U^a/3$. Compare proper clocks synchronized initially. Write $S=(\log V_s)'/3$ for the equal-clock slice and $M=(\log V_r)'/3$ for the sum of material rest volumes. A prime on these rates means proper-time differentiation. $P$ denotes $\Theta$ at the pole. See [the clock calculation](CLOCKS.md). We use the sign convention $\Delta Q_j=-j(j+2)Q_j/a^2$ on the initial sphere.

## First dependence on marker count

For small elapsed proper time $\tau$, write $\widetilde B=B-\langle B\rangle$. At $H_0=0$,
$$
 \boxed{\Theta-S=C(x)\tau^3+D(x)\tau^4+O(\tau^5)}
$$
$$
 C=\frac{u^2}{3}\left(l\widetilde B-\frac{\Delta B}{24R}\right),\qquad
 D=\frac{uv}{4}\left(2l\widetilde B-\frac{\Delta B}{24R}\right).          \tag{1}
$$
For nearby $H_0$, the coefficients through order two in this difference still vanish and those displayed change by $O(H_0)$. The density term and the geometric response have different relative weights at fourth order. This permits the second construction below.

Here are details of the expansion. Temporarily put $H_0=0$ and subtract the round mean of each Taylor coefficient. The initial acceleration of the fluid is zero, the oscillator force is $F=-Bu t-Bvt^2/2+O(t^3)$, and the inhomogeneous parts are
$$
 \widetilde{\phi_t}=-\widetilde B(ut^2/2+vt^3/6)+O(t^4),\quad
 \widetilde R=\widetilde B(u^2t^2+uvt^3)/2+O(t^4).
$$
These follow by differentiating the quiet oscillator equations and using the work law $\mathcal D R=-4R\Theta-F\mathcal D\phi$. The first two time derivatives of $H$ are uniform. At this order the field Laplacian in the scalar equation first contributes at order three in $\phi_{tt}$, and the material velocity begins at order three. Kinetic energy, potential and $R$ cancel in the total energy contrast through order three. Pressure retains $-\widetilde B(u^2t^2+2uvt^3)/3$. The spatial metric contrast starts at order four. Thus the trace equation yields
$$
 \widetilde H=l\widetilde B(u^2t^3/3+uvt^4/2)+O(t^5).
$$
In the Euler equation $4R\mathfrak a_i=3F D_i^\perp\phi-D_i^\perp R$, the spatial pressure gradient supplies the leading terms,
$$
 U_i=-\frac{\partial_i B}{8R}(u^2t^3/3+uvt^4/4)+O(t^5).
$$
The time derivative of the Lorentz factor begins at order five. Adding a third of the initial-metric divergence of $U^i$ gives (1). Proper and Gaussian time at a material point differ by $O(t^7)$, label displacements are $O(t^4)$, and the two total rates differ by $O(t^5)$. For constant $H_0$ close to zero the first two uniform derivatives follow from [the initial identities](LOCAL.md). Analytic dependence supplies the remainder statements at fixed spectrum.

At $H_0=0$, $a=a_*$, $\Theta'(0)=0$ and $\Theta''(0)=-\kappa$. With $H_t=0$ initially, the second proper derivatives give $e''=0$, $p''=2v^2-2m^2u^2-2Bu^2/3$. Hence the cubic coefficient of $S$ is
$$
 A_3=l(m^2u^2-v^2+\langle B\rangle u^2/3).                              \tag{2}
$$

## One pattern and a finite interval of opposite motion

Take $Q_j(\chi)=\sin((j+1)\chi)/[(j+1)\sin\chi]$ with its continuous pole values, and set
$$
 B=\bar B(1-\epsilon Q_2),\qquad
 \bar B=B_0/\langle(1-\epsilon Q_2)^{3/4}\rangle^{4/3},\qquad 0<\epsilon<1.
$$
Let $C_p<0$ denote (1) at the pole using $a_*$. Choose $0<\mu<-C_p$ and a small positive time scale $\delta$. This $\mu$ is a free coefficient in the initial expansion, unrelated to a bulk mass. Set
$$
 a^{-2}=\mathcal L_0-\kappa\delta,\qquad
 H_0=-\kappa\delta^2/2-(A_3-\mu)\delta^3.
$$
All initial expansions are negative. In the interval $\tau=\delta+z\delta^{3/2}$ for bounded $z$,
$$
 \frac{S}{\delta^3},\ \frac{M}{\delta^3}\ \longrightarrow\
 \mu-\frac{\kappa z^2}{2},\qquad
 \frac{\Theta}{\delta^3}\ \longrightarrow\
 \mu+C_p Q_2-\frac{\kappa z^2}{2}.                                     \tag{3}
$$
Indeed the uniform linear term in the rate is $(\kappa\delta-2H_0^2)\tau$. The quadratic term is $[-\kappa+O(H_0)]\tau^2/2$ since the limiting second derivative at $H_0=0$ is independent of the radius. Combine the square with the initial value and use (1)–(2). Convergence on compact $z$ intervals holds also after two $z$ derivatives by analyticity. Both total volumes have a minimum followed by a maximum at $z=\mp\sqrt{2\mu/\kappa}+o(1)$. The second derivative of each local expansion tends uniformly to $-\kappa$. On any closed cap with $Q_2>\mu/|C_p|$ the peak expansion stays negative, so there is no intervening local bounce there. The pole and its neighbors contract even while both totals grow.

For $\mu=-C_p/2$, the limiting boundary is $Q_2=1/2$, or $\cos^2\chi=5/8$. The two caps occupy a limiting fraction $(2\chi_0-\sin 2\chi_0)/\pi$ of initial volume, with $\chi_0=\arccos\sqrt{5/8}$. Compare a spatially uniform marker at exactly the same radius and expansion. Its limiting peak is $\mu-lu^2(\bar B-B_0)/3>0$ for $\epsilon=.01$, since the normalization shift is quadratic in $\epsilon$. The [numerical example](SERIES.md) uses these choices. The strict signs also allow a margin in the initial expansion of order $\delta^3$. The background is tuned near a double zero. The result does not imply that ordinary untuned launches behave this way.

## Two patterns and simultaneous opposite turns

Here require a local volume **maximum** at precisely the minimum of $V_s$. Let
$$
 B=\bar B+A(-Q_2+dQ_4),\qquad A>0,
$$
with $A$ fixed sufficiently small. The smooth choice of $\bar B$ enforcing the count follows from a strictly positive derivative of the mean count. The parameter $d$ here is a harmonic amplitude ratio. The coefficient $C$ at the pole vanishes at $a_*$ when
$$
 d=d_*=\frac{8+24Rl a_*^2}{24+24Rl a_*^2}.
$$
Its derivative with respect to $d$ is positive. At that point the fourth coefficient of $P-S$ is $D_* = uv l A(d_*-1)/4<0$. Choose $0<s<-D_*$. For every sufficiently small positive $\delta$ one can achieve
$$
 S(\delta)=P(\delta)=0,\qquad S'(\delta)=s\delta^3,\qquad
 P'(\delta)=(s+D_*)\delta^3+O(\delta^4)<0 .                             \tag{4}
$$
To prove this, solve for $(H_0,\mathcal L_0-a^{-2},d)$ by setting $S(\delta)$, $S'(\delta)-s\delta^3$ and $(P-S)(\delta)/\delta^3$ to zero. The last expression extends analytically through zero because the lower coefficients vanish for the whole family. At $\delta=0$ the first two rows give $H_0$ and $\mathcal L_0-a^{-2}-2H_0^2$, and the third has nonzero $d$ derivative. The implicit function theorem applies. Expansion gives $\mathcal L_0-a^{-2}=\kappa\delta+O(\delta^2)$ and $H_0=-\kappa\delta^2/2+O(\delta^3)$. When taking the time derivative at fixed data, the cubic coefficient of $P-S$ equals $-D_*\delta+O(\delta^2)$ by the equality constraint. The combination $-3D_*+4D_*$ gives (4).

The [two total-volume calculation](CLOCKS.md) shows that $V_r$ is already increasing at this instant. The pole has passed through a minimum and is now about to shrink. For a short interval after $\delta$ a neighborhood of the pole contracts and both totals grow. The result depends on the synchronization, the restricted gravitational data and the nonlinear material law. There is no quantitative lower bound here on the interval of analytic existence or on a detectable volume change.

[Algebra and numerical checks](check_marker.py) cover the cancellations, the limiting profile, the implicit derivative and the critical parameters.
