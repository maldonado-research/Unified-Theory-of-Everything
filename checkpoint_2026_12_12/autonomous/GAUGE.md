# A radiation-like store on a round three-sphere

**Comparison only.** Three Abelian gauge fields provide a concrete stress tensor and a reversible coupling to a scalar. Positive spatial curvature rotates part of the electric amplitude into a magnetic amplitude even from empty initial data. With the [local writer](WRITE.md) acting on the electric mode alone, the magnetic amplitude at cutoff lies between 0.00030 and 0.00062 in magnitude for every donor angle at cap 200 or higher. There is also a sharp limitation. If the scalar stays exactly at rest during this loading, a smooth coupling depending only on that scalar cannot start its release afterward.

This calculation is separate from the shell trajectories and turn proofs. The field content, source current and release law differ. [Tishue and Caldwell, equations (1), (4)–(9)](https://arxiv.org/pdf/2208.11129v1) give the spatially flat triplet benchmark. We derive the closed case below with both electric and magnetic energy included.

## Normalization and action

Take metric signature $(-,+,+,+)$ and wall proper time $dt=a\,d\tau$. Write the shell metric as

$$
ds^2=a^2\left[-d\tau^2+\sum_{I=1}^3(\sigma^I)^2\right],\qquad
d\sigma^I=-\epsilon_{Ijk}\sigma^j\wedge\sigma^k .
$$

These are the left-invariant orthonormal one-forms of the unit round $S^3=SU(2)$, with $\epsilon_{123}=+1$ and summation over both $j,k$. The dual frame has brackets $[e_j,e_k]=2\epsilon_{jki}e_i$. The bi-invariant connection is half the bracket, giving sectional curvature one. Each one-form is divergence free and has $\star_3 d\sigma^I=-2\sigma^I$. These are properties of the spatial frame. The gauge group here is $U(1)^3$.

Use three potentials $\mathcal A^I=A(\tau)\sigma^I$ and field strengths $F^I=d\mathcal A^I$. With a prime on time-dependent variables denoting $d/d\tau$,

$$
F^I=-E\,d\tau\wedge\sigma^I+B\,\star_3\sigma^I,\qquad
E=-A',\qquad B=-2A,\qquad B'=2E .
$$

Take the matter Lagrangian per proper volume

$$
\mathcal L=-\tfrac12(\partial\phi)^2-V(\phi)
+\sum_I\left[-\tfrac14 F^I_{\mu\nu}F^{I\mu\nu}
+\tfrac14 C(\phi) F^I_{\mu\nu}\widetilde F^{I\mu\nu}\right],
\quad \widetilde F^{\mu\nu}=
\frac{[\mu\nu\rho\sigma]}{2\sqrt{-g}}F_{\rho\sigma},
\quad [0123]=+1 .
$$

Per copy $F^2=2(B^2-E^2)/a^4$ and $F\widetilde F=-4EB/a^4$. The volume-weighted topological term is metric independent. Summing the Maxwell stresses cancels anisotropy, with zero momentum density and

$$
\epsilon_g=\frac{3}{2a^4}(E^2+B^2),\qquad p_g=\epsilon_g/3.
$$

The reduced action per unit comoving volume has integrand

$$
L=\tfrac12a^2\phi'^2-a^4V+
3\left[\tfrac12(A'^2-4A^2)-2C(\phi)AA'\right].
$$

Writing $c=C_{,\phi}$ gives $A''+4A-2c\phi'A=0$ and $(a^2\phi')'+a^4 V_{,\phi}=-3cEB$. The same gauge equation follows directly from $\nabla_\mu(F^{I\mu\nu}-C\widetilde F^{I\mu\nu})=0$. Gauss's law holds by zero divergence and the spatial components give $E'+2B=cB\phi'$ by the curl identity. Thus the ansatz is consistent with the full field equations in this homogeneous sector.

## Proper time and power

Set $x=-\sqrt3 E/a^2$, $y=\sqrt3 B/a^2$, $u=\dot\phi$, $H=\dot a/a$ and $b=cy$. To test loading add a source $W$ for the electric amplitude and a scalar friction $\gamma\ge0$. In the Maxwell equation with current on the right this source corresponds to zero charge density and orthonormal spatial current $J^{I\hat i}=-(W/\sqrt3)\delta^{Ii}$. It is divergence free in this sector. Since each current is parallel to its magnetic field, the source exerts no spatial Lorentz force. The sourced equations become

$$
\begin{aligned}
\dot x+2Hx&=2y/a-bu+W,\\
\dot y+2Hy&=-2x/a,\\
\dot u+3Hu+V_{,\phi}&=bx-\gamma u.
\end{aligned}
$$

Both the curvature terms and the scalar exchange cancel in the power balance,

$$
\frac{d}{dt}\left(\tfrac12(x^2+y^2+u^2)+V\right)
+H[2(x^2+y^2)+3u^2]=xW-\gamma u^2 .
$$

The action fixes the reversible terms. The source and friction are additional constitutive assumptions. Specifying this current leaves its physical realization open.

## An all-angle estimate during loading

Use the [writer](WRITE.md) with $W=2fj-f^2x-\lambda x$, $\lambda=0.01$, all unmatched and dissipated power retained as radiation, and $x=y=0$ initially. Consider the branch with $\phi=u=0$ and $V(0)=V_{,\phi}(0)=0$ throughout the pulse, realized for instance by $c(0)=0$. Because

$$
xW+(j-fx)^2+\lambda x^2=j^2 ,
$$

the [radiation launch enclosures](../coherent/ANGLES.md) hold unchanged. Use wall time $t$ from first light to $T$, comoving coordinates $X=a^2x$, $Y=a^2y$ and $\kappa=2/a$. Then

$$
\dot X=\kappa Y-\lambda X+P,\qquad
\dot Y=-\kappa X,\qquad P=a^2(2fj-f^2x)\ge0 .
$$

The inequality follows from $fj\ge0$ and $|fx|\le|j|$. Treat the realized $P(t)$ as forcing. The homogeneous response to a unit impulse in $X$ has the form $(R\cos\theta,-R\sin\theta)$ starting at $(1,0)$, with $\dot R=-\lambda R\cos^2\theta$ and $\dot\theta=\kappa+\lambda\sin\theta\cos\theta$. Over any subinterval of the pulse,

$$
0\le\theta\le(2/4.699+\lambda/2)T<0.0038 .
$$

Integrating these responses against the nonnegative forcing keeps the state in the same sector. Thus $0\le-Y\le0.00382X$ and

$$
\dot X\ge P-0.012X .
$$

The scalar comparison in [WRITE.md](WRITE.md) uses only this last lower differential bound with the effective decay rate increased to 0.012. In particular $U=X+\Delta$, $\Delta=0.002209$, satisfies $\dot U+0.012U\ge0.9999\,g_{0.96F}(|a^2j|,U)$ there. With $\mathcal E(t)=\int_0^t a^4j^2\,dv$, its two uniform loss bounds $S$ for the auxiliary undamped optimum give

$$
X(t)\ge 0.9999(1-0.012T)\sqrt{2[\mathcal E(t)-S]}-\Delta
$$

whenever $\mathcal E(t)\ge S$. The same $S$ bounds any prefix since the optimum's accumulated loss is nondecreasing. At cutoff $\mathcal E(T)>6.344$ and $T<0.00882$ give

| Writer cap | $S$ upper | Electric energy fraction $X(T)^2/[2\mathcal E(T)]$ |
|---|---:|---:|
| $F\ge200$ | 0.02952 | $>0.99369$ |
| $F\ge220$ | 0.01797 | $>0.99551$ |

For a lower magnetic bound use the [donor prefix at donor time 0.00085](../coherent/CONTROL.md). Substituting the bounds $1.26<1+z_*<1.66$ for one plus the donor's squared mode norm into its time and energy estimates gives

$$
t_*<\frac{0.00085(4.7)(1.016)}{4.233(1.26)}<0.00077,\qquad
\mathcal E(t_*)>6.344\frac{0.983[22.09-4.261(1.66)^2-5.175]}{1.016(12.89)}>2.46 .
$$

Thus $X>2.20$ on $[t_*,T]$. Since $T>0.0079$ and the total density at cutoff is below 0.01303,

$$
0.00030<\frac{2(0.0079-0.00077)(2.20)}{4.7^3}
< -y(T)=\frac{1}{a(T)^2}\int_0^T\frac{2X}{a}\,dt
\le 0.00382\sqrt{2(0.01303)}<0.00062 .
$$

In these model units a hypothetical immediate $|b|=5000$ using that field would need $|c|>8\times10^6$. This is a conditional scale comparison. It supplies neither a physical coupling nor a conversion efficiency.

[gauge_sample.py](gauge_sample.py) checks the loading calculation directly in $A,A'$ using the [independent donor equations](../coherent/receiver_independent.py). The 16 angles $n\pi/16$, $0\le n<16$, sample a half-circle since the writer rectifies the signal. Two step limits and tolerances give minimum sampled electric fractions of about 0.996721 and 0.997911 at caps 200 and 220. The sampled magnetic magnitudes are between 0.000549 and 0.000576. The all-angle claims above come from inequalities, independent of this sample.

## Why a field-only trigger fails on this branch

The writer makes $xy\ne0$ before cutoff. To keep the scalar exactly at rest there, its equation requires $c(0)=0$. With this value, $\phi=u=0$ remains an invariant solution even after the incident power disappears. For locally Lipschitz dynamics uniqueness prevents the field from leaving that solution. A release needs another state or source, initial motion, or a calculation allowing motion during writing. The loading estimates do not prove a turn for a gauge-field shell.

Replacing $C(\phi)$ by $C(\phi,\chi)$ changes the action. The Maxwell equation then involves the full derivative $C'=C_{,\phi}\phi'+C_{,\chi}\chi'$. A second dynamical scalar must receive the reciprocal source $C_{,\chi}xy$. A dependence on a proper density requires checking its metric variation in the stress tensor. The cancellation for a prescribed scalar coupling alone cannot settle the accounting for such switches.

[check_gauge.py](check_gauge.py) checks the frame normalization, field invariants, stresses, action variation, power identity, angle equation and rational bounds. It takes the input estimates from the linked launch and writer checks.
