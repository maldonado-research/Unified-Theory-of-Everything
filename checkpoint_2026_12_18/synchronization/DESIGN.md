# Switching different representatives of the same vacuum wave

**The material cost depends on which metric perturbation the source turns on.** A gauge change before switching removes radial derivatives from the leading stress coefficient. The degree-20 example gives a factor of about $8.59\times10^{11}$ between two leading mass contributions in the sampled band. The source still requires substantial stress at finite switch time.

## What changes physically?

Write $h$ for the linear metric perturbation, $g$ for the core background, and $q(T)$ for a time switch from zero to one. Compare $qh$ with $q(h+\mathcal L_\xi g)$. Once $q=1$ these fields have the same vacuum geometry up to gauge. During the rise,
$$
 q\mathcal L_\xi g=\mathcal L_{q\xi}g-2\xi_{(\mu}\partial_{\nu)}q .
$$
The linearized vacuum Einstein operator annihilates the first term. The remaining term changes the signed source, which still obeys linearized stress conservation. The material histories are physically different. Use smooth generators with support away from the boundaries through the switch and a consistent continuation after launch. One can taper the generator in time after the switch in a vacuum region. The gauge-invariant master data remain unchanged.

## A spatial change that removes two derivatives

Use $x=\arctan r$, $f=1+r^2$, $N=\sqrt f$, $k=\ell(\ell+2)$, $m=k-3$, $\ell\ge2$, $J=1/(2rm)$, $O=mr^{3/2}\Phi$ and
$$
 U=JO/r^2=\Phi/(2r^{3/2}).
$$
The real harmonic $Y$ on the unit three-sphere satisfies $\Delta Y=-kY$ with sphere metric $\sigma$. Write $\nabla$ for its connection. In the [longitudinal reconstruction](../emitter/PRESSURE.md), the spatial half-metric perturbation in an orthonormal frame is $M=\operatorname{diag}(C,F,F,F)Y$, with $C$ containing $O_{xx}$ and $F$ containing $O_x$. These on-shell expressions are valid for the launch slice of the [matched extension](ACTUATOR.md).

Add $\mathcal L_\xi g$ with **covariant** components
$$
 \xi_x=uY=-J(O_x-fO/r)Y,\qquad
 \xi_A=w\nabla_A Y=JO\nabla_A Y .
$$
The time component is free at this step since the static slices have zero extrinsic curvature. For primes denoting $\partial_x=f\partial_r$, the changes in $M$ are
$$
 \Delta M_{rr}=\frac{u'-ru}{f}Y,\quad
 \Delta M_{rA}=\frac{w'+u-2fw/r}{2Nr}\nabla_A Y,\quad
 \Delta M_{AB}=\frac{u}{r}Y\sigma_{AB}+\frac{w}{r^2}\nabla_A\nabla_B Y .
$$
The signs follow from $\Gamma^x_{xx}=r$, $\Gamma^x_{AB}=-r\sigma_{AB}$, $\Gamma^A_{xB}=f\delta^A_B/r$. Substitution gives
$$
 \boxed{M_{\rm new}=U
 \begin{pmatrix}
 -2kY/3 & -N\nabla_B Y\\
 -N\nabla_A Y & E_{AB}
 \end{pmatrix},\qquad
 E_{AB}=\nabla_A\nabla_B Y+\tfrac k3 Y\sigma_{AB}.}
$$
The angular trace vanishes. With $P=(M_{\rm new}-\mathbf 1\,{\rm tr} M_{\rm new})/f$, the physical coefficient of $q''$ is $P/\kappa_5^2$, and
$$
 \|P\|_{\rm F}^2=\frac{U^2}{f^2}
 \left[\tfrac43 k^2Y^2+|E|^2+2f|\nabla Y|^2\right]. \tag{1}
$$
This expression uses only the master displacement. The [second spatial choice](NARROW.md) reduces the leading cost further for a family of narrow radial profiles.

## Exact angular maximum for a zonal harmonic

Normalize the zonal harmonic to peak one, $Y(\theta)=\sin((\ell+1)\theta)/[(\ell+1)\sin\theta]$. At the pole the bracket in (1) is $4k^2/3$. This is the global maximum **if and only if $f\le2k$**.

For the proof choose a real orthonormal basis of the degree-$\ell$ eigenspace of dimension $d=(\ell+1)^2$. Let $V(\Omega)$ be the vector of basis values times $\sqrt{{\rm Vol}(S^3)/d}$. Its squared norm is constant by rotation invariance and equals one by integration. For a pole $p_*$, $Y=\langle V(p_*),V(\Omega)\rangle$ by the regular radial eigenfunction equation. At a fixed $\Omega$, $V$, its three derivatives and its five trace-free second derivatives form three orthogonal blocks. Indeed rotations fixing $\Omega$ act on these derivative labels by inequivalent irreducible scalar, vector and symmetric trace-free tensor representations. The Gram matrix is a scalar on each, in orthonormal bases. Those scalars are
$$
 1,\qquad k/3,\qquad [k(k-2)-k^2/3]/5=2k(k-3)/15 .
$$
Integrating squared gradients gives the second value. The integrated Bochner identity with $\mathrm{Ric}=2\sigma$ and subtraction of the trace gives the third. Bessel's inequality for $V(p_*)$ yields
$$
 Y^2+\frac3k|\nabla Y|^2+\frac{15}{2k(k-3)}|E|^2\le1 .
$$
This proves the maximum for $f\le2k$. Conversely the coefficient of $\theta^2$ in the bracket about the pole is $2k^2(f-2k)/9$, obtained from $Y=1-k\theta^2/6+O(\theta^4)$ and $E=O(\theta^2)$. It is positive for $f>2k$.

Degree two needs care in the outer annulus. For $X=\sin^2\theta$, $Y=1-4X/3$ gives the bracket
$$
 \frac{256}3+\frac{128}9[(f-16)X+(11-f)X^2].
$$
For $f>16$ its maximum occurs at $X=(f-16)/[2(f-11)]$ and exceeds the pole by $32(f-16)^2/[9(f-11)]$. The sampled band below has $f<2k$ for every $\ell\ge3$.

## Contribution of the sampled band

In the [local material launch](PREDICTION.md) take $\ell=20$ and rounding $0.025$. Set $\kappa_5^2=g_c=1$. The sampled radii run from $4.6846157072$ to $4.6884868102$. Using $dr=f\,dx$ and $p=\Phi(0,x)$, the contributions to the leading coefficient of $b^6 M_c/\delta$ for the [nonlinear clock budget](ACTUATOR.md) are
$$
 \frac{16384}3\int_{\rm band}\frac{r^3}f[9F^2+3(C+2F)^2]\,dx,\qquad
 \frac{16384}3\frac{k^2}3\int_{\rm band}\frac{p^2}f\,dx .
$$
[The checker](check_design.py) uses a quintic interpolating spline for the longitudinal derivatives and Simpson integration.

| Intervals | Longitudinal | Shifted | Longitudinal divided by shifted |
| ---: | ---: | ---: | ---: |
| 400 | 306717675 | 0.00035705758 | $8.5901461\times10^{11}$ |
| 800 | 306717651 | 0.00035705758 | $8.5901454\times10^{11}$ |
| 1600 | 306717648 | 0.00035705758 | $8.5901453\times10^{11}$ |

These figures describe the portion of the mass integral fixed by this band. A complete source needs a continuation and cutoff outside it. The ratio does not determine the ratio for that complete source, or the cost at a finite switch time.

## Finite switch time and the time component

Keep the same spatial generator and compare the two covariant time components
$$
 \xi_T=(-J O_T+2c r f U)Y,\qquad c=0,1.
$$
For this test use the **vacuum solution evolved backward** from $(p,-p_x)$. The following stresses use the vacuum commutator. The off-shell extension of [the clock model](ACTUATOR.md) would also require its bulk residual. In the orthonormal spatial frame the new time-space components are $h_{T\hat r}=D Y$, $h_{T\hat A}=E\nabla_A Y$, where here $E$ is a scalar,
$$
 D=2rN[U_T+c(U_x+fU/r)],\qquad E=2cfU.
$$
The added radial component is $(\partial_T\xi_x+\partial_x\xi_T-2r\xi_T)/N$. The angular addition is $(\partial_T\xi_A+\partial_A\xi_T)/r$. For $c=1$ the outgoing initial condition gives $U_T+U_x=-3fU/(2r)$ at release, so even $D=-fNU$ there contains no derivative of the prescribed displacement.

Let $n=N^{-1}\partial_T$. Write $\kappa_5^2 S_{ij}=q''P_{ij}+q'Q_{ij}$, $\kappa_5^2 S_{ni}=q'j_i$, $S_{nn}=0$ with $q',q''$ now time derivatives. The [static split](../emitter/PRESSURE.md) gives
$$
\begin{aligned}
 P_{rr}&=0,& P_{rA}&=-U\nabla_A Y/N,\\
 P_{AB}&=U(kY\sigma_{AB}+\nabla_A\nabla_B Y)/f,\\
 Q_{rr}&=R Y,& Q_{rA}&=M_1\nabla_A Y,\\
 Q_{AB}&=B Y\sigma_{AB}+T_1\nabla_A\nabla_B Y,\\
 R&=\frac{3ND-kE}{rf},&
 M_1&=-\frac{2U_T}{N}-\frac{E_x/N+D/r-NE/r}{2f},\\
 B&=\frac{2kU_T+D_x/N+2ND/r-kE/r}{f},&
 T_1&=\frac{2U_T-E/r}{f},\\
 j_r&=-\frac{kU}rY,& j_A&=\left(-\frac{U_x}N-\frac{4NU}r+\frac{2U}{Nr}\right)\nabla_A Y .
\end{aligned} \tag{2}
$$
The two choices of $c$ have the same $P$ and flux, but different $Q$. [The stress checker](check_stress.py) verifies the time-space transformation and the spatial conservation identities symbolically.

At the midpoint in $x$ of the band, $r\simeq4.68655049$, use the unit rise
$$
 s=1+T/b,\qquad q(T)=\int_0^s \frac{[v(1-v)]^8}{{\rm B}(9,9)}\,dv
$$
on $-b\le T\le0$, constant outside. This is a specific switch, without optimizing its third derivative. The checker evolves the field and its first two spatial derivatives on a shrinking domain, computes all stress components, then uses cubic spline differentiation in $s$. It samples the Frobenius norm over time and $0\le\theta\le\pi/2$ by reflection symmetry. The following entries are $b^3\max_{T,\theta}\|\partial_T S\|_{\rm F}$ with 1600 intervals per direction at this one radius.

| $b$ | Longitudinal | Shifted $c=0$ | Shifted $c=1$ |
| ---: | ---: | ---: | ---: |
| $2.4\times10^{-5}$ | 97817.78 | 1.850128 | 0.01117689 |
| $3.0\times10^{-6}$ | 119333.65 | 0.2795913 | 0.01931233 |
| $3.75\times10^{-7}$ | 121602.87 | 0.04067043 | 0.02066232 |

The 400 and 800 interval results differ from the 1600 interval values by less than $0.02\%$ in each entry. This is a resolution comparison. The sampled maxima are numerical estimates. The $c=1$ prescription gives the lowest sampled rate in each row. Its advantage over $c=0$ decreases for shorter times, consistent with their identical leading coefficient. No minimization over time generators or radii was performed.

For the longest switch with $c=1$, dividing the scaled value by $b^3$ gives a peak rate of about $8.09\times10^{11}$. Even here the [unit-gain bound](ACTUATOR.md) $E_s\ge\|\partial_T S\|^2/(2N^2g_c^2)$ requires about $1.42\times10^{22}$ in local signal energy at the most demanding sampled angle, before the perturbative weight. This is a model-unit estimate at a point. It does not give a total mass or a value in physical energy units.
