# Spherical backreaction, optical delay and radial stability

A cloud can be far from forming a horizon yet have unstable radial motion. In the annulus from $4.67$ to $4.69$, a mass parameter of $9$ gives less than a two percent correction to the **linear estimate of the excess travel time** for any fixed pair of radii. The same mass makes a band of outer shells unstable in a circular particle model. This separates small errors in an optical estimate from dynamical control of the source.

## Exact static solution

Use the [core conventions](../../checkpoint_2026_12_15/incident/SOURCE.md) with curvature radius one and $G_{ab}-6g_{ab}=\kappa_5^2 T_{ab}$. Here $\rho$ is the **actual** energy density in the local static frame, including any amplitude or added margin. Assume a bounded, continuous nonnegative profile supported in $[a,b]$, $0<a<b$, no central point mass, zero radial pressure and three equal tangential pressures $p_t$. Keep a vacuum collar from $b$ to the dust. Write

$$
 ds^2=-N^2dT^2+dr^2/F+r^2d\Omega_3^2,\qquad
 f=1+r^2,\quad H=r^2 f,\quad C=M/H .
$$

The temporal and radial Einstein equations and radial stress conservation give

$$
 M(r)=\frac{2\kappa_5^2}{3}\int_0^r s^3\rho(s)\,ds,\qquad
 q=M(b),\qquad F=f(1-C),
$$
$$
 \nu'=(\log N)'=\frac{r+M/r^3}{F},\qquad
 3p_t=\rho w,\qquad w=r\nu'=\frac{r^2/f+C}{1-C}.
$$

Normalize $N=\sqrt F$ on the collar. Subtracting $F'/(2F)$ from $\nu'$ gives the lapse in one quadrature,

$$
 \beta(r)=\log\frac{\sqrt F}{N}
 =\int_r^\infty\frac{M'(s)}{2[H(s)-M(s)]}\,ds.
$$

All integrals to infinity here use the mathematical vacuum continuation $M=q$ beyond the collar. Physical rays stop inside the donor or at its surface. For $r<a$ the solution is regular AdS with the clock rescaled by $N(0)=e^{-\beta(a)}$. Continuous density with vacuum endpoints gives continuous $F'$ and $N'$ and no surface stress. The angular Einstein equation also holds directly, as checked in [the symbolic test](check_static_cloud.py).

* A regular static patch requires $C<1$ throughout. The stronger condition $q<H(a)$ suffices.
* On matter the dominant energy condition is $w\le 3$, or $M\le r^2(3+2r^2)/4$.
* An isotropic ensemble of tangential circular geodesics has local speed squared $w$. Massive particles require $w<1$, or $2M<r^2$.

All three tests hold throughout the benchmark layer for $q<\mu\simeq9.396$ and $a\ge4.67$. The pressure ratio at $q=0$ has the limiting value $r^2/(3f)$ used in the leading source calculation. A finite change of the metric or pressure ratio would also change the angular stress calculation. Only the stationary spherical part is solved exactly here.

## Delay and its sensitivity to the profile

For $q<H(a)$, bounding $H(s)$ between its endpoint values and integrating in $dM$ gives
$$
 \sqrt{1-q/H(a)}\ \le N(0)\le\ \sqrt{1-q/H(b)} .
$$

In $x=\arctan r$, an outgoing radial null ray has
$$
 K=\frac{dT}{dx}=\frac{e^\beta}{1-C}=\frac{e^J}{\sqrt{1-C}},
 \qquad
 J=\log\frac{\sqrt f}{N}=\int_r^\infty
 \frac{H'(s)}{2H(s)}\frac{C(s)}{1-C(s)}\,ds .
$$

The last identity follows by subtracting $r/f$ from $\nu'$. It shows that pointwise larger **enclosed** mass gives pointwise larger or equal $K$. At fixed total mass the limiting profiles at the outer and inner edges bound every cloud from below and above respectively. For concentration at $R$, $K$ equals $(1-q/H(R))^{-1/2}$ inside and $(1-q/H(r))^{-1}$ outside. These are sharp limits of smooth clouds away from the jump. They avoid multiplying distributions at a surface.

There is also a shape-independent bound on the nonlinear remainder at **fixed** $r_1<r_2$. Write $M=qP$ and hold $P$ fixed, with $\alpha=P/H$ and $\alpha(0)=0$. The excess over the AdS time is
$$
 D(q)=\int_{r_1}^{r_2}(K-1)\frac{dr}{f},\qquad
 D'(0)=\int_{r_1}^{r_2}
 \left[\alpha(r)+\frac12\int_r^\infty\frac{P'(s)}{H(s)}\,ds\right]\frac{dr}{f}.
$$
For $0\le q<H(a)$,
$$
 \boxed{qD'(0)\le D(q)\le\frac{qD'(0)}{1-q/H(a)}} .
$$

To prove it put $z=1/H(s)$, $z_*=1/H(\max(r,a))$ and $p(z)=P(s(z))$. Expanding $J-\tfrac12\log(1-C)$ gives an absolutely convergent series
$$
 \log K=\sum_{n\ge1}\frac{q^n A_n}{n},\qquad
 A_n=\tfrac12\alpha(r)^n+\frac n2\int_0^{z_*}z^{n-1}p(z)^n\,dz .
$$
Since $0\le p\le1$ and $p$ decreases weakly, $p^n\le p$ and the average of $z^{n-1}p$ is bounded above by the product of the averages (opposite monotonicities). Thus $A_n\le z_*^{n-1}A_1$ and $0\le A_1\le z_*$. Exponentiation and convexity in $A_1/z_*$ yield
$$
 1+qA_1\le K\le (1-qz_*)^{-A_1/z_*}
 \le1+\frac{qA_1}{1-qz_*}.
$$
Differentiating the expression for $K$ in terms of $\beta$ gives the displayed integrand for $D'(0)$. Integration proves the bound. The upper multiplier is below $1.020$ over the benchmark mass range. Timing at a moving receiver additionally depends on the changed dust trajectory and its mapping between clocks. See [the matched calculation](TIMING.md).

## Which radial perturbation?

The static field equations leave the dynamical material law unspecified. For a concrete test use a spherical [Einstein cluster](SOURCES.md), with each comoving shell carrying particles of a single conserved angular momentum magnitude $\ell$ per unit rest mass, equally populated in all tangential directions. Assume zero radial velocity dispersion in the shell frame and no shell crossing. This gives $p_r=0$ and $3p_t/\rho=v^2=L/(Y^2+L)$, where $L=\ell^2$ and $Y(T,r)$ is areal radius at material label $r$. This closure describes an idealized stationary support. It supplies no emission mechanism for the angular switch.

Take the orbit metric $g_{ab}dx^a dx^b=-e^{2\nu}dT^2+e^{2\lambda}dr^2$ and let $D_T=e^{-\nu}\partial_T$, $U=D_TY$, $W=e^{-2\lambda}(Y')^2$, $Y'>0$. Now primes are label derivatives. Define $M$ by $F(Y,M)=1+Y^2-M/Y^2=W-U^2$. The five-dimensional Einstein tensor on the two orbit directions satisfies
$$
 G_{ab}-6g_{ab}=-\frac3Y\nabla_a\nabla_bY+
 \left[\frac3Y\Box Y+\frac3{Y^2}((\nabla Y)^2-1)-6\right]g_{ab} .
$$
The derivatives on the right use the orbit metric. Contracting with $\nabla^b Y$ and taking the orbit trace gives
$$
 M'=\tfrac23\kappa_5^2\rho Y^3Y',\qquad
 D_T M=-\tfrac23\kappa_5^2p_rY^3U=0 .
$$
Radial conservation fixes $\nu'=v^2Y'/Y$. The mixed Einstein equation gives $\partial_T\log W=2\nu'\partial_T Y/Y'$, hence $\mathcal E^2=W(1+L/Y^2)$ is conserved on each shell. The radial Einstein equation gives the acceleration even at a turning point,
$$
 U^2+V=0,\quad V=1+Y^2-M/Y^2-\frac{\mathcal E^2Y^2}{Y^2+L},\qquad
 D_T U=Wv^2/Y-Y-M/Y^3=-\tfrac12\partial_Y V .
$$

At equilibrium $Y=r$ the values $L=(r^4+M)/(1-2M/r^2)$ and $\mathcal E^2=F(r,M)(1+L/r^2)$ give the factorization
$$
 Y^2(Y^2+L)V=(Y^2-r^2)^2\left(Y^2-\frac{M L}{r^4}\right).
$$
At fixed $M,L$ the energy constraint shifts $\mathcal E^2$ only at second order in small initial displacement and velocity. The lapse perturbation multiplies vanishing equilibrium velocity or acceleration. The linear restoring frequency squared in shell proper time is $V''(r)/2=4S/F$ with $S=1-3M/r^2-M^2/r^6$. In collar time,
$$
 \Omega_{\rm shell}^2=4e^{-2\beta}S,\qquad
 \Omega_{\rm shell}^2>0\quad\Longleftrightarrow\quad
 M<m_s(r)=\frac{2r^2}{3+\sqrt{9+4/r^2}} .
$$
Equality gives a triple root. The mass threshold for uniformly positive squared frequency on the matter closure is $\inf_{P>0}m_s(r)/P(r)$ there. For matter in $[4.67,4.69]$ it lies between $7.23296894$ and $7.29536582$, since $m_s$ increases and $P$ reaches unity at the outer edge.

In a **frozen static metric**, a test particle with energy $E$ per unit rest mass obeys $(dr/d\tau)^2=F[E^2/N^2-1-L/r^2]$. The second derivative of $V_t=N^2(1+L/r^2)$ at fixed $L$ now samples the gradient of enclosed mass. Converting from particle proper time to $T$ gives
$$
 \Omega_{\rm test}^2=\frac{F}{2(1+L/r^2)}V_t''(r)
 =e^{-2\beta}\left[4S+\frac{1+2r^2}{r^3}M'(r)\right].
$$
A positive gradient can stabilize this test orbit while the corresponding self-gravitating shell is unstable. Both expressions converge to the same limit at a smooth vacuum edge.

Even positive shell frequencies permit **phase mixing**. At the actual outer edge $b$ of a continuous tapered cloud with $q>0$, $M'(b)=0$ and
$$
 (\Omega_{\rm shell}^2)'(b^-)=4(6q/b^3+6q^2/b^7)>0 .
$$
With positive frequencies choose a smooth displacement amplitude $A$ supported in a small matter interval there where $\Omega'_{\rm shell}\ne0$. Then $\xi=A(r)\cos(\Omega_{\rm shell}(r)T)$ stays bounded while its derivative contains $-T A\Omega'_{\rm shell}\sin(\Omega_{\rm shell}T)$. At fixed $M$, the Lagrangian density perturbation is $\Delta\rho/\rho=-3\xi/r-\xi'$. Its linearized $L^2(dr)$ norm grows proportionally to $T$ for nonzero $A$, by changing variables to frequency and averaging the squared sine. This limits any uniform density-stability claim. This linear calculation alone cannot establish nonlinear crossing.

## A finite-time obstruction in the isolated cluster model

Phase mixing can be made nonlinear **if the spherical cloud is continued indefinitely with a static vacuum exterior**. Suppose $q>0$, the equilibrium is smooth, the outer edge $b$ is tapered and $\Omega_{\rm shell}^2>0$ throughout the matter closure. There are arbitrarily small smooth radial kicks for which no smooth, ordered shell solution with a single radial velocity at each radius persists for all future time. This argument removes the moving dust and the angular source. The breakdown time can be far beyond the experiment.

Choose a compact interval of positive density near $b$ where $\Omega_{\rm shell}'>0$. At $T=0$ prescribe $Y=r$, $U=\epsilon u(r)$ with $u$ a smooth nonnegative bump inside that interval, retaining $M,L$. Take $W=F+U^2$, so the initial radial metric follows from $W$ and $\mathcal E^2$ changes only at order $\epsilon^2$. The radial mass constraint keeps the initial density fixed, $\nu'=v^2Y'/Y$ fixes the lapse from the outer edge and the mixed equation fixes the initial radial metric velocity. Leave both edges at rest on their equilibrium branches.

While shells stay ordered, let $\tau(T,r)$ be shell proper time measured from the initial slice. Around a label with $u>0$ each exact shell orbit has the form
$$
 Y=Z(\phi,r),\qquad \phi=\omega(r)\tau(T,r),
$$
where $Z$ is periodic in $\phi$ with period $2\pi$ and $\omega$ is a **proper-time** frequency. To see smooth dependence on label and kick size, rescale displacement to $(Y-r)/\epsilon$ in the acceleration equation. Its right side extends smoothly to zero kick by Taylor expansion, giving a harmonic oscillator with initial velocity $u$ and frequency $\omega_0=2\sqrt{S/F}$. The return of the rescaled displacement to zero with positive velocity is transverse. The implicit function theorem gives a smooth return period and the energy integral restores the initial velocity there. Hence locally $\omega\to\omega_0$ and $Z\to r$ with first derivatives in label as $\epsilon\to0^+$.

A variation at equal proper time would miss the coupling through the dynamical lapse. Instead differentiate at fixed $T$. Put $g=v^2/Y$, $A=\sqrt{1+L/Y^2}$ and $\eta=\partial_r\tau+\tau\,\omega'/\omega$. Then
$$
 Y'=Z_r|_\phi+U\eta,\quad D_T(\partial_r\tau)=\nu'=gY',\quad
 D_T A=-AgU,\quad
 D_T(A\eta)=A\left(g Z_r|_\phi+\frac{\omega'}{\omega}\right) .
$$
At zero kick the last right side equals
$A(\nu'+\omega_0'/\omega_0)=A\Omega_{\rm shell}'/\Omega_{\rm shell}>0$.
By smoothness and phase periodicity it stays uniformly positive at the chosen label for sufficiently small positive kick. Since $A$ is bounded above and below, $\eta$ grows at least linearly in $\tau$. On successive returns to any fixed inward phase, $U$ has the same strictly negative value and $Z_r|_\phi$ stays bounded. Thus $Y'$ must reach zero in finite proper time if regular evolution lasts that long.

There is no lapse freeze under the hypothesized smooth ordering. Integrating $0\le\nu'\le Y'/Y$ gives $N(T,r)\ge N(b)Y(T,r)/b$, with $N(b)=\sqrt{F(b,q)}$ and the chosen orbit bounded away from zero. Finite proper time therefore corresponds to finite $T$. At $Y'=0$ with $M'>0$ the density formula becomes singular. Either the ordered solution breaks down earlier or it encounters shell crossing. This reasoning stops there. A continuation with multiple radial streams would require a different closure and generally nonzero radial pressure.


## Reproducible controls

Run `../../.venv/bin/python -B check_static_cloud.py` here. [Cloud](static_cloud.py) interpolates $r^3\rho$ by a shape-preserving cubic and integrates that polynomial for $M$. An optional `total_mass` rescales the profile. The solver assumes $q<H(a)$, uses 12-point Gauss quadrature per piece by default, computes small delays with `expm1` and inverts travel by Newton iteration. `linear_delay` integrates the first variation after swapping the integration order. Accuracy far closer to a horizon needs separate checks.

As a sensitivity example, take $P=10t^3-15t^4+6t^5$ with $t=(r-4.67)/0.02$ clipped to $[0,1]$. For $r_1=4.67$, $r_2=4.695$, $D'(0)\simeq1.72982925\times10^{-6}$. At $q=9$, $N(0)\simeq0.990988657$ and $D\simeq1.58215782\times10^{-5}$. At $r=4.686$ the moving shell and test particle squared frequencies are about $-0.660$ and $150.04$ respectively.

An independent DOP853 integration from the collar uses analytic $P$, the original $\nu'$ equation and the null ray equation. The larger relative discrepancy in $N(a)$ and $D(9)$ was about $3.5\times10^{-9}$, $2.4\times10^{-10}$ and $8.3\times10^{-12}$ at 64, 128 and 256 interpolation intervals. Additional checks include profile ordering, the zero-mass limit, delays at $q=10^{-9}$ and ray inversion. These numerical comparisons are convergence diagnostics. The example profile is separate from the inferred cost of any particular switch.

There is a separate check of nonlinear phase drift near the outer edge. With the same profile scaled to $q=1$, at $r=4.6899$ take $u=1$, $u'=0$. Integrate $X=Y'$ and $V_1=U'$ directly in proper time using $D_T X=V_1+gXU$ and $D_T V_1=\partial_r(D_T U)+gX D_T U$, where $\partial_r$ acts at fixed $T$. On successive outward returns to $Y=r$, the phase identity predicts
$$
 \lim_{\epsilon\to0^+}\frac{X_{\rm next}-X_{\rm now}}{\epsilon}
 =\frac{2\pi}{\omega_0}\frac{\Omega_{\rm shell}'}{\Omega_{\rm shell}} .
$$
Inward returns give the opposite sign. The right side is about $0.49963345$. For kicks of $10^{-5}$ and $10^{-6}$ the two outward differences and the sign-reversed inward difference agree with it to within $10^{-5}$ relatively. This tests the drift over two periods. The argument for eventual breakdown uses the exact phase identity.
