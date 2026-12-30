# What can grow in a cloud of circular particles?

Replacing tangential compression by geodesic motion changes how an angular disturbance propagates. On a **prescribed** AdS background, every linearized particle displacement about these circular orbits returns after $2\pi$ in collar time. This excludes the free, rapidly growing angular mode of the [compressed fluid](../../checkpoint_2026_12_28/response/RELAXATION.md) for these displacement data. There is still a driven response and a collisionless cloud can remember an angular disturbance indefinitely.

## Stationary measure

Set the curvature radius to one. In the [static spherical solution](../../checkpoint_2026_12_18/budget/STATIC.md) take a continuous cloud smooth inside its layer on $0<a\le r\le b$ with

$$
 ds^2=-N^2dT^2+dr^2/F+r^2\gamma,\quad f=1+r^2,\quad
 F=f-M/r^2,\quad N=e^{-\beta}\sqrt F,\quad \nu=\log N,
$$
$$
 M'=\tfrac23\kappa_5^2r^3\rho,\quad
 \beta'=-M'/(2r^2 F),\quad \nu'=(r+M/r^3)/F,\quad
 M(a)=0,\quad \beta(b)=0 .
$$

Here $\gamma$ is the unit three-sphere metric. Use unit rest mass and canonical radial and angular momenta $p,\pi$. Put $j=|\pi|_\gamma$ and $n=\pi^\sharp/j$ at $y\in S^3\subset\mathbb R^4$. The future mass shell gives the time Hamiltonian

$$
 \mathcal H=-p_T=N\sqrt{1+Fp^2+j^2/r^2}.
$$

At $p=0$, solving $\mathcal H_r=0$ at fixed $j$ gives
$$
 w=r\nu',\quad j_c^2=\frac{r^2w}{1-w}=\frac{r^4+M}{1-2M/r^2},\quad
 E=\sqrt{1+j_c^2/r^2},\quad \Omega=\mathcal H_j=\frac{N j_c}{r^2 E}.
$$
Use $j_c>0$ and $0<w<1$ (so $2M<r^2$). The pair $(y,n)$ rotates at rate $\Omega$ in its plane. The particle number measure supported on these circles,
$$
 dP=\frac{\rho}{E}\frac{r^3\,dr}{\sqrt F}\,d\Omega_3(y)\frac{d\Omega_2(n)}{4\pi},
$$
is invariant since the uniform frame measure is rotation invariant. The static frame sees particle energy $E$, zero flux, zero radial pressure and tangential pressures $\rho w/3$ by averaging $n_i n_j$. Thus this singular momentum measure solves stationary transport and supplies the spherical stress. At $M=0$ below use a **probe** profile or the measure per unit small cloud amplitude. The exactly empty self-gravitating solution has zero particle number.

## Tangent and impulse response

Use dots for $T$ derivatives. Write $\delta y=n\,\delta\theta+u$, $\delta n=-y\,\delta\theta+v$ with $u,v$ in the fixed orthogonal two-plane. On a circle define

$$
 D=\mathcal H_{pp}=NF/E,\quad K=\mathcal H_{rr},\quad
 B_*=\mathcal H_{rj}=2\Omega(\nu'-1/r),\quad L=\mathcal H_{jj}=N/(r^2 E^3).
$$

Consider an added first-order Hamiltonian $h(T,r,p,j,y)$ independent of the direction $n$. Take partial derivatives at independent phase coordinates, then evaluate them on the unperturbed trajectory. Define $\partial_n h=n\cdot\nabla_\gamma h$ and project the remaining angular gradient onto the transverse plane. Hamilton's equations give $\dot{\delta p}=-K\delta r-B_*\delta j-h_r$, $\dot{\delta\theta}=B_*\delta r+L\delta j+h_j$. For $K>0$ use the canonical shear

$$
 d=-B_*/K=1/j_c',\quad G=L-B_*^2/K=\Omega'/j_c',\quad
 Q=\delta r-d\,\delta j,\qquad \Theta=\delta\theta-d\,\delta p .
$$

The derivative identities follow by differentiating $\mathcal H_r(r,0,j_c(r))=0$ and $\mathcal H_j(r,0,j_c(r))=\Omega(r)$. Then

$$
 \binom{\dot Q}{\dot{\delta p}}=
 \begin{pmatrix}0&D\\-K&0\end{pmatrix}\binom{Q}{\delta p}+
 \binom{h_p+d\,\partial_n h}{-h_r},\qquad
 \binom{\dot\Theta}{\dot{\delta j}}=
 \begin{pmatrix}0&G\\0&0\end{pmatrix}\binom{\Theta}{\delta j}+
 \binom{h_j+d\,h_r}{-\partial_n h},
$$
$$
 \dot u=\Omega v,\qquad \dot v=-\Omega u-\nabla_\perp h/j_c .
$$

In particular the transverse deflection is the force on the angular momentum divided by its magnitude. The retarded response to a unit time impulse is each displayed source column multiplied at lag $\tau\ge0$ by its corresponding matrix below, with $\kappa^2=DK$ and transverse source $(0,-\nabla_\perp h/j_c)$ per component.

$$
 \begin{pmatrix}
 \cos\kappa\tau&D\sin(\kappa\tau)/\kappa\\
 -K\sin(\kappa\tau)/\kappa&\cos\kappa\tau
 \end{pmatrix},\quad
 \begin{pmatrix}1&G\tau\\0&1\end{pmatrix},\quad
 \begin{pmatrix}\cos\Omega\tau&\sin\Omega\tau\\-\sin\Omega\tau&\cos\Omega\tau\end{pmatrix}.
$$

Integrate in source time for a general drive. With $h=0$ these are also the free initial-data propagators. Pure AdS gives $j_c=r^2$, $\Omega=1$, $D=f$, $K=4/f$, $d=1/(2r)$ and $G=0$. Both the reference frame and the full tangent return after $2\pi$.

For a metric variation at fixed spatial momenta the mass shell gives $h=-\delta g_{\alpha\beta}U^\alpha U^\beta/(2U^T)$ with $U$ the particle five-velocity. In AdS set $(\delta g_{TT},\delta g_{Tr},\delta g_{rr},\delta g_{ij})=(-2fA,B,2C/f,2r^2 H\gamma_{ij})Y$. Thus
$$
 h=\left[A\mathcal H-f B p-\frac{f}{\mathcal H}\left(f p^2 C+\frac{j^2}{r^2}H\right)\right]Y .
$$
On the circle the amplitudes multiplying $Y$ in $(h,h_p,h_r,h_j)$ are
$$
 \left(fA-r^2H,\ -fB,\ f A_r-r^2H_r+2rH/f,\ A-(2-r^2/f)H\right).
$$
In particular substituting $j=r^2$ before differentiation would change the radial force.

## What the stability bound controls

Let $\Phi_T$ be the free phase flow on the circular support. Perturb number weights by a signed measure $\sigma$ there and displace phase points by an integrable tangent field $\eta_0$. For a smooth test function $\psi$ the first variation pairs as
$$
 \int\psi(\Phi_T z)\,d\sigma(z)+
 \int d\psi_{\Phi_T z}[D\Phi_T(z)\eta_0(z)]\,dP(z).
$$
On a compact annulus with uniformly positive $K$ and $0<w<1$, the matrices and changes of coordinates bound this by
$$
 C_0\|\psi\|_{C^1}
 \left[\|\sigma\|_{\rm TV}+(1+|T|\sup|G|)\|\eta_0\|_{L^1(dP)}\right].
$$
This estimate is uniform in angular mode for fixed input norms. In AdS the drift vanishes and the variation itself is periodic in this weak sense. A harmonic test with growing derivatives can cost powers of its degree. The estimate gives no control on unsmoothed density gradients or resonantly forced growth. The spherical solution may be exact while these **perturbations hold the metric fixed**. Closing the angular Einstein equations with the perturbed stress could alter the spectrum.

At finite cloud mass, direct differentiation gives the [test-particle frequency](../../checkpoint_2026_12_18/budget/STATIC.md) and the angular drift,

$$
 \kappa^2=e^{-2\beta}\left[4(1-3M/r^2-M^2/r^6)+(1+2r^2)M'/r^3\right],
$$
$$
 \Omega^2=e^{-2\beta}(1+M/r^4),\qquad
 (\Omega^2)'=e^{-2\beta}\left[\frac{(1+2r^2)M'}{Fr^4}-\frac{4M}{r^5}\right].
$$

For a tapered nonempty cloud $\Omega^2(b)>\Omega^2(a)$ yet $(\Omega^2)'(b)<0$. A shear-free frequency throughout the layer is therefore impossible. Negative $K$ gives a hyperbolic radial block even with $\delta j=0$. At zero $K$ use the original equations, where a radial kick at fixed $j$ gives linear growth. For a **self-gravitating comoving spherical shell** the term proportional to $M'$ in $\kappa^2$ drops out because the enclosed mass moves with the shell. The previous spherical calculation also shows how phase mixing can destroy shell order.

## Independent scalar test and transverse average

Perturb only the number weights by a scalar harmonic $Y_\ell(y)$, leaving all velocities unchanged. At fixed $r$ the relative energy density perturbation is $Y_\ell(y)C_\ell(\Omega T)$. Indeed, trace a great circle backwards from $y$ through angle $\alpha=\Omega T$ and average over its uniform directions. The sphere mean satisfies $C''+2\cot\alpha\, C'+\ell(\ell+2)C=0$ by the polar Laplacian on $S^3$, with $C(0)=1$, $C'(0)=0$. Hence

$$
 C_\ell(\alpha)=\frac{\sin((\ell+1)\alpha)}{(\ell+1)\sin\alpha}
 =\frac1{\ell+1}\sum_{m=-\ell,-\ell+2,\ldots,\ell}e^{im\alpha}
 =P_\ell(\cos\alpha).
$$

Use continuity at multiples of $\pi$. This exact free solution has $|C_\ell|\le1$. For an integrable radial weight, if $\Omega'$ has only finitely many zeros, the change of variable on each monotone piece and the Riemann–Lebesgue lemma remove every nonzero temporal frequency in the long-time radial average at fixed $\ell$. For even $\ell$ a fraction $1/(\ell+1)$ of the initial average remains. For odd $\ell$ it vanishes. A constant-frequency interval can preserve additional oscillations. In particular, taking zero mass first restores recurrence.

For example, the [narrow profiles](../../checkpoint_2026_12_28/response/NUMERICS.md) specify $M'$ by a polynomial in $\arctan r$ times the coordinate Jacobian on the layer. For nonzero mass small enough for circular orbits, $\Omega'$ has a real analytic continuation from the interior through each endpoint, since $F$ stays positive. Its value at the outer edge excludes identically zero, so it has only finitely many zeros. The same argument applies to any nonempty mixture of these profiles.

**Return after many periods.** Write $M=qP$ with $P(b)=1$. On the compact annulus the clock integral and square root give the uniform expansion
$$
 \Omega(r)=1+q\,\omega(r)+O(q^2),\qquad
 \omega(r)=\frac{P(r)}{2r^4}-\int_r^b\frac{P'(s)}{2s^2(1+s^2)}\,ds.
$$
Sample the relative density every $2\pi$ in the prescribed static metric. As $q\downarrow0$, $N_{\rm cyc}\to\infty$ with $2\pi qN_{\rm cyc}\to t$ fixed,
$$
 C_\ell(2\pi N_{\rm cyc}\,\Omega(r))\longrightarrow C_\ell(t\,\omega(r)).
$$
Indeed the error is at most $\ell$ times the phase error after subtracting the integer periods, by the finite Fourier sum. This shows where the first-order clock correction matters to a free angular pattern. For fixed positive degree and nonzero detuning the return changes on the inverse-mass time scale. The inner edge has $\omega(a)<0$ and the outer edge has $\omega(b)>0$, so some radius has zero first-order detuning. For these analytic profiles the limiting function can itself be radially averaged at large $t$ by the same argument. This extrapolation assumes continued free transport in a prescribed geometry beyond the short measurement window.

Normalize $Y$ to unit mean square. Averaging $\overline{Y(Ry)}Y(Rz)$ over rotations $R$ gives $P_\ell(y\cdot z)$ by the same mean formula. For a common unit vector $e$ perpendicular to the circle plane, the first derivatives of $y\cdot z$ along $e$ at either endpoint vanish and its mixed derivative is one. Differentiate the rotated kernel in both variables and sum over two such vectors. With $y\cdot z=\cos\alpha$ this yields
$$
 \left\langle\overline{\nabla_\perp Y(y)}\cdot\nabla_\perp Y(z)\right\rangle
 =2P_\ell'(\cos\alpha)=-2 C_\ell'(\alpha)/\sin\alpha .
$$
The brackets rotate the frame as well as both points. The apparent poles are removable. Convolving the transverse impulse with this identity cancels the sine denominator. In pure AdS the resulting displacement paired with the test gradient has kernel $2C_\ell'(\tau)/r^2$ multiplying the earlier drive amplitude.

These calculations supply free propagation and the driven displacement. They do not by themselves generate the [programmed radial stress](../../checkpoint_2026_12_15/incident/KINETIC.md) or replace the stress variation at fixed particle coordinates. The [tensor calculation](../../checkpoint_2026_12_18/medium/STREAMS.md) illustrates the need to include both instantaneous response and memory. See [exact checks](check_stability.py).
