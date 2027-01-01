# What a passing wave can miss

Two collisionless spheres can share the same static metric and pressures while the particles have [different velocity distributions](../../checkpoint_2026_12_30/phase/SPHERE.md). Can an incoming gravitational wave detect that difference? For a locally plane wave traveling at light speed, the **leading transverse stress contrast vanishes**. The particle motion cancels a change in the stress integral itself. A finite pulse width alone does nothing to lift the cancellation.

There are two other ways for the velocity information to appear. Preparing a deformation rate on a slice **in matter** produces a local signal from particles that move away from their initial positions. Preparing the particles themselves gives the [outgoing signal](FRONT.md). The same one-dimensional measure occurs in both experiments. Below we derive the plane limit, give a short-time interpretation with gravitational feedback and show what the measure determines.

## The two terms in the stress

Use unit particle mass, $c=8\pi G=1$ and signature $(-+++)$. Freeze the background at an interior event in a static orthonormal frame. Write $z$ for the radial spatial coordinate, $A,B=1,2$ for transverse indices, and define
$$
 p=P_z,\qquad w=P_1^2+P_2^2,\qquad W=\sqrt{1+p^2+w},\qquad v=p/W.
$$
Here $P_i$ are **covariant canonical momenta**. Take a homogeneous distribution $f(p,w)$, continuously differentiable with compact momentum support. In particular $|v|\le v_*<1$. Time reversal is unnecessary for the cancellation. The positive measure used throughout is
$$
 \int b(v)\,d\mu=\int b(p/W) f(p,w)\frac{w^2}{W^3}\,d^3P,\qquad d^3P=\pi\,dp\,dw
 \quad\text{after angular averaging}.
$$
Its mass is the tangential fourth moment $C$ in the [initial tidal experiment](../../checkpoint_2026_12_30/phase/AXIAL.md).

Prescribe a small trace-free perturbation $h_{AB}(t,z)$ of the transverse metric, with other components zero. This is a frozen **kinetic** calculation. A nonzero equilibrium gas on flat spacetime would itself violate the background Einstein equation. We do not use the resulting stress as a dispersion relation for a flat self-gravitating gas.

Denote the Hamiltonian perturbation by $H_1$, the distribution perturbation by $f_1$ and $D_v=\partial_t+v\partial_z$. At fixed $P$,
$$
 H_1=-\frac{P_CP_D h_{CD}}{2W},\qquad
 D_v f_1=\partial_z H_1\,\partial_p f .
$$
Indeed the Hamiltonian is $\sqrt{1+\gamma^{ij}P_iP_j}$ and the unperturbed distribution has no spatial gradients. The first variation of $1/\sqrt{\det\gamma}$ vanishes by tracelessness. Varying the distribution and the inverse Hamiltonian gives
$$
 \delta S_{AB}=\int P_AP_B\left(\frac{f_1}W+
             f\frac{P_CP_D h_{CD}}{2W^3}\right)d^3P. \tag{1}
$$
Averaging $P_AP_BP_CP_D h_{CD}$ over the momentum circle gives $w^2 h_{AB}/4$. Omitting $f_1$ would therefore predict $C h_{AB}/8$ for every wave.

For a wave proportional to $e^{i(kz-\omega t)}$ with no independent particle excitation,
$$
 f_1=\frac{k P_CP_D h_{CD}}{2W(\omega-kv)}\partial_p f.
$$
Use $\operatorname{Im}\omega>0$ for a retarded transform or take the nonresonant real limit. Integration by parts in $p$ uses
$$
 \frac1{W^3}-\partial_p\left(\frac{k}{W^2(\omega-kv)}\right)
 =\frac{\omega^2-k^2}{W^3(\omega-kv)^2}.
$$
Consequently the **covariant coordinate** response is
$$
 \boxed{\delta S_{AB}=\frac{h_{AB}}8\int
                 \frac{\omega^2-k^2}{(\omega-kv)^2}\,d\mu(v).} \tag{2}
$$

For $h_{AB}=h_{AB}(t-\sigma z)$, $\sigma=\pm1$, switched on from zero along past particle trajectories, the solution is directly
$f_1=\sigma P_CP_D h_{CD}\partial_p f/[2(W-\sigma p)]$.
Since $\partial_p[\sigma/(W(W-\sigma p))]=W^{-3}$, (1) vanishes for **any** such profile. This proof requires no monochromatic approximation or prescription at zero frequency.

Let $P_t$ be the pressure per transverse direction. The mixed or orthonormal response equals (1) minus $P_t h_{AB}$, since parallel axes of observers initially at rest are $I-h/2$ in the transverse plane at linear order. Raising both indices subtracts $2P_t h_{AB}$. Thus a single gas can have a nonzero physical stress perturbation even on the light cone. The terms depending only on pressure cancel between stress-matched gases driven by the same metric.

The frequency-domain structure has a direct precedent. See Garg and Dodin, [arXiv:2005.01256v2](https://arxiv.org/pdf/2005.01256v2), equations (119)–(124), and [arXiv:2204.09095v1](https://arxiv.org/pdf/2204.09095v1), equations (67), (69)–(72) and (75). In the latter conventions, contraction of $2D^{\rm m}$ with this transverse $h$ gives the two-index-raised response. The $Q$ term contributes $-2P_t h$ and the terms with a transverse factor of the wave covector vanish. Equation (2) is the corresponding covariant projection. A transverse plane perturbation describes the leading physical polarization in a local short-wavelength limit. Curvature, gradients, gauge completion, boundaries and diffraction enter the full problem. In particular the cancellation proves no equality of complete exterior scattering records.

## A source and a finite preparation

For vanishing past data the equivalent causal identity is
$$
 \delta S_{AB}=\frac18\int d\mu(v)\int_0^\infty s
  (\partial_t^2-\partial_z^2)h_{AB}(t-s,z-vs)\,ds . \tag{3}
$$
The inner operator inverts $D_v$ twice on the indicated source. This follows from (2) or by substituting the retarded integral for $f_1$ in (1) and differentiating the shifted argument in the momentum integration by parts. Independent incoming particle data add their freely transported stress.

For example, suppress the polarization and take a prescribed $h=A(z)B((t-z)/\ell)$ with $B$ smooth of compact support and $A$ smooth with bounded first two derivatives. For bounded $U=(t-z)/\ell$,
$$
 \delta S=\frac{\ell A'(z)}4
    \int\frac{d\mu(v)}{(1-v)^2}\int_{-\infty}^{U}B(u)\,du+O(\ell^2).
$$
In (3) the source is $2A' B'/\ell-A'' B$. Put $s=\ell a$ and integrate $a B'(U-(1-v)a)$ by parts. The velocity gap gives a uniform upper bound on relevant $a$. This correction comes from spatial modulation of the prescribed field. In a curved sphere other corrections can be of the same order, so this term alone cannot predict a return.

A different effect survives in the leading response if we set $h(0,z)=0$, $\partial_t h(0,z)=e\cos(kz)$ and $f_1(0)=0$, with $e$ a constant transverse trace-free tensor. For $t>0$ take $h=e\sin(kt)\cos(kz)/k$. Its extension by zero to $t<0$ has source $e\delta(t)\cos(kz)$ in (3). Hence
$$
 \delta S_{AB}=\frac{t e_{AB}}8\int\cos(k(z-vt))\,d\mu(v). \tag{4}
$$
Although the field for positive time is a sum of traveling waves, the associated particle data of those waves taken separately need not add to zero on the initial slice. Formula (4) retains this difference. Its slope at zero agrees with the earlier result for $K=-\dot h/2$.

## A local limit with gravitational feedback

Equation (4) also gives a limit of **linearized Einstein–Vlasov** measurements inside a smooth static sphere. Here the experiment uses a family of prepared slices and a local array. It requires neither a transmitter in vacuum nor a flat equilibrium. We assume regular linearized solutions in a neighborhood of the event with compact momentum support, a smooth background metric, continuously differentiable equilibrium distribution and bounded coefficients there. Take the linear variation at zero amplitude first.

Choose an interior radius $r_0>0$ in positive density. Use spatial proper radius $s$, let $s_0=s(r_0)$, and use the [constraint-satisfying axial pattern](../../checkpoint_2026_12_30/phase/AXIAL.md). For $\ell>0$ put
$$
 L_\ell=-\ell\chi(s)\sin((s-s_0)/\ell),\quad
 k_{sa}=L_\ell X_a,\quad
 k_{ab}=\frac{r^2}2(L_\ell'+2r'L_\ell/r) X_{ab},\quad k_{ss}=0 .
$$
Here $X_{ab}=\nabla_{(a}X_{b)}$ on the unit sphere, $X_\phi=\sin^2\theta\cos\theta$, $X_\theta=0$ and $\chi$ equals one locally with compact support in matter. The variation of extrinsic curvature is $k$. Initial metric and distribution variations vanish. The earlier density compensation is quadratic in amplitude. Choose a point where the unit-sphere tensor has nonzero orthonormal component $e_{12}=X_{\theta\phi}/\sin\theta=-\sin^2\theta/2$.

Use geodesics initially normal to the slice with parallel axes. Label them by initial spatial normal coordinates $\ell Z$ centered at that point with $Z_3$ radial. At their proper time $\ell T$, compare the linear variations of the **spacetime Ricci** entry $R_{\hat1\hat2}$ in two equilibria with identical background metric and stress. With $\Delta$ denoting the difference, the limit is
$$
 \boxed{\frac{\Delta\delta R_{\hat1\hat2}(\ell T,\ell Z)}{\ell}
  \longrightarrow \frac{T e_{12}}8\int \cos(Z_3-vT)\,d\Delta\mu_{r_0}(v).} \tag{5}
$$
Convergence here is in local spatial $L^2$ on bounded scaled time intervals. Thus one can average over a fixed small region in $Z$ using a smooth weight with nonzero cosine projection. This requires local Ricci information, for example from a full curvature array. A single component of relative acceleration does not generally supply it.

**Justification.** Use Gaussian coordinates of the background and impose the linear relative harmonic gauge $\nabla^\alpha(h_{\alpha\beta}-g_{\alpha\beta}\operatorname{tr}_g h/2)=0$ on the variation. Set the initial lapse and shift variations to zero. The gauge gives zero initial derivatives of $h_{0\alpha}$ since $k$ has zero trace. In scaled coordinates $(T,Z)$ put $H=h/\ell$ and $G=f_1/\ell$. Then $H(0)=G(0)=0$ and $\partial_T H_{AB}(0)\to e_{AB}\cos Z_3$ locally uniformly. Other initial derivatives tend to zero. Indeed $s-s_0=\ell Z_3+O(\ell^2)$ and $L_\ell=O(\ell)$.

The gauge-reduced metric equation has wave principal part. Its lower terms are smooth coefficient multiples of $\nabla h$, $h$ and momentum integrals of $f_1$, by the linearized Ricci formula and the algebraic stress integral. In the equation for $H$, first derivative terms thus carry $\ell$ and zeroth order and matter terms carry $\ell^2$. In the transport equation for $G$, spatial streaming tends to $P/W$, background momentum drift carries $\ell$, and the source has the form $A_\ell\partial H+\ell B_\ell H$. This follows from varying the Hamiltonian Poisson bracket. The term with derivatives of $H$ comes from the spatial gradient of the varied Hamiltonian multiplying $\partial_P f$.

For clarity, restrict to a backward region with spatial balls shrinking faster than both characteristic speeds in scaled coordinates. Let $E$ be the spatial $H^1\times L^2$ norm of $(H,\partial_T H)$ plus the spatial and momentum $L^2$ norm of $G$. Multiplication of the wave equation by $\partial_T H$ and transport by $G$ gives $E(T)\le c E(0)+c\int_0^T E(u)du$ uniformly for small $\ell$. Boundary fluxes are favorable, coefficient derivatives bounded and the momentum integrals bounded by Cauchy–Schwarz on common compact support. The same wave estimate after subtracting the smooth flat solution $e\sin T\cos Z_3$ gives convergence in wave energy. Its residual tends to zero by coefficient convergence and the uniform bound on $E$. In transport, the resulting sources converge in $L^2$. Background characteristic flows and their volume factors converge uniformly on compact sets to straight streaming. Applying the retarded integral first to continuous sources and then using the uniform transport estimate gives convergence of $G$ to the frozen solution. This step avoids differentiating $\partial_P f$ again.

The variations of the geodesic velocities and parallel frames divided by $\ell$ have the same limits for both preparations. Their linear equations integrate first derivatives of $H$ in scaled time along the **background** Gaussian lines, with remaining terms vanishing in the limit. Time integration is bounded on the spatial $L^2$ arrays, and the position variations are $O(\ell^2)$ in that norm. The frame and displacement terms in the contrast therefore drop out since the background stress is common. In an orthonormal frame the off-diagonal Ricci entry equals the stress entry. Applying (1) and (4) to the limiting fields proves (5). This controls short intervals of length $O(\ell)$ only. There is no claim of uniform nonlinear evolution at fixed amplitude as $\ell$ tends to zero.

## What the velocity measure determines

Three ideal data sets each determine $\mu$ at a radius.

* Divide the scalar coefficient in (2) by $(1-\lambda^2)/8$, with $\lambda=k/\omega$ near zero. The coefficient of $\lambda^j$ is $(j+1)\int v^j d\mu$. Compact support makes the moment problem determinate. These data require prescribed disturbances away from the light cone.
* For time-even equilibria, (5) after calibration gives the cosine transform of the measure contrast. This is entire since velocities are bounded. Exact values on any open time interval suffice for uniqueness. Analytic continuation from noisy data can be very unstable.
* The calibrated [outgoing preparation](FRONT.md) gives $\int b\,d\mu$ for chosen signed weights. For even $\mu$, taking $b_j=v^{2j-1}(1+v)$ with $j\ge1$ makes the actual initial factor $(1-v)b_j$ odd. Initial tangential stress vanishes by parity, but the outgoing coefficient is $\int v^{2j}d\mu$. All these coefficients determine the even measure except for a possible atom at zero. A distribution function integrated against $d^3P$ has no such atom. Equivalently recover $v^2d\mu$ first. Dividing by $v^2$ is ill-conditioned near zero. See the [finite-degree result](INVERSE.md) for the separate question of how many preparations suffice.

**Direct recovery on an annulus.** Let $x=N^2=X(y)$, $y=r^2>0$ and use the static invariants $q=xW^2$, $J=yw$. Suppose $f=f(\sqrt q,J)$ is continuously differentiable with common upper cutoff $q\le Q$. Knowledge of $\mu_y$ for all radii in any open annulus determines $f$ on every open set of orbits crossing that annulus. No polynomial ansatz or data extending to the center are required.

Write $g_y(v)=d\mu_y/dv$. At fixed $w$, $dp/dv=W^3/(1+w)$. For $a=x/(1-v^2)$ this gives
$$
 g_y(v)=\pi\int_0^\infty\frac{w^2}{1+w}
        f(\sqrt{a(1+w)},yw)\,dw .
$$
Define, with $q=a(1+J/y)$ inside the integrals,
$$
 G_n(a,y)=\int_0^\infty J^2\left(\frac{J}{y+J}\right)^n
                         \frac{f(\sqrt q,J)}q\,dJ,
 \qquad G_0(a,y)=\frac{y^3}{\pi a}g_y(\sqrt{1-X(y)/a}).
$$
Data cover $X(y)<a<Q$. Differentiating under the integral at fixed $J$ uses
$y\partial_y q=-q J/(y+J)$ and $a\partial_a q=q$. Thus
$$
 (a\partial_a-n)G_{n+1}=-(y\partial_y+n)G_n,\qquad
 G_{n+1}(a,y)=a^n\int_a^Q (y\partial_y+n)G_n(u,y)\frac{du}{u^{n+1}} .
$$
The boundary term is zero at $Q$. Every required derivative is at fixed $u$, with the data at neighboring radii available locally because $a>X(y)$. Inductively the reconstructed functions equal the true continuously differentiable integrals. The identities do not require arbitrarily high pointwise derivatives of $f$.

For each $a,y$, these are all the moments of one measure in $J/(y+J)\in[0,1]$. Polynomials are dense in continuous functions there. The variable is strictly increasing in $J$, so this determines $J^2 f(\sqrt q,J)dJ/q$. Recover $f$ at positive $J$ and extend to accessible endpoints by continuity. Indeed $a=q/(1+J/y)>X(y)$ exactly when radial momentum is nonzero. This proof gives ideal uniqueness of the orbital population sampled in the annulus. It says nothing about orbits missing every observed radius. Repeated spatial differentiation, high moments and division by small weights may amplify errors substantially.

For $f(\sqrt q,J)=\sum_l J^l f_l(q)$ a simpler inversion follows. At fixed $a$, write $g_y/\pi$ as a polynomial in $y$ evaluated at $v=\sqrt{1-X(y)/a}$. Its coefficient $c_l(a)$ obeys
$$
 a^{l+2}c_l(a)=\int_a^Q(q-a)^{l+2} f_l(q)\frac{dq}{q}.
$$
Differentiating $l+3$ times recovers $(-1)^{l+3}(l+2)! f_l(a)/a$. This also checks the normalization of the general transform.

## Reproducible checks

[check_null.py](check_null.py) tests the integration-by-parts identity, both null signs, angular factors, index choices, odd probes, Jacobian and inverse recurrence. It checks fifteen successive integral reconstructions across three polynomial inputs. An independent quadrature compares the unintegrated $\partial_p f$ term and metric term with the speed integral, including direct integration of the Cauchy history. The local test function is $q^2(1+J+J^2)(2-q)_+^3$ at $x=5/4$, $y=3/4$. With 32 and 64 nodes per variable the largest discrepancy over six frequency ratios and four times was below $10^{-13}$ of the explicit metric coefficient. These numerical tests check the frozen formulas. They do not simulate a curved evolution or a vacuum detector.
