# An analytic neighborhood of a local bounce

**Can density and metric perturbations satisfying the wall equations actually occur in a five-dimensional vacuum?** For a class of analytic data they can, at least near the receiving shell. The material starts with zero expansion. A small density variation with a large second derivative can reverse the sign of the **proper derivative** of expansion at a point. Both total volumes defined below retain strict local minima at the initial time.

This calculation starts with data **at the turn**. It leaves the incoming gravitational field free. It does not construct a perturbation of the original launch or a solution extending to the donor. A local material bounce means that the expansion $\theta=\nabla_a U^a$ of the material velocity passes through zero with $\mathcal D\theta>0$, where $\mathcal D=U^a\nabla_a$. This gives a local minimum of the comoving infinitesimal volume. A reversal of the proper derivative of expansion at one point need not remove a minimum of the total volume.

## Building wall data

Use the isotropic material and canonical scalar of [the matter calculation](MATERIAL.md) including the [internal oscillators](../../checkpoint_2026_12_13/bath/ACTION.md). Take finitely many modes. Work strictly after the shoulder, where $\phi>0.00123$, the potential is quadratic, $g=\sqrt 8$, writing and transfer rates vanish and there is no external flux. The background at the [first turn](../../checkpoint_2026_12_13/bath/TURN.md) is inside this branch. Use the count density $n>0$, material energy $R>0$, a common material velocity and the advected combination $X^2/2+d+r_0$ of the residual store and radiation labels. Here $X$ decays at rate 0.01 and $d$ receives the lost energy. The equations in these variables are analytic even if the earlier switches were only finitely differentiable.

Write $q$ for the induced metric, $\gamma$ for the unit round three-sphere metric, and $S^a{}_b=-\delta^a_b+T^a{}_b$ for total surface stress in tension units. Set $S=S^a{}_a$. Use the [inward normal and junction normalization](../../checkpoint_2026_12_14/tensor/JUNCTION.md) and put
$$
 K^a{}_b=-3(S^a{}_b-S\delta^a_b/3),\qquad k=K^a{}_a.
$$
The two requirements on the wall in a vacuum neighborhood are
$$
 {}^{(4)}\!R(q)=-12+k^2-\operatorname{tr}(K^2),\qquad
 \nabla_a S^a{}_b=0 . \tag{1}
$$
Use a restricted class of induced metrics
$$
 q=-N^2(t,x)\,dt^2+a(t)^2e^{-2\psi(t,x)}\gamma_{ij}dx^idx^j
$$
with $a$ the analytic homogeneous reference and $N>0$ any prescribed analytic lapse. This ansatz need not describe all nonspherical solutions at nonlinear order. The scalar curvature contains $-6\partial_t^2\psi/N^2$ and otherwise only lower time derivatives and spatial derivatives through order two, by the curvature decomposition in time slices. The stress is algebraic in matter states and first derivatives of the scalar. Equation (1) thus solves for $\psi_{tt}$ including at $H=0$.

For the local Cauchy–Kowalevski argument take as variables $\psi,\phi$, their time derivatives and all their first spatial derivatives, the three spatial velocity components, $n$, the material labels and the internal pairs. The scalar wave equation solves for $\phi_{tt}$ with nonzero coefficient $-1/N^2$. Evolve the spatial derivative variables by taking the spatial gradient of the time derivatives, so the gradient constraints propagate. At rest on a slice, normalization fixes $U^t=1/N$ and its first variation with respect to spatial velocity vanishes. The current and transport equations have time coefficient $1/N$, and the projected Euler block on $U_i$ has coefficient $4R/(3N)$. Pressure gradients are then spatial and the prescribed force uses first scalar derivatives. Invertibility persists near rest. The energy projection follows by differentiating the material energy and the scalar stress. Thus (1) and matter evolution reduce to an analytic first-order system in time with at most first spatial derivatives of these variables. Compatible analytic initial data give a local analytic wall solution.

## Extending into the bulk

[Dahia and Romero, Eqs. (14)–(22)](https://arxiv.org/pdf/gr-qc/0308056v2) describe analytic embedding and reflection for a thin brane with a cosmological constant. The following derivation fixes signs for the present conventions. Use Gaussian normal distance $z$ increasing into one copy. Write $ds_5^2=dz^2+q_{ab}(z,t,x)dx^adx^b$ and $E_{AB}=\operatorname{Ric}^{(5)}_{AB}+4g^{(5)}_{AB}$. The tangential equations $E_{ab}=0$ take the form
$$
 \partial_z q_{ab}=2K_{ab},\qquad
 \partial_z K^a{}_b={}^{(4)}\!R^a{}_b(q)+4\delta^a_b-kK^a{}_b .
$$
The first equation and Israel data supply metric and first normal derivative at $z=0$. The second isolates the second normal derivative of $q$ with at most second tangential derivatives. The analytic theorem applies again. Once $E_{ab}=0$, define
$$
 C=E_{zz}=-{}^{(4)}\!R-12+k^2-\operatorname{tr}(K^2),
 \qquad M_a=E_{za}=\nabla_b K^b{}_a-\nabla_a k .
$$
Both vanish on the wall by (1). The contracted Bianchi identity applied to $E_{AB}-g^{(5)}_{AB}C/2$ gives
$$
 \partial_z C=-2\nabla^a M_a-2k C,\qquad
 \partial_z M_a=\tfrac12\nabla_a C-kM_a.
$$
Analytic uniqueness gives zero throughout the neighborhood. Reflect $q(|z|,t,x)$ to realize the junction. The metric is analytic separately on each side, with a jump of normal derivative at the layer. Local charts on the compact initial sphere agree by uniqueness in the prescribed coordinates. This argument along a *spacelike* normal guarantees local analytic extension only. For example the flat wave equation with time-independent tangential profile $\cos(mx)$ admits normal dependence $\cosh(mz)$. Existence of an analytic extension supplies no uniform control of short wavelengths away from the wall.

The freedom in $N$ can carry physical information. At linear order let $N=1+A$, $\psi=\Psi$. For scalar modes of degree at least two and vanishing linear material anisotropic stress, the trace-free spatial part of the electric bulk Weyl tensor $C^{(5)}_{a z b z}$, with one index raised, is
$$
 \delta\mathcal E^i{}_j\big|_{\rm TF}
 =a^{-2}\left(D^iD_j-\delta^i_j\Delta/3\right)(A-\Psi).
$$
Here $D$ and $\Delta$ refer to $\gamma$. In the [intrinsic analysis](INTRINSIC.md), $W=-\mathcal E$ and $\Theta=\theta/3$. The displayed formula follows from the trace-free tangential Gauss equation since the intrinsic trace-free spatial Einstein tensor has the opposite sign and the Israel terms are isotropic to first order. With the same $\psi,\psi_t$ and proper material data on a slice, two different lapse profiles can therefore give different tidal stresses. A retarded solution with specified bulk initial data would have to determine this freedom.

## An exact sign test on an initially round slice

Let $a_b$ denote the homogeneous radius at the minimum. At that time take $\psi=\psi_t=0$, set $U$ to the unit future normal of the time slice, and keep $\phi,\mathcal D\phi$, all labels and internal pairs at their homogeneous values. Change the marker density to $n_b e^{3f(x)/4}$ with analytic $f$. Then $R=R_b e^f$. This initial profile is free in the local conserved-current system. It specifies new slice data without prescribing an earlier launch. The Weyl density must adjust. With $W$ as above, the vanishing time-slice extrinsic curvature gives $G^{(4)}_{UU}=3/a_b^2$, hence $W_{UU}=3/a_b^2-3e(2+e)$ at these data.

The time slice has zero second fundamental form in the wall. Thus the material expansion, shear and vorticity vanish initially. The spatial acceleration of the material is $\mathfrak a_i=-D_i f/4$ by the projected Euler equation, since the scalar has no spatial gradient. Its four-divergence equals the spatial divergence plus $\mathfrak a^2$, by differentiating $U\cdot\mathfrak a=0$. The contracted Gauss equation of the time slice gives $2\,{}^{(4)}\!R_{UU}=6/a_b^2-{}^{(4)}\!R$. With $e,p$ excluding tension, (1) gives $\,{}^{(4)}\!R/6=e-e^2-3p-3ep$ at these data. Raychaudhuri's equation now yields
$$
 \boxed{\frac{\mathcal D\theta}{3}
 =e-e^2-3p-3ep-\frac{1}{a_b^2}
 -\frac{\Delta f}{12a_b^2}+\frac{|Df|^2}{48a_b^2}} . \tag{2}
$$
This proper rate is independent of the initial lapse for these data. At $f=0$ it equals $\dot H_b$. Writing $\delta=R_b(e^f-1)$, the change of the first four terms on the right is exactly $-3(e_b+p_b)\delta-2\delta^2$ because $e=e_b+\delta$ and $p=p_b+\delta/3$.

Take $f=\varepsilon Q_\ell$, $0\le\varepsilon\le1$ with $L=\ell(\ell+2)$ and $\ell\ge2$. For angular distance $\chi$ from a pole, use
$$
 Q_\ell=-\frac{\sin((\ell+1)\chi)}{(\ell+1)\sin\chi}.
$$
This is a polynomial in $\cos\chi$, normalized to $-1$ at that pole. Its radial Laplacian gives $\Delta Q_\ell=-LQ_\ell$. Writing the ratio as the negative average of $\exp[i(\ell-2j)\chi]$, $j=0,\ldots,\ell$, gives $|Q_\ell|\le1$ and $|DQ_\ell|\le\ell$.

The [turn estimates](../../checkpoint_2026_12_13/bath/TURN.md) give $4.542<a_b<4.7$, $R_b<0.00051$, $0<e_b+p_b<0.00102$ and $0.00226<\dot H_b<0.0068$. The upper bound follows from $a_b^{-2}-2\mu/a_b^4$ and $\mu>9.391$. Since $|\delta|<0.00102$, equation (2) implies two sufficient tests.

* If $\varepsilon L\le1/2$, then $\mathcal D\theta/3>0.00023$ everywhere. Every material volume element has a strict local minimum on this slice.
* If $\varepsilon L\ge2$, then $\mathcal D\theta/3<-0.0007$ at the pole. There $Df=0$, $\Delta f=\varepsilon L$ and $-0.00051<\delta<0$. The material volume has a strict local maximum at that point.

Both sign tests can preserve the **total particle count** of the homogeneous slice. With angular average $\langle\cdot\rangle$ replace $f$ by
$$
 \widetilde f=f-\tfrac43\log\langle\exp(3f/4)\rangle .
$$
Then $\langle n\rangle=n_b$. Since $Q_\ell$ has zero mean, Jensen’s inequality bounds the subtracted constant between zero and $\varepsilon$. The spatial derivatives are unchanged, $\widetilde f\le1$, and the pole still has negative density contrast for positive $\varepsilon$. Thus the same bounds on $\delta$ apply. This does not match the entire initial mass and bulk data of the launch.

In particular $\varepsilon=2/L$ gives profiles tending to the homogeneous density even in $C^1$ while reversing the local sign. Second derivatives remain significant. No smallness of the full bulk perturbation, or physical validity of a continuum model down to arbitrarily short scales, follows from this construction.

## A local maximum can coexist with two total volume minima

Synchronize material clocks to $\tau=0$ on this initial sphere. Follow the flow for equal proper times $\tau$, keeping the spatial labels fixed. In these coordinates $U=\partial_\tau$ and the wall metric becomes
$$
 q=-d\tau^2+2\beta_i d\tau dx^i+h_{ij}dx^idx^j.
$$
Here $\beta_i=U_i$ vanishes initially and $\partial_\tau\beta_i=\mathfrak a_i$ because $q_{\tau\tau}=-1$. Two different totals are meaningful for small $|\tau|$.

* The slice volume $V(\tau)=\int\sqrt{\det h}\,d^3x$ measures a spacelike section traced out by equal readings of these clocks.
* The sum of local rest volumes $V_{\rm rest}(\tau)=\int d\mathcal N/n$ weights each material element by the inverse of its number density. The count $d\mathcal N=n\sqrt{\det(h+\beta\beta^t)}\,d^3x$ is conserved along that element, since $-\det q=\det(h+\beta\beta^t)$ and $U=\partial_\tau$.

The two totals coincide initially and have zero first derivatives. The logarithmic derivative of each rest volume element is $\theta$. Its ratio to the corresponding slice volume element is $\sqrt{1+h^{ij}\beta_i\beta_j}$ with second derivative $\mathfrak a^2$ initially. Therefore at zero, writing primes for proper time derivatives and $V_0$ for the initial volume,
$$
\begin{aligned}
 V_{\rm rest}''/V_0 &= \langle\mathcal D\theta\rangle,\\
 V''/V_0 &= \langle\mathcal D\theta-\mathfrak a^2\rangle
 =3\left\langle\dot H_b-3(e_b+p_b)\delta-2\delta^2\right\rangle
 >0.00676 .
\end{aligned}
$$
In (2) the squared gradient cancels against the acceleration square and the Laplacian integrates to zero on the closed sphere. The lower bound uses $|\delta|<0.00102$ for either count convention. Thus $V_{\rm rest}''\ge V''>0$ even when a material element at the pole has a negative local second derivative. Both results use synchronization on the stated initial sphere. They give no global evolution or statement about arbitrary slicings.

## Nearby analytic families

For fixed angular degree there is also persistence under small analytic changes of the slice data within this ansatz. In a jointly analytic finite-parameter family through the homogeneous solution or through a strict positive case above, local analytic evolution also depends analytically on those parameters. Along each nearby material worldline the zero of $\theta$ continues by the implicit function theorem, with positive proper derivative. Compactness gives a common sufficiently small parameter interval for the chosen family. The zeros need no longer be simultaneous. Neither the neighborhood in time nor the perturbation size is uniform over all spatial frequencies. These results concern the initial sign and local existence. Growth rates under evolution from a perturbed incoming pulse remain open.

[Symbolic and rational checks](check_bulk.py) verify the curvature identities and sign estimates, including a separate direct calculation for radial profiles with spatially varying lapse.
