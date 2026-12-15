# What data can evolve without a prescribed material drive?

Choose an analytic round or deformed three-sphere, analytic expansion data, and a finite number of oscillator pairs in the interior of the smooth branch. The scalar and the material then evolve locally under their own equations **given a choice of gravitational data**. Here we describe one such local construction. It allows negative initial expansion. It also gives a regular system when the expansion and its first derivative both vanish. We compute the first two proper derivatives there without solving for a turning time by division.

## The wall as a local evolution problem

Use unit anti-de Sitter radius, reflection at the wall and the [junction conventions](../scalar/INTRINSIC.md). No material or radiation enters after the initial slice. Stay on the branch $\phi>0.00123$ of the [material equations](../scalar/MATERIAL.md). In wall Gaussian time $t$ let
$$
 q=-dt^2+h_{ij}dx^idx^j,\qquad
 h=e^{2b(t,x)}\widehat h(t,x),\qquad
 L^i{}_j=\tfrac12 h^{ik}\partial_t h_{kj}=H\delta^i_j+S^i{}_j.
$$
Here $\widehat h$ is a specified positive metric with its volume form fixed in time. Hence $H=\partial_t b$, $S=\tfrac12\widehat h^{-1}\partial_t\widehat h$ has vanishing trace, and $L$ uses the expanding-positive convention. Setting $\widehat h$ equal to the unit round metric for all $t$ is sufficient for a conformally round evolution. Allowing $\widehat h$ to vary demonstrates where additional tidal data can enter. The initial values of $b,H$ are independent data. The choice of $\widehat h$ for a time interval restricts the local five-dimensional solutions under study.

Write $D$ for the connection of $h$, $\Delta=D_iD^i$, $\mathcal D=U^a\nabla_a$ along the future material velocity and $\nabla$ for the wall connection. The total stress $T$ excludes tension. Use its material-frame components $e,p,q_i=-T_{Ui},\Pi_{ij}$, with $p$ one third of the spatial trace and $\Pi$ the trace-free spatial part. The symbol $q_i$ for the flux is distinct from the metric $q$. The [exact trace condition](../memory/NONLINEAR.md) gives
$$
 \mathcal L=\tfrac16{}^{(4)}R=e-e^2-3p-3ep+3|q_i|^2-\tfrac32|\Pi|^2 .
$$
Writing $R_3={}^{(3)}R(h)$, the time-slice decomposition gives
$$
 {}^{(4)}R=R_3+2\partial_t\operatorname{tr}L+(\operatorname{tr}L)^2+\operatorname{tr}(L^2),
 \qquad
 \boxed{\partial_t H=\mathcal L-R_3/6-2H^2-\operatorname{tr}(S^2)/6 .}                 \tag{1}
$$
This controls the Gaussian normal expansion. The material expansion can differ.

Take the count density $n>0$, $c=n^{-1/3}$, $u=\mathcal D\phi$, $g=\sqrt8$, and oscillator positions $Q_j^{\rm osc}$ and momenta $\pi_j$ as in the [finite action](../../checkpoint_2026_12_13/bath/ACTION.md). Put
$$
 Y_j=\lambda_j G(\phi)-\Omega_j Q_j^{\rm osc},\quad G_\phi=g,\quad
 E=\tfrac12\sum_j(\pi_j^2+Y_j^2),\quad Q=X^2/2+d+r_0,\quad
 R=n^{4/3}(Q+E)>0,\quad F=-g n^{4/3}\sum_j\lambda_jY_j.
$$
The residual labels obey $\mathcal D X=-0.01X,\ \mathcal D d=0.01X^2,\ \mathcal D r_0=0$. Therefore $\mathcal D Q=0$. Only $Q$ affects the remaining equations. With the material rest projection $P_a{}^b=\delta_a^b+U_aU^b$, acceleration $\mathfrak a_a=\mathcal D U_a$ and $\Theta=\nabla_aU^a/3$, the equations reduce to
$$
\begin{aligned}
 \partial_t^2\phi &=\Delta\phi-3H\partial_t\phi+F-V_\phi,\\
 \mathcal D Q_j^{\rm osc}&=\pi_j/c,\qquad
 \mathcal D\pi_j=\Omega_jY_j/c,\\
 \mathcal D R+4R\Theta&=-Fu,\qquad
 4R\mathfrak a_a=P_a{}^b(3F\nabla_b\phi-\nabla_b R).
\end{aligned}                                                               \tag{2}
$$
One can evolve $R$ directly and recover $n=[R/(Q+E)]^{3/4}$. Indeed $\mathcal D E=g u\sum_j\lambda_j Y_j$ gives $\mathcal D n=-3n\Theta$. This choice avoids spatial derivatives of the oscillator coordinates in the Euler equation. The stress is the canonical scalar plus material with energy $R$ and pressure $R/3$. The two stress divergences are $-F\nabla_a\phi$ and $F\nabla_a\phi$, so the mixed junction constraint holds.

## Regularity of the chosen evolution

The conformal curvature formula
$$
 R_3=e^{-2b}\big(\widehat R_3-4\widehat\Delta b-2|\widehat D b|^2\big)
$$
shows that the principal spatial operator in the $b$ equation is $(2/3)h^{ij}\partial_i\partial_j b$. The scalar has operator $h^{ij}\partial_i\partial_j\phi$. For each wave variable introduce its time derivative $v$ and spatial differential $w_i$. The equations for them have principal terms $\partial_t v=\kappa h^{ij}\partial_i w_j$, $\partial_t w_i=\partial_i v$ with $\kappa=2/3,1$ respectively. The positive weight $\operatorname{diag}(1,\kappa h^{ij})$ symmetrizes each block. The spatial gradient constraints propagate directly from $\partial_t w_i=\partial_i v$. The speed $\sqrt{2/3}$ pertains to this chosen intrinsic trace evolution. It has no independent interpretation as a new bulk polarization.

In the fluid block at a state, take an orthonormal frame $e_A$ in $U^\perp$ and write a velocity variation as $\delta U=e_A v^A$. For a covector $\xi$, put $\nu=U^a\xi_a$, $k_A=e_A^a\xi_a$, $m=4R/3$. Divide the energy equation by $m$ and use the momentum equation as written in (2). The principal matrix on $(\delta R,v^A)$ is
$$
 B(\xi)=
 \begin{pmatrix}\nu/m& k_B\\ k_A&3m\nu\delta_{AB}\end{pmatrix}.
$$
It is positive for $\xi=dt$ because $\nu>0$ and $3\nu^2-|k|^2=2\nu^2-q^{-1}(\xi,\xi)>0$. The nontransport sound characteristics obey $\nu^2=|k|^2/3$. The calculation can use any smooth velocity coordinates, pulling back the displayed matrix by the velocity Jacobian to preserve symmetry. Derivatives of the metric and scalar in the fluid equations use the auxiliary wave variables. No off-diagonal principal derivatives remain. The labels and internal coordinates add transport equations with positive time coefficient $U^t$.

Thus the intrinsic equations in this prescribed metric class admit the local symmetric hyperbolic Cauchy theorem for smooth data, for instance the reduced first-order state in $H^s$ with integer $s\ge3$ on the compact three-sphere, smooth specified $\widehat h$, and initial state in a compact subset of the branch with $R,Q+E>0$ and timelike velocity. This gives local existence, uniqueness and continuous dependence for the wall in this class. Higher regularity is used for higher jets below. No uniform high-frequency estimate over all angular profiles or all oscillator sets follows. For analytic data and analytic $\widehat h$ the time matrix is invertible, so Cauchy–Kowalevski gives an analytic wall solution. Parameters entering jointly analytically can be added as independent variables with no parameter derivatives. Compactness provides a common small interval around any fixed admissible data along such a family.

## Compatibility of the current potentials

On this branch the effective material variables admit the reversible current description with the single advected label $Q$. One can reconstruct $X,d,r_0$ separately. This reduction does not derive their individual leakage laws from a reversible action. Let $\mu=R_n=4R/(3n)$ and let partial derivatives of $R$ hold the independent canonical variables fixed. Define
$$
 \alpha=d\ell+\beta\,dQ+\sum_j\pi_j\,dQ_j^{\rm osc},\qquad
 \mathcal D\beta=-R_Q/n,\qquad
 \mathcal D\ell=\mu-\sum_j\pi_j\mathcal D Q_j^{\rm osc}.
$$
Here $d$ on functions denotes exterior differentiation. For initially quiet oscillators $Y_j=\pi_j=0$ and $U$ initially normal to the slice, one may choose $\beta=0$ and $\ell$ constant on the slice even when $D_i\phi$ and $D_i Q$ vary. Then $\alpha=-\mu U^\flat$ there, including the time component by the transport equation for $\ell$.

This equality persists. With $\sigma=R_Q\,dQ+\sum_j(R_{\pi_j}\,d\pi_j+R_{Q_j^{\rm osc}}\,dQ_j^{\rm osc})$, Hamilton's equations give
$$
 \sigma(U)=0,\qquad \iota_U d\alpha=-\sigma/n.
$$
The differential of the pressure $n\mu-R$ is $n\,d\mu+F\,d\phi-\sigma$. Thus the Euler equation gives $\mu\mathfrak a+P\,d\mu=\sigma/n$. The left hand side equals $\iota_U d(\mu U^\flat)$. Since also $\iota_U(\alpha+\mu U^\flat)=0$, Cartan's identity gives $\mathcal L_U(\alpha+\mu U^\flat)=0$. For nonquiet data one must solve the spatial potential relation initially or include additional passive label pairs. Arbitrary nonquiet oscillator profiles need not have exact $\sum_j\pi_j\,dQ_j^{\rm osc}$ on the initial slice.

## Gravitational constraints and extension

Use the inward normal to one vacuum copy, $K=-3(T-q)+\operatorname{tr}(T-q)q$ for its wall extrinsic curvature and $W_{ab}=-C^{(5)}_{a z b z}$. At an initial slice with $U=\partial_t$, let $(\Pi^2)^i{}_j=\Pi^i{}_k\Pi^k{}_j$. The contracted wall Gauss equation fixes
$$
\begin{aligned}
 W_{UU}&=(R_3+6H^2-\operatorname{tr}S^2)/2-3e(2+e)+\tfrac92|\Pi|^2,\\
 W_{Ui}&=D_j S^j{}_i-2D_iH+6(1+e)q_i-9\Pi_{ij}q^j,\\
 W^i{}_j\big|_{\rm TF}
 &=\left[{}^{(3)}R^i{}_j+\partial_t S^i{}_j+3H S^i{}_j
 -(6-3e-9p)\Pi^i{}_j+9(\Pi^2)^i{}_j-9q^i q_j\right]_{\rm TF}.
\end{aligned}                                                               \tag{3}
$$
Indeed $K_{UU}=1-2e-3p,\ K_{Ui}=3q_i,\ K^i{}_j=-(1+e)\delta^i_j-3\Pi^i{}_j$. Insert these into $\,{}^{(4)}R_{ab}=-3q_{ab}+(\operatorname{tr}K)K_{ab}-K_{ac}K^c{}_b+W_{ab}$. Use $G^{(4)}_{tt}=(R_3+(\operatorname{tr}L)^2-\operatorname{tr}L^2)/2$, $R^{(4)}_{ti}=D_jL^j{}_i-D_i\operatorname{tr}L$ and $R^{(4)i}{}_j={}^{(3)}R^i{}_j+\partial_t L^i{}_j+3H L^i{}_j$. The spatial trace of $W$ is $W_{UU}$. In particular, agreeing on the initial matter stresses and on $h,L$ does not remove the dependence of tidal stress on $\partial_t S$.

The [analytic normal extension](../scalar/BULK.md) now applies. In Gaussian distance $z$ off the wall the tangential vacuum equations give $\partial_z q_{ab}=2K_{ab}$ and $\partial_z K^a{}_b={}^{(4)}R^a{}_b+4\delta^a_b-(\operatorname{tr}K)K^a{}_b$. The scalar and mixed constraints follow on $z=0$ from (1) and stress conservation. The contracted Bianchi identity propagates their zero data by analytic uniqueness. Reflection gives the opposite vacuum copy with the required jump. This establishes an analytic neighborhood on each side. The normal used here is spacelike. The smooth intrinsic Cauchy theorem above gives no corresponding smooth bulk theorem with data on this timelike wall. Incoming radiation, regularity away from the wall and matching to the falling donor remain additional conditions.

## Synchronized material clocks and two jets

Synchronize proper time $\tau=0$ on the initial slice and set $U=\partial_t$ there. Then $\Theta=H$, the shear is $S$, and vorticity vanishes on that slice. Raychaudhuri's identity or direct differentiation gives
$$
 \boxed{\mathcal D\Theta=\partial_t H+\tfrac13(D_i\mathfrak a^i+|\mathfrak a|^2),
 \qquad \mathfrak a_i=(3F D_i\phi-D_iR)/(4R).}                              \tag{4}
$$
For example $3\Theta=\partial_t U^t+3H U^t+D_i U^i$. Initially $U^i=0$, $\partial_t U^i=\mathfrak a^i$ and normalization gives $\partial_t U^t=0,\ \partial_t^2 U^t=|\mathfrak a|^2$. This derivation requires agreement with the normal **throughout the initial slice**.

Let $V_{\rm rest}$ be the sum of local rest volumes, and $V_{\rm slice}$ the volume of the spacelike section reached at equal proper times along the flow. Denote their common initial volume by $V_0$. Use primes below for proper-time derivatives and angle brackets for initial volume averages. At $\tau=0$,
$$
 \frac{V_{\rm rest}'}{V_0}=\frac{V_{\rm slice}'}{V_0}=3\langle H\rangle,\qquad
 \frac{V_{\rm slice}''}{V_0}
 =\left\langle 3\mathcal L-\tfrac12 R_3+3H^2-\tfrac12\operatorname{tr}S^2\right\rangle,\qquad
 \frac{V_{\rm rest}''}{V_0}=\frac{V_{\rm slice}''}{V_0}+\langle|\mathfrak a|^2\rangle.   \tag{5}
$$
The rest-volume logarithmic rate is $3\Theta$, so the second derivative includes $9H^2$. The divergence integrates to zero. In comoving proper time coordinates the material shift covector starts at zero with derivative $\mathfrak a_i$. The ratio of the rest to synchronized slice volume elements starts at one with first derivative zero and second derivative $|\mathfrak a|^2$, as in the [volume comparison](../scalar/BULK.md). If the acceleration vanishes throughout the initial slice the two total volumes differ by $O(\tau^4)$ for smooth data. Also $t=\tau+O(\tau^5)$ along each worldline in this case since $U^i=O(\tau^2)$. Equal proper time sections should generally be distinguished from Gaussian time sections after the initial instant.

For a second derivative of the local expansion impose $S=0$, $F=0$ and uniform $R$ over this whole slice. Then $\mathfrak a=0$, $U^i=\partial_t U^i=0$ there, and
$$
\begin{aligned}
 3\mathcal D^2\Theta&=3\partial_t^2H+D_i\partial_t^2U^i,\qquad
 \partial_t^2 U^i=D^iH+\frac{3\partial_t F}{4R}D^i\phi,\\
 \partial_t R_3&=-2H R_3-4\Delta H .
\end{aligned}
$$
To see the first line, differentiate the Gaussian divergence formula twice and use $U^t=1+O(t^4)$. Differentiate the full projected Euler equation at rest, where both $\partial_t U^i$ and the first derivative of the mixed time-space projection vanish. Then use $\partial_tR=-4RH$. The curvature derivative follows from $\partial_t h=2Hh$ on this slice. Thus
$$
 \boxed{\mathcal D^2\Theta=\partial_t\mathcal L+H R_3/3-4H\partial_t H
                 +\Delta H+\frac{D_i[(\partial_t F)D^i\phi]}{4R}.}             \tag{6}
$$
For quiet oscillators $\partial_t F=-g^2 n^{4/3}u\sum_j\lambda_j^2$. With $H=0$ everywhere only $\partial_t\mathcal L$ and the force divergence remain. This identity uses the stated initial conditions. Differentiating the first-jet identity (4) as if the flow were always normal could omit projection or clock terms in other cases.

For a family converging to a degenerate event, analyticity or sufficient joint smoothness controls Taylor remainders on compact rescaled time intervals **at fixed spectrum and spatial profile**. Existence of a turn then requires a sign or root argument for the leading rescaled expression. An implicit function argument dividing by $\mathcal D\Theta$ at a double zero is invalid.

[Symbolic checks](check_local.py) verify the projected curvature contractions, fluid symbol, volume rates, and second-jet coefficients including nonconstant initial $H$.
