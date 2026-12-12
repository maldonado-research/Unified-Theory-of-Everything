# The material current has its own kinetic test

The [wall action](../wave_capture/WALL.md) specifies a pressure in a homogeneous background. One way to make the wall's rest frame dynamical is to give the material a conserved current. In the minimal completion below, the same pressure contributes to the kinetic energy of transverse motions. A negative coefficient is a problem for this completion even if the spherical radius and the homogeneous field evolve smoothly.

## Current, fields and scope

Use the induced metric $\gamma_{ij}$ with signature $(-+++)$ on a fixed wall. Let three material labels map the wall to a material three-sphere with a fixed volume form. Its pullback is a closed three-form. Denote its dual **vector density** by $\mathcal J^i$ and set

$$
J^i=\frac{\mathcal J^i}{\sqrt{-\gamma}},\qquad
n=\sqrt{-\gamma_{ij}J^i J^j},\qquad
U^i=J^i/n,\qquad \mathcal D=U^i\nabla_i .
$$

Work on the future timelike branch $n>0$. Then $\nabla_i J^i=0$ identically and $\mathcal D n=-n\theta$, $\theta=\nabla_i U^i$. The identity map of the unit three-sphere gives $n=a^{-3}$ in the homogeneous metric $-d\tau^2+a^2d\Omega_3^2$.

The following Lagrangians multiply $\sqrt{-\gamma}$. At the internal endpoint set $w_0=w(\xi=0)$, $Y=\sqrt n\,w_0$, $B_{,\phi}=b$, $\beta=B-g$, $d=\beta+Y$ and $C=\beta+Y/2$. Take

$$
\begin{aligned}
\mathcal L_w&=\frac12\int d\xi\,[n^{2/3}(\mathcal D w)^2-n^{4/3}w_\xi^2],\\
\mathcal L_I&=(B+Y)\mathcal D A+(B+Y/2)\mathcal D Y+\theta g(A+Y).
\end{aligned}
$$

Use an independent canonical scalar with kinetic term $-\gamma^{ij}\partial_i\phi\,\partial_j\phi/2$. The drive endpoint $A$ is a scalar on the wall. Its lead has no extra dependence on the material labels in this test. There is no bare material energy, shear modulus, vorticity energy or derivative correction. The original choices have $g=g(\phi)$. We give the extension to smooth $g(n,\phi)$ as well. Derivatives at a piecewise smooth switch are taken on each smooth interval.

## Remove derivatives of the current before varying

For $g=g(\phi)$, integration by parts replaces $\theta g(A+Y)$ by $-g\,\mathcal D(A+Y)-g_{,\phi}(A+Y)\mathcal D\phi$. There is still a derivative of $n$ inside $\mathcal D Y$. Subtract the divergence $n\mathcal D F=\nabla_i(J^iF)$ with

$$
F=-\frac{\beta w_0}{\sqrt n}+\frac{w_0^2}{4}\log(n/n_{\rm ref})
$$

for any constant $n_{\rm ref}>0$. With compactly supported variations the interaction becomes $\sum_s K_s\mathcal D\Phi^s$ for $\Phi=(A,w_0,\phi)$, where

$$
\begin{aligned}
K_A&=\beta+Y,\\
K_w&=\sqrt n\,[2\beta+Y(1-\log(n/n_{\rm ref}))/2],\\
K_\phi&=(b-2g_{,\phi})Y-g_{,\phi}A .
\end{aligned}
$$

In particular no independent higher time derivative of the material labels remains.

A second derivation also covers $g(n,\phi)$. Without the first integration by parts, write $\mathcal L_I=\sum_s k_s\mathcal D\Phi^s+\Lambda\mathcal D n$ with

$$
k=(B+Y,\sqrt n(B+Y/2),0),\qquad
\Lambda=\frac{(B+Y/2)Y/2-g(A+Y)}{n}.
$$

Choose any local primitive $F_{,n}=\Lambda/n$ at fixed $\Phi$. Subtracting $n\mathcal D F$ gives $K_s=k_s-nF_{,s}$. The combinations that determine pressure are independent of the primitive,

$$
G_s=K_s-nK_{s,n}=k_s-nk_{s,n}+n\Lambda_{,s},\qquad
G=\big(C,\sqrt n C,\ bY/2-g_{,\phi}(A+Y)\big).
$$

For a density-dependent $g$ the partial derivative $g_{,\phi}$ holds $n$ fixed. Density derivatives enter the response to compression.

## Metric variation and pressure

Holding the labels fixed holds $\mathcal J^i$ fixed. Define $\Pi^{ij}=\gamma^{ij}+U^iU^j$. Variation with respect to the covariant metric gives

$$
\delta n=-\tfrac12 n\Pi^{ij}\delta\gamma_{ij},\qquad
\delta U^k=\tfrac12 U^k U^iU^j\delta\gamma_{ij}.
$$

For a Lagrangian whose metric dependence runs through $n$ and $\mathcal D\Phi$, its stress is $T^{ij}=\rho U^iU^j+p\Pi^{ij}$ with

$$
\rho=\sum_s(\mathcal D\Phi^s)\mathcal L_{,\mathcal D\Phi^s}-\mathcal L,
\qquad p=\mathcal L-n\mathcal L_{,n}.
$$

The sum includes the internal integral when needed. Thus

$$
\begin{aligned}
r_w&=\tfrac12\int d\xi\,[n^{2/3}(\mathcal D w)^2+n^{4/3}w_\xi^2],\qquad p_w=r_w/3,\\
\rho_I&=0,\qquad P=\sum_sG_s\mathcal D\Phi^s\\
&=C(\mathcal D A+\sqrt n\,\mathcal D w_0)+[bY/2-g_{,\phi}(A+Y)]\mathcal D\phi.
\end{aligned}
$$

This reproduces the homogeneous pressure because $\mathcal D A+\sqrt n\,\mathcal D w_0=2j-bu-3HC$. The canonical scalar has its separate stress. Its metric dependence is explicit and its action contains no material labels.

## Two checks on the transverse coefficient

First take a local orthonormal frame with homogeneous fields. Change the physical current velocity to $v$ at fixed $\mathcal J^0$ and fixed field histories. With $\Gamma=(1-v^2)^{-1/2}$, this sends $n\to n/\Gamma$ and $\mathcal D\Phi\to\Gamma\dot\Phi$. Hence the coefficient of $v^2/2$ in the Lagrangian is

$$
\sum_s\dot\Phi^s\mathcal L_{,\mathcal D\Phi^s}-n\mathcal L_{,n}
=\rho+p .
$$

This is a relative motion of material and fields. A coordinate boost of all fields would leave the action unchanged.

For an explicit perturbation, compose the identity material map with the flow by parameter $\lambda(\tau)$ of a fixed divergence-free vector $V^i$ on the unit three-sphere. Its Jacobian preserves the spatial volume form, so the temporal density is fixed exactly. The material has spatial coordinate velocity $-\dot\lambda V^i$ and $v^2=a^2\dot\lambda^2|V|^2$. Direct substitution gives the quadratic action

$$
S_T^{(2)}=\frac12\int d\tau\,a^5\mathcal K\dot\lambda^2
\int d\Omega_3\,|V|^2,\qquad
\boxed{\mathcal K=\frac43 r_w+P}.
$$

For example the bath integrand becomes $\Gamma^{4/3}n^{2/3}\dot w^2/2-\Gamma^{-4/3}n^{4/3}w_\xi^2/2$ with the original rest density in the coefficients. This gives $4r_w/3$ independently. For the interaction, differentiating $\Gamma K_s(n/\Gamma)\dot\Phi^s$ at $\Gamma=1$ gives $G_s\dot\Phi^s$. A time-independent volume-preserving relabeling costs no energy. Time-dependent flow changes the physical current. Cross terms with scalar perturbations integrate to zero by $\nabla_i V^i=0$ on the spatial sphere and homogeneity of the background.

If the heat is also locked to this current and has ideal radiation inertia, the coefficient becomes $4(r_w+r_{\rm heat})/3+P$. The separate homogeneous friction law does not prescribe such locking. An independent canonical scalar supplies no $u^2$ in this material variation. A bare material component with its own enthalpy would alter the test and the background stress.

For $\mathcal K<0$ the transverse sector has a negative kinetic direction. In the unforced quadratic action the momentum conjugate to $\lambda$ is constant, and its Hamiltonian is proportional to the momentum squared divided by $a^5\mathcal K$. There is no transverse gradient restoring term in this ideal fluid, so the sign alone does not give an exponential growth rate. At a finite regular time with $\mathcal K=0$ the quadratic velocity test is degenerate. Nonzero conserved momentum would require a divergent velocity at such a crossing. In the unshifted limiting state $P_*=-4r_*/3$, the heat dilutes away and $\mathcal K\to0$. This limit alone does not determine the behavior of $a^5\mathcal K$.

## What is left at zero quadratic inertia?

There is a further check at the [original base limiting state](../wave_capture/BASIN.md). Take the purely outgoing bath with equal integrated kinetic and gradient energies. At the endpoint $Y=-B_*$, $g=0$, $u=\dot A=0$ and $s=\sqrt n\,\dot w_0=-3HB_*/2$, so $B_*s/2=-4r_w/3$. In the first reduced form of the action above, the changes under the same tilt at fixed field histories are

$$
\begin{aligned}
\Delta\mathcal L_w&=\tfrac12 r_w(\Gamma^{4/3}-\Gamma^{-4/3}),\\
\Delta\mathcal L_I&=sB_*\,[2(\sqrt\Gamma-1)-\tfrac12\log\Gamma],\\
\Delta\mathcal L_w+\Delta\mathcal L_I&=-r_w v^4/6+O(v^6).
\end{aligned}
$$

The [series check](check_material.py) shows that the quadratic cancellation does not extend to the next even order in this restricted variation. It does not give a nonlinear Hamiltonian after solving the field equations or a physical scale for strong coupling. It uses the original equilibrium, with no heat-line memory term.

## Why the longitudinal question is different

In a local rest frame write the material labels as $x^i+\pi^i$ and $\chi=\partial_i\pi^i$. To quadratic order in a locally flat frame,

$$
\frac{\delta n}{n}=\chi+\tfrac12\big[\chi^2-\partial_i\pi^j\partial_j\pi^i-|\dot\pi|^2\big],
\qquad
U^i=-\dot\pi^i+O(\pi^2)
$$

for spatial $i$. At homogeneous coefficients the difference of the two spatial quadratic terms in brackets integrates to a boundary term. Freezing the other fields, the compression term in the action is $-\mathcal B\chi^2/2$ with $\mathcal B=-n^2\mathcal L_{,nn}=n\partial_n p$ at fixed fields and rates. In this completion

$$
\begin{aligned}
\mathcal B_w&=\tfrac19\int d\xi\,[n^{2/3}\dot w^2+2n^{4/3}w_\xi^2],\\
\mathcal B_I&=(Y/4-ng_{,n})\dot A+\sqrt n(d/2-ng_{,n})\dot w_0\\
&\quad+\big[(b/4-g_{,\phi}/2)Y-ng_{,n\phi}(A+Y)\big]\dot\phi .
\end{aligned}
$$

Freezing the fields is insufficient for a dispersion relation. For example, the terms with one material derivative and one field time derivative, after integration by parts at frozen background coefficients, include

$$
-\chi\left[\sum_sG_s\,\delta\dot\Phi^s+\tfrac13\int d\xi\, n^{2/3}\dot w\,\delta\dot w\right].
$$

These come from both $n\mathcal L_{,n\mathcal D\Phi^s}\chi\,\delta\dot\Phi^s$ and $-\mathcal L_{,\mathcal D\Phi^s}\dot\pi^i\partial_i\delta\Phi^s$. The bath also contributes $-(4/3)n^{4/3}\chi\int w_\xi\partial_\xi\delta w\,d\xi$. The endpoint values in the first term are traces of waves. A longitudinal analysis must vary them with their boundary conditions and retain the internal modes. The ratio $\mathcal B/\mathcal K$ by itself is therefore not the physical sound speed. The transverse calculation uses a fixed metric and a specified conservative material action. It leaves the coupled gravitational and dissipative perturbation problems open.
