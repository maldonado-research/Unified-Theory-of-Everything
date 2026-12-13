# A conformal field reproduces one oscillator, with a separate test for sound

A classical scalar on a closed wall gives precisely the single-frequency homogeneous equations. Its local sound test differs from that of the [oscillator carried by each fluid element](ACTION.md). In particular a positive homogeneous square can coexist with a singular material equation. This distinction matters when interpreting a numerical turn.

## A covariant choice of matter

Keep the current, labels, canonical scalar $\phi$ and guarded coupling of [the material action](ACTION.md). Remove all internal oscillator terms, including their symplectic terms. Write
$$
R_0=x^2/2+D+\rho=n^{4/3}(X^2/2+d+r),\qquad
B=\tfrac12\lambda^2 n^{4/3}G^2,\qquad C=\lambda\Omega nG\chi .
$$
Here $C$ denotes the interaction, unrelated to the loading rate in the earlier action. The marker satisfies $\nabla_\mu(nU^\mu)=0$, with $n=1$ at radius $a_0=4.7$. Use $G(0)=0$, $G_\phi=g=\sqrt\gamma$, and a **constant** $\Omega=1/a_0$ in the adopted units. Add a new wall field with action
$$
S_{\chi,\mathrm{int}}=\int d^4x\,\sqrt{-g_m}
\left[-\tfrac12(\nabla\chi)^2-\tfrac1{12}\mathcal R\chi^2+C-B\right].
$$
$\mathcal R$ is the intrinsic four-dimensional curvature scalar. The material energy entering the current variation is now $R_0+B-C$. The leakage and loading laws, if used, remain separate phenomenological sources.

The field equation is $(\Box-\mathcal R/6)\chi=-\lambda\Omega nG$. Metric variation at fixed densitized current, with compactly supported variations, gives
$$
\begin{aligned}
T^\chi_{\mu\nu}&=\nabla_\mu\chi\nabla_\nu\chi
-\tfrac12 g_{\mu\nu}(\nabla\chi)^2
+\tfrac16\left(\mathcal G_{\mu\nu}+g_{\mu\nu}\Box-\nabla_\mu\nabla_\nu\right)\chi^2,\\
T^{\rm int}_{\mu\nu}&=(4B/3-C)U_\mu U_\nu+(B/3)g_{\mu\nu}.
\end{aligned}
$$
Here $\mathcal G_{\mu\nu}$ is the intrinsic Einstein tensor. The pressure of $B-C$ is $n\partial_n(B-C)-(B-C)=B/3$. The factor $n$ in $C$ matters even when the marker is homogeneous. The trace of $T^\chi$ is $\chi(\Box-\mathcal R/6)\chi=-C$ on shell. The interaction contributes $+C$, giving zero classical trace in the sum. This ensures radiation pressure in the isotropic rest frame. It allows energy flux and anisotropic stress for general configurations.

The divergence of $T^\chi$ is $-\lambda\Omega nG\nabla_\nu\chi$. The material energy derivative at fixed $n,\phi$ and labels contributes the opposite term to the material stress divergence on the current equations. The remaining exchange with $\phi$ uses the force
$$
\mathcal F=-\partial_\phi(R_0+B-C)
=bx+g(\lambda\Omega n\chi-\lambda^2 n^{4/3}G).
$$
Thus the reversible stresses together conserve energy and momentum.

## Reduction and independent energy check

In homogeneous flow set $c=a/a_0$, $n=c^{-3}$, $d\eta=dt/c$ in proper time. The metric is $c^2(-d\eta^2+a_0^2 d\Omega_3^2)$ and $\mathcal R=6c^{-2}(c''/c+\Omega^2)$. Take $q=c\chi$, $p=q'$, $Y=\lambda G-\Omega q$. Per unit volume of the reference sphere, the action density in $\eta$ is
$$
\tfrac12(p^2-Y^2)-\frac{d}{d\eta}\left(\frac{c'}{2c}q^2\right).
$$
Consequently $p'=\Omega Y$, $Y'=\lambda g\phi'-\Omega p$. The improved energy computed before using the field equation is
$$
T^\chi_{00}=\tfrac12[(\dot\chi+H\chi)^2+\chi^2/a^2]
=\frac{p^2+\Omega^2q^2}{2c^4},\qquad H=\dot a/a .
$$
Adding $B-C$ gives exactly $\rho_b=E_b/c^4$ with $E_b=(p^2+Y^2)/2$. The field's contribution to $\mathcal F$ is $-c^{-4}g\lambda Y$. Differentiating gives $\dot E_b=g\lambda Y\dot\phi$, with no extra heating term. The initially unexcited solution has the oscillating memory kernel $\lambda^2\cos(\Omega\Delta\eta)$ and permits return of energy.

For a prescribed homogeneous metric the scalar harmonics on the reference three-sphere have eigenvalues $\ell(\ell+2)\Omega^2$ of the negative spatial Laplacian. Including the curvature shift gives
$$
q_\ell''+(\ell+1)^2\Omega^2 q_\ell=\lambda\Omega [c^3 nG]_\ell .
$$
Degeneracy indices are suppressed. A uniform source drives only the spatially constant harmonic. Its frequency is positive. The tower alone cannot justify an exponential memory kernel for a uniform drive.

## Where the local field interpretation can fail

Freeze the metric and the coefficients in the material rest frame. Use first-order variables for the two scalar wave equations, so their gradients in the fluid force are lower-order variables. At fixed labels and scalar fields put $F=R_0+B>0$. The current sector has energy $F-C$, pressure $F/3$ and enthalpy $K=4F/3-C$. The compressive principal part at constant labels is
$$
\partial_t\delta n+n\nabla\cdot v=0,\qquad
K\partial_t v+\frac{4F}{9n}\nabla\delta n=0,\qquad
c_{\rm mat}^2=\frac{4F}{12F-9C}.
$$
The scalar waves have speed one and the labels are transported. With positive enthalpy the sound speed is at most one exactly when $C/F\le8/9$. At $C/F=4/3$ the velocity equation loses its time derivative. Beyond that value the squared sound speed is negative. For example $p=Y=0$ with $B=R_0>0$ gives $C=2B$, zero combined bath energy and $c_{\rm mat}^2=4/3$. Thus even a homogeneous ground state of the oscillator can violate the local speed test.

A direct diagnostic on a trajectory with $F>0$ is
$$
\frac{C}{F}=\frac{\lambda G(\lambda G-Y)}{c^4 R_0+\lambda^2 G^2/2}.
$$
A measured excursion above either threshold already rejects the corresponding local condition. Passing a sampled check alone cannot certify an entire trajectory. These bounds apply to this particular independent field and current. For the internal oscillator the canonical pair moves with the fluid, changing the density derivative of the energy.

The Einstein tensor term in the stress contains intrinsic metric derivatives. In the homogeneous ansatz, the field equation eliminates the curvature acceleration from the pressure through the trace identity. This allows the same numerical background law **conditional on** using the full variational surface stress in the assumed junction equation. Establishing a coupled gravitational model requires varying the bulk and surface terms with the appropriate boundary conditions and studying metric, bending and matter perturbations together. The fixed-metric test does not settle their kinetic signs or stability. This construction makes no quantum or ultraviolet completion claim.

[Exact checks](check_field.py) retain the lapse, vary the scale factor at fixed $\chi$, verify the off-shell trace and work identities, and test the sound thresholds.

## Test on the center launch

The [field checker](check_field.py) reruns the [center trajectories](single.py) at both solver settings. It integrates the analytic piecewise square root for $G(\phi)$, then checks $\lambda G=Y+\Omega q$ with $q$ reconstructed by a separate quadrature of $p/c$ in wall time. After loading, $n$ reconstructed from the radiation tracer as $n(0)[\rho(t)/\rho(0)]^{3/4}$ agrees with $c^{-3}$ to within $10^{-8}$ relative tolerance. The two evaluations of $C/F$ agree to within $10^{-6}$ absolute tolerance.

The first peak column gives the fine sampled maximum up to and including the first turn or contraction cutoff. The second includes the available continuation, if any. The time intervals enclose both solvers' pairs of adjacent samples bracketing their first observed crossing. Times start at the end of loading. These intervals do not provide rigorous error bounds or exclude earlier unresolved crossings.

| $\lambda^2$ | Peak to first event | Peak over run | First $8/9$ crossing | First $4/3$ crossing |
| ---: | ---: | ---: | ---: | ---: |
| 0.05 | 5.4621 | 5.4621 | 4.85–4.87 | 5.26–5.28 |
| 0.055 | 6.4527 | 6.4527 | 4.67–4.69 | 5.05–5.07 |
| 0.06 | 7.3685 | 7.3685 | 4.52–4.54 | 4.86–4.88 |
| 0.1 | 3.5410 | 3.5410 | 3.65–3.66 | 3.83–3.85 |
| 0.3 | 1.1594 | 4.7201 | 4.23–4.25 | 4.38–4.40 |
| 10 | 6.1235 | 6.1235 | 2.81–2.82 | 3.54–3.55 |

For $\lambda^2=0.055$ the speed bound fails and the inertia passes through zero **before** the homogeneous turn near $7.35523$. At $0.3$ the speed bound fails before the turn near $4.33823$ and the inertia reaches zero after it. All six tested center trajectories violate the local speed condition before their first event. Continuing the homogeneous ODE beyond that violation is a diagnostic of the symmetry reduction. It cannot establish a viable causal field model on these histories.

For comparison, the advected [internal pair](ACTION.md) has $K=4(R_0+\rho_b)/3>0$ on the sampled histories and $c_{\rm mat}^2=1/3$ wherever this enthalpy stays positive. Its internal variables have zero speed in the material frame. The two covariant matter models are distinguishable by their spatial response even when all homogeneous observables agree.
