# An energy bound for the local response model at fixed radius

The [local response model](RESPONSE.md) admits a nonincreasing functional for finite perturbations of a uniform resting state. It controls the fluid velocity, radiation and response variables and the scalar energy. It gives no bound on spatial derivatives of the fluid variables.

Use a closed, prescribed **ultrastatic** wall with metric $-dt^2+\gamma_{ij}(\mathbf x)dx^i dx^j$ and time-independent spatial volume element $d\Sigma$. A sphere of constant radius is one example. No incoming signal, mirror or external energy supply is present. The scalar and material exchange energy with each other. The result applies on any interval of smooth evolution with future timelike material velocity $U$, $r>0$ and

$$
\rho=r_{\rm free}=r-|x|^2/2\ge0 .
$$

Here $x$ is the three-component response variable. Let $\mathcal D=U^\mu\nabla_\mu$, $\theta=\nabla_\mu U^\mu$, $\Gamma_v=U^t=(1-|v|^2)^{-1/2}$, $u=\mathcal D\phi$ and $K=r+p$. Take a uniform rest reference $r_*>0$, $v_*=x_*=0$, constant $D_*,M_*$ and $\phi_*$ at a minimum of $V$. Assume $V(\phi)\ge V(\phi_*)$ throughout the field range used.

## A monotone current and conserved energy

The evolution equations give
$$
\mathcal D\rho+\tfrac43\theta\rho=f^2(x_1^2+x_2^2).
$$
For $\rho>0$ this yields
$$
\nabla_\mu(\rho^{3/4}U^\mu)=\tfrac34\rho^{-1/4} f^2(x_1^2+x_2^2)\ge0 .
$$
Hence $\mathcal S=\int\Gamma_v\rho^{3/4}d\Sigma$ is nondecreasing. The exponent follows from the dilution term. This is a mathematical entropy and does not establish a thermal distribution. The integral inequality also holds if $\rho$ touches zero. Transport a positive auxiliary density $n$ with $\mathcal D n=-\theta n$ along the smooth flow. Replacing $\rho$ by $\rho+\epsilon n^{4/3}$ leaves the source unchanged. Apply the inequality for $\epsilon>0$ and take $\epsilon\downarrow0$ at both endpoints of the time interval.

The material and canonical scalar stress divergences cancel. The time translation symmetry then conserves
$$
\mathcal E=\int\left[
r+K(\Gamma_v^2-1)+\tfrac12(\partial_t\phi)^2+
\tfrac12|\nabla_\Sigma\phi|^2+V(\phi)
\right]d\Sigma .
$$
Indeed the material contribution is $K(U^t)^2-p$. The scalar time derivative in this expression is measured by the static observer. It differs from $u$ on a moving fluid.

## Nonlinear bound

Subtract the reference values and define
$$
\mathcal A=\mathcal E-\mathcal E_*-
\tfrac43r_*^{1/4}(\mathcal S-\mathcal S_*) .
$$
For $\rho>0$ its derivative is
$$
\dot{\mathcal A}=-\int (r_*/\rho)^{1/4} f^2(x_1^2+x_2^2)\,d\Sigma .
$$
In particular $\mathcal A(t)\le\mathcal A(0)$, with this integral comparison still valid on the boundary $\rho=0$ by the regularization above.

For a pointwise lower bound put $y=\rho\Gamma_v^{4/3}$ and
$$
\Psi(y)=y-r_*-\tfrac43r_*^{1/4}(y^{3/4}-r_*^{3/4}) .
$$
Concavity of the power $3/4$ gives $\Psi(y)\ge0$ with equality only at $y=r_*$. The material part of the integrand of $\mathcal A$ is exactly
$$
\Psi(y)+\tfrac12 |x|^2\Gamma_v^{4/3}
+K(\Gamma_v^2-1)-r(\Gamma_v^{4/3}-1) .
$$
Use $\Gamma_v^{4/3}\le1+\tfrac23(\Gamma_v^2-1)$ and $K/r\ge4/3-\sqrt2/32$ from the response law. This proves
$$
\begin{aligned}
\mathcal A(0)\ \ge\ \mathcal A(t)\ \ge\ \int\Big[
&\Psi(y)+\tfrac12 |x|^2\Gamma_v^{4/3}
+(K-\tfrac23r)(\Gamma_v^2-1)\\
&+\tfrac12(\partial_t\phi)^2+\tfrac12|\nabla_\Sigma\phi|^2
+V(\phi)-V(\phi_*)\Big]d\Sigma\ \ge\ 0 .
\end{aligned}
$$
In particular the velocity estimate is weighted by density. No positive density bound uniform in future time is assumed or obtained.

## Linear check

Write $\varphi=\delta\phi$, $m^2=V''(\phi_*)\ge0$ and $K_*=4r_*/3$. The quadratic part of $\mathcal A$ is
$$
\mathcal A_2=\tfrac12\int\left[
K_*|\delta v|^2+\frac{(\delta r)^2}{3K_*}+|\delta x|^2+
(\partial_t\varphi)^2+|\nabla_\Sigma\varphi|^2+m^2\varphi^2
\right]d\Sigma .
$$
For example $\Psi''(r_*)=1/(4r_*)=1/(3K_*)$. The linearized pressure and scalar force are $\delta p=\delta r/3-\ell_*\cdot\delta x$ and $\delta F=-f_*q_*\cdot\delta x$, where $q_*$ denotes the scalar coupling vector in the response law. The linear response equation is
$$
\partial_t\delta x=\ell_*\,\operatorname{div}_\Sigma\delta v+
 f_*q_*\,\partial_t\varphi-f_*^2 R\,\delta x .
$$
Multiplying by $\delta x$ and integrating shows the two exchange terms cancel the work of the pressure correction and the scalar force in $\dot{\mathcal A}_2$. The acoustic terms cancel by $\partial_t\delta r=-K_*\,\operatorname{div}_\Sigma\delta v$ and $K_*\partial_t\delta v=-\nabla_\Sigma\delta p$. Thus
$$
\dot{\mathcal A}_2=-\int f_*^2[(\delta x_1)^2+(\delta x_2)^2]d\Sigma\le0 .
$$
The additional linear combinations $\delta D-d_*\delta r/K_*$ and $\delta M-\varphi-M_*\delta r/(2K_*)$ are constant in time, with $d_*=D_*-g(\phi_*)$.

The nonlinear bound does not separately control $D$ and $M$. Dissipation is semidefinite, and the linear transverse velocities need not decay. The bound does not imply convergence to the reference, global smoothness, absence of shocks or stability of a dynamical metric. A moving wall would introduce additional work terms and needs a separate estimate.
