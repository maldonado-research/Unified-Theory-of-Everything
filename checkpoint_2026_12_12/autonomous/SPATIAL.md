# What happens if neighboring parts of the receiver differ?

A covariant extension on a **prescribed wall metric** has sound speed $1/\sqrt3$, scalar speed 1 and transported internal variables wherever the total radiation density is positive. The material trigger uses a radiation component $D$, so a variation of the trigger introduces no derivatives of the velocity in the scalar force. The extension has a genuine limitation at first light. A smooth start with zero tangential momentum input requires the onset surface to be orthogonal to the starting fluid velocity. Even a simultaneous start has a further obstruction at a spatial node of the leading incident amplitude.

## A local choice of stress and force

Take signature $(-+++)$, unit future timelike $U$, $\mathcal D=U^\mu\nabla_\mu$, $\theta=\nabla_\mu U^\mu$, $u=\mathcal D\phi$ and $h^\mu{}_\nu=\delta^\mu{}_\nu+U^\mu U_\nu$. We postulate one velocity for the whole radiation component. Set
$$
R=x^2/2+D+\rho,\qquad p_r=R/3,\qquad K=R+p_r,\qquad \mathcal F=bx-\gamma u .
$$
The signed incident $j$ is an external scalar. Assume the source deposits $j^2$ per unit rest volume and time with zero momentum in that rest frame, even for inhomogeneous data. A prescribed beam with momentum in another frame could give a different source.

For the canonical scalar and perfect radiation stress use
$$
\Box\phi-V'=-\mathcal F,\qquad
\nabla_\mu(K U^\mu U_\nu+p_r\delta^\mu{}_\nu)
=\mathcal F\nabla_\nu\phi+j^2 U_\nu .
$$
The divergence of the canonical scalar stress is $-\mathcal F\nabla_\nu\phi$. Thus the combined divergence is exactly $j^2U_\nu$. Its material energy and momentum projections give
$$
\mathcal D R+K\theta=j^2-u\mathcal F,\qquad
K\mathcal D U_\nu+h_\nu{}^\mu\nabla_\mu R/3
=\mathcal F h_\nu{}^\mu\nabla_\mu\phi .
$$
The force in the momentum equation is necessary for this choice of scalar stress. The internal equations are
$$
\begin{aligned}
\mathcal D x+\tfrac23 x\theta&=2fj-f^2x-\lambda x-bu,\\
\mathcal D D+\tfrac43 D\theta&=\lambda x^2,\\
\mathcal D\rho+\tfrac43\rho\theta&=(j-fx)^2+\gamma u^2 .
\end{aligned}
$$
Multiplying the first by $x$ and adding proves the radiation energy equation, so it need not be imposed twice. In a homogeneous rest frame $\theta=3H$ and $\dot u+3Hu+V'=\mathcal F$. The pressure of the total system there is $R/3+u^2/2-V$.

Use the [smooth write law](WRITE.md) with $\lambda=0.01$, $f=j/[x^{32}+10^{-128}+(j/220)^{32}]^{1/32}$. Write $s(v)=q^2(3-2q)$ for $q=\min(1,\max(0,v))$. The trigger is $\chi=s((D-2.4\times10^{-6})/(2\times10^{-7}))$. With $q$ the clipped $\phi/(4\times10^{-5})$,
$$
b=\frac{30(0.161)}{4\times10^{-5}}q^2(1-q)^2+50\chi[1-s(q)] .
$$
Use the [staged damping and potential](../coherent/MODEL.md). This $b$ is $C^1$ at the joins and $|f|\le220$. The staged $\gamma$ and the potential slope are locally Lipschitz on the branches and continuous across their joins.

Let $\mathcal D\log\mathcal V=\theta$ along each worldline, with $\mathcal V$ initially positive. Then $\mathcal V^{4/3}D$ and $\mathcal V^{4/3}\rho$ are nondecreasing. In particular positive bath density keeps $K>0$ as long as the local volume stays finite and nonzero. The variables share one velocity by assumption. This construction supplies no microscopic mechanism for that locking.

## Characteristics and local energy

Use first-order scalar variables in a fixed local orthonormal frame, including all derivatives of $\phi$. Products involving $u$ or $\nabla\phi$ in the material law then have differential order zero. At a point where the fluid is at rest the scalar principal part is the usual wave system. For $r=\delta R$, velocity perturbation $v$ and $y=(\delta x,\delta D)^T$ the material principal part is
$$
\partial_t r+K\operatorname{div}v=0,\qquad
K\partial_t v+\nabla r/3=0,\qquad
\partial_t y+c\operatorname{div}v=0,\quad c=(2x/3,4D/3)^T .
$$
Recover $\delta\rho=r-x\delta x-\delta D$. Thus $z=y-c r/K$ has zero principal time derivative. The quadratic form
$$
r^2/K+3K|v|^2+|z|^2
$$
symmetrizes the frozen material system for $K>0$. The longitudinal speeds are $\pm1/\sqrt3$, while transverse velocity and the two independent internal directions are transported. Adding the scalar wave energy gives light speeds $\pm1$ and the usual auxiliary variables. The cones share a timelike normal. This is a symmetric hyperbolic formulation on smooth positive-density branches with standard local energy estimates for smooth sources. It gives no uniform estimate as $K\to0$, no theorem across nonsmooth switching surfaces and no control of gravity, shocks or the bulk.

**A stability check.** Linearize on flat space about a resting constant state with $R>0$, $x=u=j=0$ and $V'(\phi_0)=0$ on a twice differentiable branch. At a spatial Fourier mode with $\omega^2=|k|^2+V''(\phi_0)$ the scalar and store perturbations $\psi,\dot\psi,\xi$ satisfy
$$
\ddot\psi+\gamma\dot\psi+\omega^2\psi=b\xi,\qquad
\dot\xi=-b\dot\psi-\lambda\xi .
$$
Consequently
$$
\frac{d}{dt}\frac{|\dot\psi|^2+\omega^2|\psi|^2+|\xi|^2}{2}
=-\gamma|\dot\psi|^2-\lambda|\xi|^2 .
$$
The acoustic and transported modes decouple at linear order here. Positive $\omega^2$ gives bounded perturbations. If $\omega^2<0$, the characteristic polynomial $(s+\lambda)(s^2+\gamma s+\omega^2)+b^2s$ has negative constant term and a positive real root. The characteristic speeds alone cannot guarantee stability on a potential barrier or during the time-dependent transfer.

### A transported volume marker

For the [constitutive variant](THERMO.md), add $n>0$ with $\mathcal D n=-\theta n$. Put $M=n^{2/3}$ and replace the coupling above, now denoted $b_0$, by $b=M b_0(\phi,D/M^2)$. Normalizing $n=(4.7/a)^3$ on the initial homogeneous slice gives $M=(4.7/a)^2$ throughout. Then $\mathcal D(D/M^2)=\lambda x^2/M^2$. The coupling still has differential order zero, and using the same $b$ in both work terms preserves the energy identity.

At $R>0$ use $z_n=nR^{-3/4}$. Since $\mathcal D\log z_n=-3(j^2-u\mathcal F)/(4R)$, this adds a transported mode and a positive term $|\delta z_n|^2$ to the principal energy without changing any speeds. At first light $z_n$ is singular. This variant needs initial data for the nonzero marker $n$ even when the material energy vanishes. It assumes a volume reference with no assigned stress and still leaves the velocity undetermined in vacuum.

## What would change with an instantaneous expansion trigger?

This comparison does not enter the $D$ law. Suppose instead $b$ depends directly on $B=1+e+\theta/3$ with $e$ algebraic in first-order variables. Write $d=x b_{,B}/3$, $A=K+ud$ and $w=\nabla_{\rm rest}\phi$. Linearizing gives $\delta \mathcal F=d\operatorname{div}v$ at principal order. Replace $K$ by $A$ in the density equation only, add $d w\operatorname{div}v$ to the right of the momentum equation and $d\operatorname{div}v$ to the scalar acceleration. The storage compression coefficient becomes $2x/3+u b_{,B}/3$. Along a unit direction $n$ the acoustic roots obey
$$
v_{\rm ph}^2+(d\, w\cdot n/K)v_{\rm ph}-A/(3K)=0 .
$$
For $w=0$ the squared speed is $A/(3K)$. If $A<0$ it is negative. At $A=0$ the pressure coupling leaves a defective zero root. At $A=3K$ with $d\ne0$ a light-speed sound eigenvector would resonantly force the scalar wave and the symbol loses a full set of eigenvectors. In particular one cannot treat such a trigger as a lower-order source merely because the homogeneous equations are regular.

## First light and the momentum constraint

Initially $K=0$, so the momentum equation cannot determine a velocity in vacuum. Consider a one-sided smooth onset with $\tau=0$ at first light, $\mathcal D\tau>0$ and $j=\tau^m J$ for integer $m\ge1$, $J\ne0$ there. Take the scalar to remain at its zero state on the initial patch, with $D$ below the trigger. Then $\mathcal F=0$. Suppose the velocity and state admit regular one-sided expansions. With $N=2m+1$ the leading radiation density is
$$
R=C\tau^N+O(\tau^{N+1}),\qquad C=\left.\frac{J^2}{N\mathcal D\tau}\right|_{\tau=0}.
$$
Because $f\sim j/10^{-4}$, the leading $x$ is $2C\tau^N/10^{-4}$, and $D$ starts at order $\tau^{2N+1}$. Almost all the earliest energy is in $\rho$. In the momentum equation the acceleration term is $O(\tau^N)$ while the pressure gradient starts with $NC\tau^{N-1}h_\nu{}^\mu\nabla_\mu\tau/3$. Thus necessarily
$$
\boxed{h_\nu{}^\mu\nabla_\mu\tau=0\quad\text{at first light}.}
$$
A null front cannot satisfy this condition with regular timelike $U$. Supplying tangential momentum or allowing a singular boundary layer changes the problem.

On flat space take $\tau=t$ and start at rest. If $U^i=t a_i+O(t^2)$ then the projected gradient includes $U^i U^0\partial_t R$. The $t^N$ momentum equation becomes
$$
(2m+5)a_i=-\partial_i\log J(0,\mathbf y)^2 .
$$
This is a stronger restriction than simultaneity. For example, if the coefficient of a linear onset varies smoothly through a simple spatial zero, this acceleration diverges on approach to the zero. A separate spatially uniform cubic onset has no such obstruction. The [homogeneous onset calculation](../drive/VACUUM.md) identifies the exceptional donor directions, but does not assign any of them to neighboring spatial points.

### Formal expansion on a synchronized patch

On a patch with $J(0,\mathbf y)$ bounded away from zero, put $R=t^N r$, $v=(U^i)$, $P=\sqrt{1+|v|^2}$, $G=I-vv^T/P^2$. For $t>0$ the exact energy and momentum equations in this initial scalar-off regime have the form
$$
A^0\partial_t W+\sum_i A^i\partial_i W=\frac1t
\binom{3(J^2-NrP)/(4r)}{-Nrv/P},\qquad W=(r,v)^T,
$$
$$
A^0=\begin{pmatrix}3P/(4r)&v^T/P\\v/P&4rPG\end{pmatrix},\qquad
A^i=\begin{pmatrix}3v_i/(4r)&e_i^T\\e_i&4rv_iG\end{pmatrix}
$$
with $e_i$ the Cartesian unit vectors. These follow by multiplying the rescaled energy equation by $3/(4r)$ and the spatial momentum equations by $3G$. At $W_0=(J(0,\mathbf y)^2/N,0)$ the time matrix is positive definite. After multiplying by its inverse the singular source numerator has Jacobian $-\operatorname{diag}(N,N/4,N/4,N/4)$ there. Thus after multiplication by $t$ the linear system for the order-$k$ Taylor coefficient has matrix $kI+\operatorname{diag}(N,N/4,N/4,N/4)$ for $k\ge1$. Spatial derivatives enter only from lower orders. Every formal coefficient is determined for smooth input on this patch. This recursion alone proves neither convergence nor well-posedness at vacuum.

Run `python -B check_spatial.py` for [symbolic checks](check_spatial.py) of work balance, the principal polynomial and degeneracies, the equilibrium energy and the first-light identities.
