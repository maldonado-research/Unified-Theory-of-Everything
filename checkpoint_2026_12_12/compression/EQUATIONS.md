# Compression on a prescribed three-sphere

This calculation uses the [material current](../material/CURRENT.md), the [one-line heat coupling](../material/HEAT.md) with $\gamma=1$ and the [primary interaction](../wave_capture/WALL.md) with $g=g(\phi)$. Both internal lines travel with the same material labels. We derive the linear equations on a fixed metric over an interval **after the incident pulse and before any echo reaches the wall**. The reduction keeps the response of the wave endpoints to compression. Holding those endpoints fixed when differentiating the pressure would give different equations.

## Fields and assumptions

Write $\gamma_{ij}dx^idx^j=-d\tau^2+a^2(\tau)d\Omega_3^2$, $H=\dot a/a$ and use the unit sphere for all spatial derivatives below. A dot denotes a derivative in the background proper time $\tau$. The current obeys $\nabla_i(nU^i)=0$ with $U^iU_i=-1$. Set $q=1/n$, $\mathcal D=U^i\nabla_i$, $\theta=\nabla_iU^i$ and $u=\mathcal D\phi$. The homogeneous values are $q=a^3$ and $\theta=3H$. A perturbed material element can change its volume at fixed metric.

Use $s(\xi)$ and $s_h(\xi)$ for the primary and heat string fields, with endpoint values $s_0,s_{h0}$. Put

$$
Y=\sqrt n\,s_0,\quad M=-\sqrt n\,s_{h0},\quad
D=B(\phi)+Y,\quad b=B'(\phi),\quad
\beta=B-g,\quad d=D-g,\quad C=(\beta+d)/2 .
$$

Primes on functions of $\phi$ denote field derivatives. Use intervals with smooth coefficients, or one-sided linear equations on each smooth piece with continuous states at a transverse crossing of a continuous switch. The incident lead has spatially uniform background endpoint $A$. Set the incident amplitude $j$ and the incoming primary bath amplitude $h$ to zero, including their perturbations. There is no incoming heat amplitude. Take $\delta A=0$ initially. The boundary equation $\mathcal D A=j-h$ then keeps $A$ constant at linear order. This is consistent with a passive, unperturbed exterior admitting a constant endpoint after the pulse. More generally this is a condition on the drive. We do not solve a bulk scattering problem.

The wall scalar is canonical and independent of the labels. Include no shear, other material energy, spatial gradient energy for the internal lines or metric perturbations. The pressure $p$ and inertia $K$ below refer to the material and both internal strings, excluding the canonical scalar and tension.

## Eliminate the internal waves, retaining their stress

Along each material trajectory use local proper time $\tau_{\rm m}$ and a separate characteristic clock $d\eta_{\rm m}=n^{1/3}d\tau_{\rm m}$. The internal action per unit material label volume is

$$
\frac12\int d\tau_{\rm m}\,d\xi\,
\big[n^{-1/3}(\mathcal D s)^2-n^{1/3}s_\xi^2\big]
=\frac12\int d\eta_{\rm m}\,d\xi\,
\big[(\partial_{\eta_{\rm m}}s)^2-s_\xi^2\big]
$$

and likewise for $s_h$. This change of clock solves the internal dynamics on a given trajectory. The metric and material variations use the original action before this change. There is no transport between neighboring labels along these strings. At an outgoing endpoint $\partial_{\eta_{\rm m}}s=-s_\xi$. The two boundary equations give

$$
Z=bu+\theta C,\qquad
\sqrt n\,\mathcal D s_0=-Z,\qquad
\sqrt n\,\mathcal D s_{h0}=-u .
$$

Let $r$ be the combined string energy density. It equals $n^{4/3}$ times the sum of the two conformal string energies per label, where each energy is $\int[(\partial_{\eta_{\rm m}}s)^2+s_\xi^2]d\xi/2$. With no net flux at the far ends, the conservation law for each conformal wave gives the exact material equations

$$
\mathcal D r=Z^2+u^2-\tfrac43\theta r,\qquad
\mathcal D D=-\theta d,\qquad \mathcal D M=u-\theta M/2 .
$$

The outgoing conditions are local at the endpoint. A pulse can already be reflecting at a distant mirror, provided no part of it has reached the endpoint on the interval being studied.

The interaction pressure and force follow from the two actions. Define
$$
\begin{aligned}
T&=-\beta b-g'(A+Y)+M/2,\qquad
L=-bd+g'(A+Y)-M/2,\\
p&=r/3-\theta C^2+T u,\qquad K=r+p,\\
F&=-(1+b^2)u+\theta L .
\end{aligned}
$$

These definitions give $T+L=-2bC$ and $\mathcal D r+\theta K=-Fu$ identically. On the homogeneous background the remaining state equations for $z=(\phi,u,r,D,M)$ are $\dot\phi=u$ and $\dot u=F-3Hu-V'(\phi)$. Away from homogeneity the canonical equation is $\Box_\gamma\phi-V'(\phi)=-F$. In particular, the friction coming from the metric expansion in this equation involves the prescribed geometry.

## Momentum from the Ward identity

After imposing the internal and label equations, the material stress obeys
$$
\mathcal T^i{}_j=K U^i U_j+p\delta^i_j,\qquad
\nabla_i\mathcal T^i{}_j=F\partial_j\phi .
$$

This is the diffeomorphism identity for the material action with the scalar treated as an external field. Equivalently the canonical scalar contributes divergence $(\Box_\gamma\phi-V')\partial_j\phi=-F\partial_j\phi$. The drive gives no momentum source under the endpoint conditions above. Projection along $U$ gives the energy law just checked. For nondegenerate material labels the three spatial equations recover the label dynamics, since the three label gradients span the cotangent space orthogonal to $U$.

Use physical velocity $v$ in the unit-sphere frame, so $U^\tau=1+O(v^2)$ and $U^i=v^i/a+O(v^2)$ for spatial $i$. Define
$$
w=\delta\theta=\frac{\operatorname{div}v}{a},\qquad W=K w,\qquad
\chi=\delta n/n,\qquad \dot\chi=-w .
$$

Unadorned coefficients in linear equations are homogeneous. In the spatial momentum equation $\delta\mathcal T^\tau{}_i=aK v_i$. Taking its divergence with the prescribed metric gives
$$
\partial_\tau(Kv)+4H K v=-\frac1a\nabla(\delta p-F\delta\phi).
$$

In particular the transverse momentum $a^4K v_T$ is constant. Taking the spatial divergence and differentiating the factor $1/a$ in $W$ gives
$$
\boxed{\dot W+5H W=-a^{-2}\Delta_{S^3}(\delta p-F\delta\phi).}
$$

For scalar harmonics of degree $\ell$, $-\Delta_{S^3}$ has eigenvalue $\ell(\ell+2)$. The spatially constant harmonic cannot carry a nonzero velocity divergence. For $\ell\ge1$ the longitudinal velocity is recovered from $w$ by solving the divergence equation on the sphere. No flat-space replacement of this eigenvalue is needed.

## Linear equations for the five state variables

Because the background fields are spatially uniform, their perturbed material derivatives equal the proper time derivatives of the perturbations at first order. At fixed $A$ the variations needed below are

$$
\begin{aligned}
\delta d&=\delta D-g'\delta\phi,\qquad
\delta C=(b/2-g')\delta\phi+\delta D/2,\\
\delta T&=(-b^2+2bg'-\beta b'-g''(A+Y))\delta\phi-g'\delta D+\delta M/2,\\
\delta L&=(-b'd+g''(A+Y))\delta\phi+(g'-b)\delta D-\delta M/2,\\
\delta Z&=b\delta u+b'u\,\delta\phi+\theta\delta C+Cw,\\
\delta p&=\delta r/3-2\theta C\delta C+T\delta u+u\delta T-C^2 w,\\
\delta F&=-(1+b^2)\delta u-2bb'u\,\delta\phi+\theta\delta L+Lw .
\end{aligned}
$$

The complete linear material and scalar system, together with the momentum equation, is
$$
\begin{aligned}
\delta\dot\phi&=\delta u,\\
\delta\dot u&=a^{-2}\Delta_{S^3}\delta\phi-3H\delta u-V''\delta\phi+\delta F,\\
\delta\dot r&=2Z\delta Z+2u\delta u-\tfrac43(\theta\,\delta r+r w),\\
\delta\dot D&=-\theta\,\delta d-dw,\\
\delta\dot M&=\delta u-(\theta\,\delta M+M w)/2 .
\end{aligned}
$$

There is no extra $-u w$ in the scalar equation. Replacing the canonical scalar by a field without its spatial gradient in the material rest frame would change that equation. Here $\chi$ can be recovered by integration and has no separate force because $g$ has no density dependence. A useful redundant check is
$$
\delta\dot r+\theta(\delta r+\delta p)+K w=-u\delta F-F\delta u .
$$

In an interval with $K\ne0$, put $w=W/K$. The term $-C^2w$ in the pressure contributes $(C^2/K)a^{-2}\Delta_{S^3}W$ in the momentum equation. It originates from the exact outgoing wave condition. No phenomenological viscosity was added. The remaining pressure perturbations couple this equation to all five variables. At $K=0$ division by the inertia is invalid.

## Which linear initial data represent waves?

On a slice in the interval the zero means of $\chi,w$ follow from conservation of total material number and the divergence theorem. The initial field and velocity perturbations must be compatible with the strings. For example the traces and slopes in the local conformal coordinates must obey
$$
\begin{aligned}
\sqrt n\,\delta s_0&=\delta D-b\delta\phi-Y\chi/2,\qquad
\sqrt n\,\delta s_{h0}=-\delta M+M\chi/2,\\
n^{5/6}\delta s_\xi(0)&=\delta Z-\tfrac56 Z\chi,\qquad
n^{5/6}\delta s_{h,\xi}(0)=\delta u-\tfrac56 u\chi .
\end{aligned}
$$

The endpoint momenta must be outgoing. The initial $\delta r$ must equal $4r\chi/3$ plus $n^{4/3}$ times the linear change of the integrated conformal wave energies. It cannot be set independently of the profiles in an empty reservoir. For example, prescribing $w\ne0$ with $\delta z=\chi=0$ requires a change $n^{-5/6}Cw$ in the initial primary slope. A smooth outgoing perturbation near the endpoint can supply it, with zero endpoint value. If this changes the total energy at first order, a second outgoing perturbation away from the endpoint can compensate provided the background has a packet with nonzero energy variation there. For a smooth outgoing profile, a compactly supported change $f$ of the profile gives energy variation $2\int s_\xi f_\xi\,d\xi$, which can be nonzero wherever $s_{\xi\xi}$ is nonzero. One may use such a packet on the unreflected heat line. These changes must leave all incoming characteristics in the test interval unperturbed. Higher differentiability across the initial corner requires the differentiated boundary conditions as well.

This is a local initial-value test. It does not establish reachability from a specified earlier launch. The reduction ends when an incoming perturbation reaches either internal endpoint, the external lead ceases to satisfy the stated condition, or the material map becomes singular. A varying incident wave, a reflecting history, density-dependent couplings, gravitational perturbations or different transverse stresses require corresponding changes.
