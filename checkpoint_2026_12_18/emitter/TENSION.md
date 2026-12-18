# A change of stress at both cloud edges

The [circular support](BOUNDARY.md) fails a weighted linear estimate at arbitrarily high angular degree. Changing only the steepness of the density taper cannot fix it. Here we change the **material** near both edges, leaving the central source, the entire density profile and the leading spherical mass integral intact. A small tension makes the spatial part of the energy positive uniformly in angular degree. This choice requires a solid or fields capable of tension. A positive particle distribution alone cannot supply it.

## Conserved extension

Take a smooth spherical annulus $0<r_-<r_+$ with density positive inside and flat at each end, increasing inward from each end on a short collar. Write
$$
 D={\rm diag}(\rho,\tau,\sigma,\sigma,\sigma),\quad
 c=\frac1{8f},\quad p=\frac{r^2}{3f},\quad w=r^3\sqrt f .
$$
Radial equilibrium is equivalent to
$$
 \tau'+\frac r f(\rho+\tau)+\frac3r(\tau-\sigma)=0,
 \qquad (w\tau)'=\frac{3w}r(\sigma-p\rho).
$$
Use the following construction separately at each boundary away from the readout. Let $\chi$ be one up to distance $\epsilon$ from that boundary, decreasing smoothly to zero by $2\epsilon$. Choose a fixed nonnegative smooth bump $\psi$ supported further inside the same collar, with nonzero integral. Set
$$
 \frac{\sigma}{\rho}=p-(p+3c/5)\chi+d\,\psi,\qquad
 d=\frac{\int (3w/r)\rho(p+3c/5)\chi\,dr}{\int(3w/r)\rho\psi\,dr}.
$$
Integrate from the adjacent vacuum boundary with $w\tau=0$. The correction makes $\tau$ exactly zero beyond the bump, so the two ends join the original core independently. Both pressures extend by zero smoothly. At the outer edge $\tau$ is positive nearby, at the inner it is negative. Inward monotonicity of $\rho$ bounds the integral through the cutoff by a fixed constant times $\epsilon\rho(r)$. The same bound holds up to the bump and through it by positivity on its fixed support. Thus $|\tau|/\rho=O(\epsilon)$ and $d=o(1)$. At an edge the ratio even vanishes at least as fast as distance to the edge.

Define $K,V$ using this $D$ in [the same prescription](ACTION.md), with zero bank in these collars. For sufficiently small $\epsilon$, $K$ is positive on the interior. In units of $\rho$ its entries are $1-c,c+\tau/\rho,c+\sigma/\rho$ with the last repeated three times. The normalized potential is $(1-\tau/\rho-3\sigma/\rho-3c)/2\ge(5c-o(1))/2>0$ since $1-3p=8c$. The dominant energy condition holds throughout. The matter action changes in these collars. The target solution and stress argument still apply with the new conserved $D$.

## Estimate at the vacuum edge

Use the inverse displacement and equation (1) of the [edge analysis](BOUNDARY.md). The formula still holds with the new entries $k_a=K_{aa}/\rho$ because the scalar Lagrangian at identity is still $-\rho c$. Restrict to the smaller collars $\chi=1$. There $k_{\rm tan}=2c/5$ and $k_r=c+o(1)$ at each end. In the time translation energy the time-space minors cancel. Spatial derivatives of the time component have positive coefficient $1-c$. For spatial components, divide the spatial Hessian by $c$ and take $\tau/\rho\to0$.

* The four diagonal strains have radial entry 1 and three tangential entries $2/5$. The off-diagonal couplings are $-2/5$ between radial and tangential and $+1/5$ between distinct tangential strains. The tangential block has eigenvalues $4/5,1/5,1/5$. The radial Schur complement is $1-3(2/5)^2/(4/5)=2/5$.
* Each transposed pair of off-diagonal strains forms a two by two block. Its diagonal is $(1,2/5)$ with coupling $2/5$ for radial-tangential, or $(2/5,2/5)$ with coupling $-1/5$ for tangential pairs. Determinants are $6/25$ and $3/25$.

Positivity persists by continuity. In fact a tangential ratio $x=k_{\rm tan}/c$ gives the open range
$$
 \frac13<x<\frac{\sqrt{33}-3}6 .
$$
The tangential diagonal block has trace-direction eigenvalue $2-3x$ and transverse eigenvalue $3x-1$. The Schur test requires $2-3x-3x^2>0$. The paired blocks require $x-x^2>0$ and $x^2-(2x-1)^2>0$. These are tests of this particular energy. Failure of strict positivity alone would not prove ill-posedness.

In inverse coordinates $\rho$ multiplies the whole quadratic Lagrangian. Lower-order coefficients after factoring it out are bounded by smooth geometry and the bounded ratios above. No derivative of a ratio is needed. With a sufficiently large multiple of $\rho|u|^2$ added, the energy is equivalent to
$$
 \int \rho\left(|\partial_T u|^2+|\partial_z u|^2+
 |\nabla_\Omega u|^2+|u|^2\right)dz\,d\Omega_3
$$
with constants independent of angular frequency. Here $u$ is the inverse displacement and $z=\arctan r$. Time translation gives the energy identity directly in divergence form. For bounded smooth first derivatives the boundary flux vanishes at the vacuum edge because it carries $\rho$. With zero inner trace, the other boundary flux vanishes as well. A normalized volume force $F$ contributes at most a constant times $\|F\|_\rho$ times the square root of the energy. The added zeroth order term contributes at most a constant times the energy. Integration gives the bound (3) of the edge analysis on this collar. For a cutoff into the interior, the extra flux is supported where $\rho>0$ and is bounded by local first-derivative energy there.

This proves an a priori estimate for smooth solutions at either repaired edge on the fixed geometry. It supplies neither existence through a moving vacuum boundary nor control uniform as the collar width goes to zero. All constants can depend on the material. Unweighted exterior labels, coupled shell dynamics and nonlinear perturbations require separate arguments.

[Energy-space existence and interior matching](BOUNDARY.md#existence-in-the-energy-space-on-a-fixed-collar) · [Algebra and an equilibrium example](check_tension.py)
