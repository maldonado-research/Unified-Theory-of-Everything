# The first signal in vacuum

**Result.** Start from a static spherical Einstein–Vlasov cloud of unit-mass particles. Prepare a weak angular redistribution in a thick shell strictly inside it. The density, momentum and even the spatial stress can be unchanged on the initial slice. An observer in vacuum instantaneously at rest in the static frame can nevertheless receive a gravitational signal whose first nonzero coefficient measures a higher velocity moment at the **outer edge of the preparation**. The formula below concerns the derivative with respect to the preparation amplitude at zero. It assumes a regular background and linear evolution through arrival.

## Which experiment?

Use $8\pi G=c=1$, $\Lambda=0$, signature $(-+++)$ and $R^a{}_{bcd}=\partial_c\Gamma^a_{db}-\partial_d\Gamma^a_{cb}+\cdots$. The static background has
$$
 ds^2=N^2(-dt^2+dz^2)+r^2d\Omega^2,\qquad dr/dz=N\sqrt F,\qquad F=1-2m/r .
$$
Here $z$ is optical radius. Clock normalization is arbitrary but held fixed. Take a regular horizon-free sphere with a Schwarzschild exterior. The [compact example](../../checkpoint_2026_12_30/phase/SPHERE.md) uses central lapse one. On a radial interval away from the center through the chosen detector let $N,F$ be positive with bounded metric derivatives through at least order two. Assume sufficient smoothness of the static geodesic flow and a time-even spherical $C^1$ equilibrium $f(E,J)$ with bounded momentum support. $E=NW$, $W=\sqrt{1+p_r^2+p_\perp^2}$, $J=r^2p_\perp^2$ and $p$ is physical orthonormal spatial momentum. The support has $|v|\le v_{\max}<1$ for $v=p_r/W$.

Use the axial quadrupole $X_\phi=\sin^2\theta\cos\theta,\ X_\theta=0,\ X_{AB}=\nabla_{(A}X_{B)}$ on the unit sphere. In the angular orthonormal frame its only nonzero entries are $X_{\hat\theta\hat\phi}=X_{\hat\phi\hat\theta}=-\sin^2\theta/2$. Below, products with physical momenta and tidal components use this frame. The angular tensor has zero trace. We do not assume that its angular divergence vanishes.

At $t=0$ keep the metric and extrinsic curvature fixed. Choose a bounded radial envelope $\chi$ supported within matter with outer edge $z_*$,
$$
 \chi(z)=c_* (z_*-z)_+^p\quad\text{near }z_*,\qquad p\text{ an integer }\ge2 .
$$
Use a smooth inner taper. Here the exponent $p$ is distinguished from momentum by context. The preparation is
$$
 f_\varepsilon=f\left[1+\varepsilon\chi(z)\,a(v)
               X_{AB}p^A p^B/W^2\right],\qquad a(v)=(1-v)b(v).                 \tag{1}
$$
Assume bounded smooth weights on the occupied velocities. For sufficiently small $|\varepsilon|$ both signs give nonnegative populations since $|X_{AB}p^A p^B|/W^2\le1/2$. Integration over the azimuth of transverse momentum gives zero for the change in density, all momentum components and the radial and mixed stresses. The Einstein constraints hold exactly. The angular stress also stays unchanged for the following **odd** weights,
$$
 a_j(v)=v^{2j-1}(1-v^2),\qquad b_j(v)=v^{2j-1}(1+v),\qquad j\ge1 .
$$
This follows by reversing $p_r$. The scalar particle count at each position is unchanged. These are prescribed initial distributions. An apparatus or collisionless process that creates them from equilibrium is not supplied. In particular simply waiting in equilibrium cannot implement (1).

## The observable

Define the even measure at radius $r$ by
$$
 \int b(v)\,d\mu_r=\int b(p_r/W) f\,p_\perp^4\,\frac{d^3p}{W^3}.
$$
The delay measured in coordinate time at $z_o>z_*$ is $u=t-z_o+z_*$. Take $z_o$ in vacuum. The trace-free angular electric curvature in a static background frame has linear perturbation
$$
 \boxed{\displaystyle
 \delta\mathcal E^{\rm TF}_{AB}=
 -\frac{c_*}{8}\frac{r_*}{r_o}\frac{N_*^2}{N_o^2}
 \,X_{AB}\,u^p \int b\,d\mu_{r_*}+O(u^{p+1}) ,\qquad u\downarrow0 .}        \tag{2}
$$
Here $\delta=\partial_\varepsilon|_0$, $\mathcal E_{AB}=R_{\hat A\hat 0\hat B\hat 0}$ and the measured relative acceleration per separation has the opposite sign. Before arrival this variation is zero. At the equator the cross component includes the factor $-1/2$. With a detector clock delay $\tau=N_o u$ divide the coefficient by another $N_o^p$. If using initial proper distance instead of optical radius in the power law, multiply $c_*$ by $N_*^p$.

The observable is the angular shear of the tide measured in an orthonormal frame at rest in the background at the measurement event. Under a first-order displacement, the background angular tide varies isotropically. First-order rotations of the frame toward the radial direction give no angular shear since the mixed tide vanishes. First-order boosts give none since the static background has $R_{\hat0 ijk}=0$. These facts also make the angular shear insensitive to the small observer displacement and frame changes required to compare the two perturbed geometries. Reception by a stationary detector is a convenient convention.

For $b_j$ the coefficient extracts
$$
 m_j(r)=\int v^{2j}\,d\mu_r=M_{j+2,2}(r).
$$
The first probe therefore measures a **sixth** velocity moment even though no stress changes at launch. For $b=1$ the output gives $m_0=C$ of [the local experiment](../../checkpoint_2026_12_30/phase/AXIAL.md), but this alternative drive allows an initial angular stress change. The leading edge of a measurement is used throughout. Neither a waveform peak nor an integral over the entire wave has this formula.

## Derivation in wave gauge

Linearize in background covariant harmonic gauge. In the odd sector the trace vanishes. Initial metric perturbation and its first time derivative can be zero in this gauge because both constraint sources vanish. The gauge constraint and its normal derivative vanish initially, and the linearized Vlasov equation gives stress conservation for gauge propagation. The reduced Ricci principal part is $-\Box h_{\mu\nu}/2$. In a frame parallel on radial null rays, the angular trace-free part $q=r h^{\rm TF}_{\hat A\hat B}$ obeys
$$
 (\partial_t^2-\partial_z^2)q
   =2rN^2\,\delta T^{\rm TF}_{\hat A\hat B,{\rm kin}}+\text{lower terms}.
$$
The kinetic source uses just the distribution perturbation on the background. Algebraic changes from raising indices, the measure and the stress trace belong to the lower terms. In the angular orthonormal frame the radial connection on angular indices vanishes. The scalar first derivative $2r'/r$ is removed by $q=r h$. Angular covariant derivatives at fixed harmonic couple the amplitudes via bounded coefficients without radial or time derivatives of other amplitudes. In particular the remaining metric terms in this projected equation are zeroth order. Other wave components may have bounded first-order terms.

Here is the estimate justifying a free-flight computation **only near the first arrival**. Work in a thin outgoing strip $0\le t-z+z_*\le u_0$, ending at a fixed finite detector. Choose $u_0$ small so the past domain with data intersects no center and no other initial edge. All perturbations are zero ahead of the strip. Backward massive characteristics stay inside the strip for at most $u/(1-v_{\max})$ before hitting the initial slice or crossing the front. The homogeneous transport of the initial perturbation has size $O(u^p)$ and is present only for $t\le u/(1-v_{\max})$. Its metric-driven correction is bounded by a constant times $u\sup(|h|+|\partial h|)$, since the linearized geodesic force uses at most first metric derivatives and bounded derivatives of $f$.

Integrate the reduced wave equations for the two characteristic derivatives. The free matter source acts for $O(u)$ along the outgoing ray and at most $O(u)$ along any incoming segment. With zero initial wave data, bounded coefficients and a finite propagation length, the characteristic integral inequality gives $\partial h=O(u^{p+1})$ by Grönwall, taking suprema up to the current time and delay. Integration from the front along incoming segments gives $h=O(u^{p+2})$. Hence the driven transport and algebraic stress corrections are $O(u^{p+2})$. This estimate controls gravitational feedback without assuming that the particles stay unperturbed through the entire cloud.

For curvature it is useful to repeat the argument on the time derivative system, which has time-independent coefficients. The free initial transport derivative is $O(u^{p-1})$, and the initial wave acceleration is $O(u^p)$. Thus $\partial\partial_t h=O(u^p)$, and the driven correction to the differentiated transport source is $O(u^{p+1})$. Equivalently differentiate the characteristic integrals using time lag. Only the initial data are differentiated, so this step avoids a second derivative of $f$ at the cutoff. We assume the regular linear solution or take these differentiated identities by continuous approximation.

Put $D_\pm=\partial_t\pm\partial_z$. At an outgoing ray of delay $u$, the initial $D_-\partial_t q$ equals the initial acceleration. For the free matter derivative, over its short integration region the initial radius is $z_*-u+(1-v)t+O(u^2)$ and momentum and angles differ from their launch values by $O(u)$. Thus the term from the derivative of the envelope is
$$
 c_*\,p v\,[u-(1-v)t]_+^{p-1},
$$
times the momentum factor in (1). All omitted free terms contribute $O(u^{p+1})$ after time integration. This follows also for $p=2$ since the positive part is Lipschitz. Initial acceleration and transport together supply the weight
$$
 a(v)\left[u^p+\int_0^\infty p v\,[u-(1-v)t]_+^{p-1}\,dt\right]
 =u^p\,\frac{a(v)}{1-v}.
$$
The transverse azimuthal mean of $p_Ap_B X_{CD}p^Cp^D$ is $p_\perp^4 X_{AB}/4$. Consequently
$$
 D_-\partial_t q=\tfrac12 c_* r_*N_*^2 X_{AB}u^p\int b\,d\mu_{r_*}
 +O(u^{p+1}).
$$
At a detector separated from launch, the incoming integral for $D_+\partial_t q$ has length $O(u)$ and no free source, hence contributes only higher orders. Therefore $\partial_t^2q$ has half the displayed coefficient. The angular electric curvature has principal part $-\partial_t^2q/(2r_o N_o^2)$. Terms involving angular derivatives of mixed components have at most one time or radial derivative, and all frame metric terms are lower order. This proves (2).

[An independent axial derivation](AXIAL.md) checks signs and normalization in Regge–Wheeler gauge. [Propagation in vacuum](VACUUM.md) treats the limit at infinity separately. A finite-radius remainder estimate alone would not justify that limit. [The frozen susceptibility](NULL.md) explains why one cannot replace this material preparation by a plane null wave and expect the same measurement.
