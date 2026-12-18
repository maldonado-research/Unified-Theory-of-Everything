# Does a collisionless sphere behave like a solid?

**A short shear probes a definite instantaneous stiffness. Its continuation as a constant elastic modulus fails for some smooth tensor data, already in the third time derivative of the stress.** Here the support consists of particles on circular geodesics with directions uniformly populated. This is a distinct choice of matter for the spherical geometry. It is not an identification of particles with the programmed source.

## What changes at fixed particle momenta

Use [the static geometry](../budget/STATIC.md) with lapse $N$, inverse radial metric $F$, spatial volume $dV=r^3\,dr\,d\Omega_3/\sqrt F$ and collar time $t$. Perturb the angular metric by $2r^2 H(t,r)T_{ij}(y)$ for a real transverse traceless harmonic on the unit three-sphere. Keep canonical covariant momenta $p=(p_r,p_i)$ as phase variables. For particle mass $m_0$ put
$$
 E=\sqrt{m_0^2+Fp_r^2+r^{-2}\gamma^{ij}p_i p_j},\qquad
 {\cal H}_0=NE,\qquad
 Q=\frac{T^{ij}p_i p_j}{r^2 E},\qquad
 \delta{\cal H}=-N H Q .
$$
Indices on $T$ use the unit sphere metric $\gamma$. See [the kinetic references](SOURCES.md) for the conventions. All calculations below are linear in the perturbation. The unperturbed phase measure $f_0\,d^4x\,d^4p$ counts particles on a time slice. It can include delta functions in momentum. Assume bounded energies away from zero on compact matter patches, smooth background coefficients there and a stationary distribution symmetric under momentum reversal. The matter density $\rho$ is energy per proper volume.

For $p_r=0$ write $p_{\hat i}=E v n_i$ in an orthonormal frame, $|n|=1$. Let $u=\langle v^2\rangle$, $w=\langle v^4\rangle$ with **energy** weighting, so $p_t=\rho u/3$. At fixed $f_0$ and fixed canonical momenta, vary the mixed angular stress, the moment of $p^i p_j/E$ per proper volume. The volume variation vanishes by tracelessness. The inverse metric gives $-2Hp_t T^i{}_j$. The inverse energy gives $+\rho H w\langle n_i n_j n_a n_b\rangle T^{ab}$ in the orthonormal frame. The isotropic fourth moment in three directions is the sum of the three delta pairings divided by 15. Thus
$$
 \delta T^i{}_j\big|_{f_0}=-2G_{\rm inst} H T^i{}_j,\qquad
 \boxed{G_{\rm inst}/\rho=u/3-w/15 .}
$$
The density and radial pressure have zero first variation from this metric change alone. Holding an orthonormal momentum distribution fixed instead would reset the particle state.

The inequalities $u^2\le w\le u$ give $4u/15\le G_{\rm inst}/\rho\le u/3-u^2/15$. Compare [the local term](SOURCES.md) $2G-\rho/2$ for zero radial pressure. It is positive for this instantaneous response whenever $u>15/16$. In the single-speed case positivity is equivalent to $u>(5-\sqrt{10})/2$. Circular geodesics at fixed radius actually require $u=rN'/N$, obtained by setting $\partial_r{\cal H}_0=0$ at fixed momenta. For the nonnegative enclosed masses in [the example annulus](../budget/STATIC.md), $4.67\le r\le4.69$, one has $1>u\ge4.67^2/(1+4.67^2)$. Thus $2G_{\rm inst}/\rho-1/2>0.01554$ for circular streams there. A spread in speeds at one radius can be considered in the instantaneous moment test, but generally loses circular equilibrium.

## A test that separates the two responses

Assume $H(0,r)=0$, $\dot H(0,r)=A(r)$, zero initial perturbation of the phase measure and a smooth linear tensor history. This test concerns a velocity perturbation. A prepared nonzero initial displacement or previously disturbed matter would require its own initial conditions.

Use the canonical Poisson bracket $\{a,b\}=a_x b_p-a_p b_x$ with sums over all four spatial pairs. Write $L b=\{b,{\cal H}_0\}$ and $a(t)=N H Q$. The change $f_1$ of the distribution in these fixed coordinates obeys
$$
 (\partial_t+L) f_1=\{f_0,a(t)\}.
$$
This term carries memory in addition to the fixed-distribution response. Since $a(0)=0$, one has $f_1'(0)=0$, $f_1''(0)=\{f_0,a_1\}$ and
$$
 f_1'''(0)=\{f_0,a_2\}-L\{f_0,a_1\},\qquad
 a_j=\partial_t^j a(0).
$$
The single brackets are odd under reversal of all momenta. They contribute zero to the mixed spatial stress. Thus the instantaneous law agrees through the second derivative. These identities also follow weakly by transporting the initial measure along characteristics and differentiating against smooth tests.

Let $P^i{}_j$ be the stress moment of $f_1$ alone. Project against the initial velocity using
$$
 B(t)=\int dV\,N A T^j{}_i P^i{}_j(t)=\int a_1 f_1(t)\,d^4x\,d^4p .
$$
Take $A$ compactly supported in an open smooth patch of positive density. Integrating by parts twice with canonical phase volume gives
$$
 B'''(0)=\int f_0 \{a_1,\{a_1,{\cal H}_0\}\}\,d^4x\,d^4p .
$$
On $p_r=0$, $\partial_{p_r}a_1=\partial_{p_r}{\cal H}_0=0$. The only term with two radial derivatives of $A$ is
$$
 (NQ)^2 (\partial_{p_r}^2 {\cal H}_0)(A')^2
 =\frac{N^3 F}{E}Q^2 (A')^2 .
$$
Indeed the possible $A''$ multiplies $\partial_{p_r}a_1$, and angular brackets do not differentiate $A$ in radius. Averaging $Q^2/E$ over particles yields
$$
 B'''(0)=\int dV\,\frac{2N^3 F\rho w}{15}\,T^{ij}T_{ij}(A')^2
  +O\!\left(\int dV (|AA'|+A^2)\right).
$$
The error constant is independent of the radial test on that fixed patch, with angular degree fixed. Choose $A=\chi(r)\sin(jr)$ for a fixed nonzero smooth bump and increasing $j$. The positive term grows as $j^2$ by averaging the squared cosine, while the error grows at most linearly. Hence $B'''(0)>0$ for all sufficiently large $j$. A general pointwise instantaneous modulus matching every first derivative would have to equal $G_{\rm inst}$ and would miss this term.

This is an obstruction to a universal algebraic replacement of the streams. It gives no uniform time interval as $j$ increases, no damping sign over a full pulse, and no prediction of the received amplitude. A finite-time test requires the transported distribution coupled to the metric. [Checks](check_sources.py) cover the angular moments, stress variation and radial bracket coefficient.
