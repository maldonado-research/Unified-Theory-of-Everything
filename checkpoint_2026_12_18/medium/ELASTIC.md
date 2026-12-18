# A material that distinguishes shear from timing

**Two clouds with the same density, pressures, clocks and static geometry can transmit tensor waves differently.** A covariant elastic action supplies an adjustable stress proportional to the angular strain. The choice $G=\rho/4$ cancels one local density term in the rescaled gravitational wave equation. The gravitational redshift and enclosed mass terms survive.

There is also an obstruction. In this material family, an angular perturbation of scalar type near an outer vacuum edge can grow arbitrarily fast in the fixed-geometry linear problem. The tensor calculation consistently excludes that sector. Physical use of this material beyond the tensor calculation would require further work on the edge.

## Four matter labels

Use the [static five-dimensional background](../budget/STATIC.md) with metric $-N^2dT^2+dr^2/F+r^2d\Omega_3^2$. Denote the round unit sphere metric by $\sigma$. Prescribe the radial density $\rho$, zero radial pressure and angular pressure $p_t=\rho r(\log N)'/3$ in the static frame. Work on a material annulus away from the center. Start with a smooth profile and vacuum margins. The linear tensor formulas extend to continuous profiles by direct substitution or smooth approximation.

Let $X$ be a radial scalar label and $Y$ a map into the unit three-sphere. Use the following invariants of their spacetime gradients,
$$
 b=\frac{g^{\mu\nu}\partial_\mu X\partial_\nu X}{F(X)},\qquad
 Q^i{}_j=X^2 g^{\mu\nu}\partial_\mu Y^i\partial_\nu Y^k\sigma_{kj}(Y),
 \qquad n=\sqrt{\det Q}.
$$
Restrict to spacelike independent label gradients. At $X=r$ and $Y$ the identity angular map, $b=1$ and $Q=I$. The function $F(X)$ is prescribed from the reference solution and held fixed under metric variations. All material coefficients below depend only on $X$. Write $A=\rho+p_t$, $G=\chi\rho$, $0\le G\le A$ and $0<c\le1$. Take $c=1/3$ in the examples. Define
$$
 I_m=-\int\sqrt{-g}\,W\,d^5x,\qquad
 W=\rho+\frac{\rho}{2}(b-1)+\frac{G}{2}(\operatorname{tr}Q-3)
 +(A-G)\frac{n^{1+c}-1}{1+c}. \tag{1}
$$
The reference profile and metric are built into the constitutive functions. This construction tests possible material responses. It supplies no microscopic derivation of the coefficients.

The stress is $T_{\mu\nu}=2\,\partial W/\partial g^{\mu\nu}-Wg_{\mu\nu}$. For purely angular $Q$ in identity labels, its mixed angular block is
$$
 T^i{}_j=GQ^i{}_j+\big[(A-G)n^{1+c}-W\big]\delta^i{}_j.
$$
At the reference state the energy density equals $\rho$, the radial pressure is $2b W_b-W=0$ and the angular pressure is $A-\rho=p_t$. To realize a static conserved background with nonzero $p_r$, replace the coefficient of $(b-1)/2$ by $\rho+p_r$ and use its actual $F,p_t$. The edge argument below uses $p_r=0$.

The prescribed equilibrium obeys $\nabla_\mu T^\mu{}_\nu=0$. By the diffeomorphism identity this divergence is the sum of the four field equations contracted with the corresponding gradients. The independent gradients imply all four label equations. In the benchmark $p_t/\rho<1/3$. There is a strict dominant energy margin wherever $\rho>0$, retained for sufficiently small rest-frame strains and velocities by continuity of the normalized stress. In the vacuum the constitutive coefficients vanish. Large deformations and regular time evolution through a moving edge are separate questions.

## Tensor response and signs

For the [tensor convention](../../checkpoint_2026_12_14/tensor/JUNCTION.md), let $\delta g_{ij}=2r^2h(T,r)\mathbb T_{ij}$ with transverse traceless angular harmonic $\mathbb T$. Hold all labels fixed. Then $\delta Q=-2h\mathbb T$, $\delta b=\delta n=\delta W=0$ and
$$
 \boxed{\delta T^i{}_j=-2G h\,\mathbb T^i{}_j.} \tag{2}
$$
Other mixed components have zero variation. In covariant components one must also vary the metric used to lower the index. A pure shear with angular metric path $r^2\sigma\exp(2h\mathbb T)$ has $n=1$ exactly and increases $W$ by $Gh^2\operatorname{tr}(\mathbb T^2)+O(h^3)$, checking the restoring sign.

The angular divergence of (2) vanishes. The background connection in a radial divergence contracts (2) with the angular identity and gives zero. In the variation of the connection contracted with the diagonal background stress, each block trace $\sum_{i\ {\rm angular}}\delta\Gamma^i{}_{i\nu}$ and its time and radial counterparts vanish because of tracelessness and the unperturbed orbit metric. Thus the linearized divergence vanishes and the unchanged labels solve their field equations. The calculation excites no scalar marker.

Write $dx/dr=1/(N\sqrt F)$, $k=\ell(\ell+2)$ and $\kappa_5^2$ for the gravitational coupling. Inserting (2) in the mixed tensor equation adds $2\kappa_5^2N^2G$ to the wave potential. For the dimensionless $h$ the fixed-region energy per harmonic up to normalization is
$$
 E=\frac12\int r^3\left[h_T^2+h_x^2+
 N^2\left(\frac{k}{r^2}+2\kappa_5^2G\right)h^2\right]dx .
$$
Differentiation gives the endpoint flux $[r^3 h_T h_x]$ for fixed endpoints. For $\Psi=r^{3/2}h$, the potential acquires $(r^{3/2})_{xx}/r^{3/2}$. Using $F=1+r^2-M/r^2$, $M'=2\kappa_5^2 r^3\rho/3$ and the zero-radial-pressure lapse gives
$$
 \frac{V}{N^2}=\frac{15}{4}+\frac{k+3/4}{r^2}
 +\frac{9M}{4r^4}+\kappa_5^2(2\chi-1/2)\rho .
$$
Even when the last term becomes negative, the displayed energy in $h$ is positive. At $\chi=1/4$ the explicit local density term cancels. The geometry, coordinates and interface still depend on the mass distribution. Neither this cancellation nor the choice of $\chi$ determines the scalar signal of the [shared trigger](../synchronization/00_READ_FIRST.md).

## Interior propagation speeds

Freeze coefficients at a positive-density point. In a static orthonormal frame and normalized material frame, let $(u,e)$ be radial and angular label perturbations, with $e$ a three-vector. Put $a=A/\rho$. For covector $(-\omega,k_r,v)$ the principal quadratic form of $W$ divided by $\rho$ is
$$
 (-\omega^2+k_r^2+|v|^2)u^2+
 [a(-\omega^2+k_r^2)+\chi|v|^2]|e|^2+
 c(a-\chi)(v\cdot e)^2 .
$$
Indeed $Q'=ev^t+ve^t$ and $Q''=2(-\omega^2+k_r^2+|v|^2)ee^t$ for a rank-one gradient variation. Differentiating $\log n=\operatorname{tr}\log Q/2$ gives the last two terms. There is no derivative coupling between $X$ and $Y$ in (1).

The radial label propagates at light speed. Both angular polarizations have unit speed along the radius. Purely tangential squared speeds are $\chi/a$ for the two transverse directions and $c+(1-c)\chi/a$ for the longitudinal direction. Mixed propagation follows by the displayed quadratic form. These speeds are causal in the interior. The zero-shear limit $\chi=0$ loses transverse angular stiffness. The case $\chi=1/4$ has positive stiffness. The coefficient of the kinetic term still vanishes with $\rho$ at the edge.

## Why interior causality is insufficient

Here the geometry is **fixed**. Take proper radial distance $\lambda$ with $d\lambda=dr/\sqrt F$ and a layer with outer edge $r=R$. Assume positive density arbitrarily close to the edge from within a terminal matter collar, and bounded smooth geometry there. Suppose $a,\chi$ have limits at the edge, with $a_R>1$. This holds for the static angular pressure in the example. Use the displacement of the spatial inverse label map on constant $T$ slices, as in the [earlier boundary analysis](../emitter/BOUNDARY.md). Working at fixed material labels places the entire factor $\rho$ outside each quadratic term, so no derivative of the taper is required.

Let $u$ be the radial displacement and $e$ the angular displacement in orthonormal components. Denote their spatial derivative matrix by
$$
 D=\begin{pmatrix}d&p^t\\v&S\end{pmatrix},\qquad t=\operatorname{tr}S .
$$
Here $d=u_\lambda$, $v=e_\lambda$, $p=\nabla_\Omega u/r$, $S=\nabla_\Omega e/r$. Additional frame terms of lower derivative order are omitted. In these variables the kinetic Hessian is $(u_T^2+a|e_T|^2)/N^2$ in units of the measure $\rho N r^3d\lambda\,d\Omega$. The spatial Hessian in the same units has derivative part
$$
 \begin{aligned}
 P(D)={}&d^2+|p|^2+a|v|^2+\chi|S|^2+c(a-\chi)t^2\\
 &-2a(dt-p\cdot v)+(a-1+\chi)(\operatorname{tr} S^2-t^2).
 \end{aligned} \tag{3}
$$
For example, to compute (3) take the second derivative at $\epsilon=0$ of $\det(I+\epsilon D)W/\rho$, using the radial entry and angular block of $(I+\epsilon D)^{-1}(I+\epsilon D)^{-t}$ for $b,Q$. The terms beyond (3) are bounded by a constant times $|(u,e)|^2+|(u,e)||D|$ in the collar. They come from geometry and the inverse coordinate map. The last line of (3) cancels for rank-one $D$. Dropping it in a weighted spatial energy would change the answer.

Take a normalized real scalar harmonic $Y_\ell$ with eigenvalue $-m^2=-\ell(\ell+2)$ and $Z=-\nabla_\Omega Y_\ell/m$. The two components
$$
 (u,e)=U(\lambda)(Y_\ell,Z),\qquad
 U=\zeta(\lambda)\exp[m(\lambda-\lambda_R)/R]
$$
give admissible trial functions. Use a fixed smooth cutoff $\zeta$ equal to one near the outer edge and zero off the collar on its inner side. The kinetic norm squared is $\int \rho N^{-1}r^3(1+a)U^2d\lambda$. Angular integration uses $\|Z\|_2=1$, $\operatorname{div} Z=mY_\ell$, and $\|\nabla Z\|_2^2=m^2-2$ by the Ricci identity. In particular $p=-m U Z/r$ while $v=U'Z$, so the mixed term has the negative sign. With $B=\chi+c(a-\chi)$ the angular integral of (3) is
$$
 (1+a)(U')^2+
 \left[(1+B)m^2-2(a-1+2\chi)\right]\frac{U^2}{r^2}
 -4a\,\frac{m}{r}U'U .
$$

Write $\mathcal R_\ell$ for the spatial Hessian divided by the kinetic norm squared. The normalized radial weight concentrates at $R$ since each shorter terminal interval contains positive mass with exponentially larger weight than every fixed region farther inward. Cutoff derivatives are exponentially suppressed by the same comparison. Lower derivative terms divided by $m^2$ vanish. Consequently
$$
 \boxed{\lim_{\ell\to\infty}\frac{\mathcal R_\ell}{m^2}
 =\frac{N_R^2}{R^2}\frac{2-3a_R+B_R}{1+a_R}<0.} \tag{4}
$$
Indeed $2-3a+B=-2(a-1)-(1-c)(a-\chi)$. The edge obstruction survives every $0\le\chi\le a$ in this family.

For precision, one realization of the linear dynamics takes the energy form closure of smooth displacements up to the two edges of a regular finite layer. At any fixed $\ell$ the radial squares in (3) are coercive after a shift by $C(1+m^2)$ times the kinetic norm squared, by Young's inequality. All coefficients and positive metric factors are bounded and $a\ge1$. The weighted derivative norm is closable by restriction to compact subintervals of positive density. This defines a semibounded self-adjoint spatial operator in each scalar harmonic sector. Equation (4) puts nonzero spectrum below $-\epsilon m^2$ for some fixed $\epsilon>0$ at all sufficiently large $\ell$. Initial displacement in that spectral subspace and zero initial velocity give growth of the kinetic-space norm by at least $\cosh(\sqrt{\epsilon}\,m T)$ for $T>0$. No uniform finite-time estimate with only polynomial losses in angular frequency holds for this realization.

The instability concerns the displacement sector in an ideal continuum with unbounded angular frequency. It neither produces linear tensor perturbations from scalar ones nor calculates growth in a self-consistently perturbed metric. A microscopic cutoff, changed edge stresses or different material law would need separate tests.

## A nearby material with a weighted energy estimate

The obstruction is sensitive to the physical edge stresses. Here is a variant that preserves $M(r)$ and admits a uniform angular estimate at fixed geometry. The pressures and lapse change. Use a single finite layer with smooth $\rho>0$ in its interior and monotone tapers to vacuum at both ends. Hold its profile and total mass fixed and take the thickness $\varepsilon$ of a pressure modification to zero. Work in the benchmark range $0\le p_{t0}/\rho<1/3$ with $p_{t0}$ the old angular pressure. Adapt the [edge tension idea](../emitter/TENSION.md) as follows.

At each end choose a smooth cutoff $\xi$ equal to one next to the edge and zero farther than $\varepsilon$ from it, with $0\le\xi\le1$. Choose a fixed smooth nonnegative bump $\psi$ of unit integral in a disjoint region of strictly positive density farther inward from that edge. Keep the two constructions separate. With prime denoting differentiation in areal radius, set
$$
 p_r'=-D_\varepsilon+\psi\int D_\varepsilon\,dr,\qquad
 D_\varepsilon=\frac{3\xi}{r}(p_{t0}+\rho/2)
$$
and integrate from that vacuum edge with $p_r=0$. The correction vanishes past its balancing bump. Monotonicity near vacuum and positivity on the remaining fixed compact interior give $|p_r|/\rho=O(\varepsilon)$ uniformly. For each fixed $\varepsilon$ the ratio even tends to zero at the edge. Use the full static equations
$$
 r\nu'=\frac{r^2+M/r^2+\kappa_5^2r^2p_r/3}{F},\quad
 p_t=p_r+\frac r3[p_r'+(\rho+p_r)\nu'],\qquad N=e^\nu .
$$
Normalize on the unchanged exterior. Then $p_t/\rho=(1-\xi)p_{t0}/\rho-\xi/2+O(\varepsilon)$, preserving the dominant energy condition for small enough $\varepsilon$. The lapse and its first derivative change by $O(\varepsilon)$.

Take the nonzero-radial-pressure version of (1), $c=1/3$ and $G=(\rho-p_r)/4$. The rescaled potential now contains $\kappa_5^2[2G-(\rho-p_r)/2]$ inside $V/N^2$ in place of the previous explicit density term. It still cancels. On compact radial intervals away from the center and horizons, at fixed degree, the potential in optical coordinates changes by $O(\varepsilon)$ if the coordinates are anchored in the same exterior. Indeed both $N$ and $r(x)$ change by that order, and the remaining fixed function of $r,M(r)$ is Lipschitz there. A finite-time interior tensor test with the same optical data therefore varies continuously, by applying the wave energy estimate to the difference with forcing given by the potential difference times one solution. This observation needs a common domain of dependence. It supplies no rate for an arbitrary moving-interface problem.

For the material estimate put $j=1+p_r/\rho$, $l=j+a-1$. In (3) replace $d^2+|p|^2$ by $j(d^2+|p|^2)$ and the factor $a$ of the mixed term by $l$. The radial kinetic term is multiplied by $j$. After angular integration the last term of (3) is of order zero by the Ricci identity. Also $\int |S|^2\ge\int(t^2-2|e|^2/r^2)$ by the curl and divergence identity on the sphere. In either terminal region with $\xi=1$ we have
$$
 j\to1,\qquad a\to\tfrac12,\qquad l\to\tfrac12,\qquad
 \chi\to\tfrac14,\qquad B\to\tfrac13
$$
uniformly as $\varepsilon\to0$. Thus $ja-l^2>0$ and $jB-l^2>0$. These are precisely the determinant tests for the $(p,v)$ and $(d,t)$ blocks, leaving room to retain a strictly positive fraction of $\chi\int |S|^2$ before applying the angular inequality.

Away from the terminal regions one can integrate the mixed term by parts. Indeed
$$
 \int_{S^3}(dt-p\cdot v)\,d\Omega
 =\frac1r\partial_\lambda\int_{S^3}u\,\operatorname{div}_\Omega e\,d\Omega .
$$
Split its coefficient with a smooth cutoff, keeping the pointwise block estimate near the edges and integrating the rest on a compact interior region. The derivative of the latter coefficient leaves only a first derivative times an undifferentiated field, controlled by Young's inequality. All other lower terms have the same bound. Adding a large multiple of the weighted displacement norm squared consequently makes the total energy equivalent to the weighted first-derivative and velocity norm including the displacement. Its time derivative is bounded by a constant times that energy for the static linearized equation with vanishing boundary flux. Grönwall gives a finite-time estimate independent of angular frequency. The constants can depend on the modified layer and need not stay bounded as $\varepsilon\to0$. This is an estimate for the material on a prescribed metric. Coupled Einstein evolution and nonlinear stability remain open.

The numerical tensor runs and the preceding optical inversion keep $p_r=0$. This variant is a separate construction.

## Reproduction

[The offline check](check_elastic.py) verifies the constitutive response, the restoring energy, the density coefficient, the acoustic form and the inverse displacement Hessian. For $R=4.69$, inner radius $4.67$, $M(R)=9.39599058433817/100$ and $M(r)/M(R)=10s^3-15s^4+6s^5$ with $s=(r-4.67)/0.02$, it integrates the derivative terms of the trial quotient using the spherical lapse.

| $\chi$ | $\ell=500$ | $\ell=5{,}000$ | $\ell=50{,}000$ | Limit (4) |
|---:|---:|---:|---:|---:|
| 0 | −0.683328 | −0.683601 | −0.683852 | −0.683887 |
| 0.25 | −0.608188 | −0.608468 | −0.608726 | −0.608763 |

Entries are divided by $\ell(\ell+2)$. This checks the leading trial term only. The values are neither exact growth rates nor a forecast of an experiment.

The check also tests the pressure modification on this profile with cutoff widths 4%, 2% and 1% of the layer thickness at each edge. It uses a beta $(4,4)$ transition on the outer half of each cutoff in distance measured from the vacuum endpoint, with the balancing bump 20%–30% of the thickness from that endpoint. On 20,001 evenly spaced radii the maximum $|p_r|/\rho$ decreases from about $9.46\times10^{-5}$ to $2.34\times10^{-5}$, with both determinant bounds positive in the terminal regions. These sampled checks illustrate the separate analytic estimate for small modifications.
