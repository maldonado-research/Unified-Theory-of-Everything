# Can matter supply the wave?

**The answer changes if a source is allowed to carry mass before the experiment.** A conserved stress that appears and disappears in a compact part of the empty core cannot satisfy the null energy condition unless it vanishes. A pre-existing spherical distribution, by contrast, can support a prescribed finite-time stress perturbation satisfying the dominant energy condition at leading order. The latter changes the spherical preparation. It also requires the right timing and angular pattern in advance.

We give both arguments below. The construction is an existence test with freely specified **conserved stress**, a broader class than dust or a specified matter action. It does not prove that the material of the original launch can do this.

## 1. An isolated flash in the vacuum core

Use the universal cover of five-dimensional anti-de Sitter spacetime, with curvature length one, signature $-++++$ and
$$
 g=-f\,dT^2+dr^2/f+r^2d\Omega_3^2,\qquad f=1+r^2.
$$
Consider a symmetric conserved stress $S$ with compact support in spacetime strictly inside the donor, with no boundary exchange. Include the complete history that generates the signal. Work to first order about a vacuum, with the cosmological constant on the geometric side. If $S(k,k)\ge0$ for all null $k$, then **$S=0$**. The stress need not be spherical.

Take $X=-T\partial_T+(r/4)\partial_r$. The tensor $\pi=\mathcal L_X g/2$ has orthonormal components
$$
 \pi_{\hat a\hat b}=
 {\rm diag}\left(1-\frac{r^2}{4f},\frac1{4f},\frac14,\frac14,\frac14\right).
$$
The first component equals the sum of the last four. With $e_0$ future unit time and $e_j$ the spatial unit vectors,
$$
 0=\int \nabla_a(S^{ab}X_b)d{\rm vol}
 =\frac12\int\sum_{j=1}^4\pi_{jj}
 \big(S(e_0+e_j,e_0+e_j)+S(e_0-e_j,e_0-e_j)\big)d{\rm vol}.
$$
All four weights are positive. For continuous stress every summand vanishes. This gives $S_{0j}=0$, $S_{jj}=-S_{00}$ and the null condition in arbitrary directions then makes $S_{ij}+S_{00}\delta_{ij}$ positive semidefinite with zero diagonal. Hence $S$ is proportional to $g$. Conservation makes the factor constant and compact support makes it zero. The center follows by continuity. Any stress with flux through the donor, nonzero endpoint stress or a nonvacuum zeroth-order background needs a separate test.

This argument constrains a **matter source** in the core. A freely specified vacuum gravitational wave carries no such first-order matter stress. It is not excluded. With zero initial metric perturbation and no incoming radiation, the homogeneous linear evolution cannot produce the required nonzero wave.

## 2. A retarded construction with a signed source

Choose the [smooth material law](../causal/GATE.md) and a short enough target interval with a quiet leading front. The [construction on the initial slice](PREPARATION.md) gives smooth compact vacuum data for a scalar mode in a radial band separated from the center and the dust. Take $T=0$ at the last emission event on the dust. Propagate the data backwards as vacuum for a short time $b$. Keep the enlarged support away from both boundaries. This is possible by finite propagation speed in $\chi=\arctan r$ and local [metric reconstruction](../scalar/MASTER.md). Only the auxiliary solution is propagated backwards.

Let $h$ be this vacuum metric perturbation in a fixed local gauge, $q(T)$ a smooth cutoff equal to zero before $-b$ and one in a neighborhood of and after zero. Define
$$
 \kappa_5^2 S=\delta(G-6g)[q h] .
$$
The linearized Bianchi identity on this Einstein background gives $\nabla^a S_{ab}=0$. The stress is supported during the switch, where derivatives of $q$ enter. The field $qh$ now has a quiet past and the required future in the core. After $T=0$ use the prescribed dust and receiving-layer junctions for the angular mode. The construction is local in time through the last required crossing. A nonzero gauge-invariant wave from zero early data implies nontrivial $S$. Section 1 forces this signed source to violate the null energy condition somewhere. Multiplying a metric by a time cutoff is a way to design a source, and the answer can depend on the original gauge and the switch.

## 3. Supporting matter with a sharp cost in a restricted family

Allow a static spherical stress in the core. At leading order take
$$
 D_{\hat a\hat b}=\rho(r)\,{\rm diag}(1,0,p,p,p),\qquad
 p=\frac{r^2}{3f}.
$$
The radial conservation equation is $\rho f'/(2f)-3p\rho/r=0$. At test-particle level this particular distribution has an interpretation. Circular geodesics on great circles have $(d\alpha/dT)^2=f'/(2r)=1$. Their local speed squared is $r^2/f<1$. Isotropic tangential directions with equal counter-streams give just $D$. This describes the stationary part alone.

For a small positive parameter $\delta$ use total stress $\delta(D+S)$ to first order. The dominant energy condition requires nonnegative contraction on every pair of future causal vectors. It suffices by convexity to test $\ell=(1,n)$ and $k=(1,m)$ for arbitrary unit spatial vectors. Thus the exact least radial profile in this class for a given switch is
$$
 \boxed{\rho_*(r)=\max\left\{0,
  \sup_{T,\Omega,n,m}
   \frac{-S(\ell,k)}{1+p\, n_{\rm tan}\cdot m_{\rm tan}}\right\}.}
$$
The denominator is at least $2/3$. For either sign of the angular perturbation with the same positive cloud replace the numerator by $|S(\ell,k)|$. The envelope is finite, continuous and zero outside the radial support. Smooth majorants with arbitrarily little extra integrated mass exist by uniform approximation and adding a small bump on a collar of that support. They can have a strict margin wherever the switched stress acts. The spherical mass parameter per unit $\delta$ has infimum
$$
 M_*=\frac{2\kappa_5^2}{3}\int_0^\infty r^3\rho_*(r)\,dr>0 .
$$
Strict positivity follows from Section 1 for the nonzero signed source. This is an infimum over stationary supporting densities **holding the signed source fixed**. It is not the [master field norm](MINIMUM.md) or a universal mass price. We have not evaluated $M_*$ numerically for the reconstructed metric.

For the mass convention, the spherical metric $-e^{2\nu}dT^2+dr^2/F+r^2d\Omega_3^2$ has
$$
 F=1+r^2-M(r)/r^2,\qquad
 M'=\frac{2\kappa_5^2}{3}\,r^3\delta\rho,\qquad
 \nu'=\frac{r+M/r^3}{F}
$$
from the temporal and radial Einstein equations with zero radial pressure. Conservation sets the tangential pressure to $\delta\rho\,r\nu'/3$. This supplies even an exact static family for the **spherical** part for small mass, with the stated linear limit. The angular switch is only a linear construction. In particular the full stress may have tension or flux with no description as freely moving positive particles.

## 4. What must change at the donor

Require a vacuum collar between the cloud and donor through the last required crossing. In the central [numerical example](NUMERICS.md) the outer edge of the data is near $4.68849$ while the donor stays above $4.6941$ on the contact window. A sufficiently short switch and small collar fit. For example the causal enlargement of the outer radius $4.689$ over $0.00003$ in interior static time stays below $4.690$. An earlier donor must remain separated over that brief strip. The spherical emission history during the strip is not reconstructed.

Write $M_c$ for the actual small mass parameter of the entire cloud. Keeping the exterior mass $\mu$, emission radius $R_e$ and proper radial velocity $k_e$ fixed gives the retuned pressureless donor mass
$$
 m_{\rm new}=\frac{R_e^2}{2}\left(
 \sqrt{1+R_e^2-M_c/R_e^2+k_e^2}
 -\sqrt{1+R_e^2-\mu/R_e^2+k_e^2}\right)
 =m-\frac{M_c}{4\sqrt{1+R_e^2+k_e^2}}+O(M_c^2).
$$
This follows from the [spherical jump](../return_wave/DONOR.md). The original dust mass cannot also remain fixed at those data. At first order the spherical adjustment does not mix with the nonzero harmonic on a spherical background. Changes to the dust trajectory or propagation coefficients from this small mass enter the **angular** response at second order. The cloud can be used in the two identical copies of the core with the same symmetry as the original model.

Thus a prearranged, conserved source satisfying the leading dominant energy condition is possible if the material budget can change. It does not arise from an initially empty core under that condition. The new budget, timing, stresses, and angular correlations require independent physical justification. A closed evolution law producing this stress, coherent matching through the earlier emission, and nonlinear control are open. [Algebra and controls](check_source.py) test the identities and examples. They cannot determine whether such matter exists in nature.
