# Can the same static cloud give opposite signs for a shear term?

**Yes, if spherical symmetry is imposed on the stress and metric while the particle distribution may have less symmetry.** Two stationary clouds below agree in every component of their equilibrium stress at each point. A short shear distinguishes them. For one tensor pattern the local matter contribution to the instantaneous wave potential changes sign. Averaging over five patterns hides the difference.

The example varies the angular population in [the original circular streams](../../checkpoint_2026_12_18/medium/STREAMS.md). Their isotropic result continues to hold when full spherical symmetry is imposed on the distribution itself. A related question arises in [HDblast's angular calculation](https://github.com/maldonado-research/HDblast/blob/e46b423b195f3d8e43e083ed32fe7d733c64be11/research/HDBLAST_ANGULAR_RESPONSE_20261228/angular.md), where some scalar-field perturbations leave the stress unchanged to first order. Here the particles have a different dynamics and the equality of equilibrium stresses is exact at finite reweighting.

## A conserved direction on each orbit

Use the [static metric](../../checkpoint_2026_12_18/budget/STATIC.md) with round angular three-spheres, lapse $N(r)$ and a positive-density patch of massive circular streams. At each radius the squared speed is $u=r N'/N$ with $0<u<1$. On the unit three-sphere take an orthonormal left-invariant frame $e_i$ of $SU(2)$, oriented so that $\nabla_{e_i}e_j=\epsilon_{ijk}e_k$. In the physical metric the orthonormal angular frame is $e_i/r$. Write $n_i$ for the unit direction of motion in that frame.

A circular geodesic projects to a constant-speed great circle. Its direction components are constant since $\sum_{ij}\epsilon_{ijk}n_i n_j=0$. This construction provides a consistent choice of axis over the entire sphere. Reweight the uniform distribution at each position by

$$
 d\nu_b(n)=(1+b(r)P_4(z))\frac{d\Omega_n}{4\pi},\qquad
 z=n_3,\qquad P_4(z)=\frac{35z^4-30z^2+3}{8},\qquad 0\le b\le 1 .
$$

Here the integration is over a **two-sphere of tangent directions**. The multiplier is at least $4/7$, is even under reversal, and is constant along each characteristic. It therefore preserves stationarity even for a measure supported on exactly circular momenta. One may taper $b$ smoothly outside the test patch. Orthogonality to polynomials of degree below four gives

$$
 \langle 1\rangle_b=1,\quad \langle n_i\rangle_b=0,\quad
 \langle n_i n_j\rangle_b=\delta_{ij}/3.
$$

Density $\rho$, zero flux, zero radial pressure and angular pressure $\rho u/3$ all agree. Thus the same static solution of Einstein's equations works for both distributions. The preferred axis enters the fourth moment.

## Which shear resolves the ambiguity?

Let $T$ be a constant symmetric trace-free matrix in the unit frame. Its divergence vanishes by antisymmetry of the connection. With $C_i e_j=\epsilon_{ijk}e_k$, the rough Laplacian is $\sum_i[C_i,[C_i,T]]=-6T$. These are five independent degree-two transverse traceless harmonics on $S^3$. Only this five-dimensional family is used.

For angular metric change $2r^2 H T$, vary the mixed stress at fixed canonical momenta and particle measure. Raising an index contributes $-2\rho u H T/3$, and varying inverse particle energy contributes the fourth moment. In this family,

$$
 \frac{\delta T^i{}_j}{\rho H}
 =-\frac{2u}{3}T^i{}_j+u^2\langle n_i n_j(n^\top T n)\rangle_b,\qquad
 \langle n_i n_j(n^\top T n)\rangle_b=c_T T^i{}_j
$$

for each eigenpattern below. The trace vanishes because the second moment is isotropic. With $x=n_1$ and $y=n_2$, direct integration gives

| Quadratic form $n^\top T n$ | Multiplicity | $c_T$ |
|---|---:|---:|
| $3z^2-1$ | 1 | $(42+12b)/315$ |
| $2xz$, $2yz$ | 2 | $(42-8b)/315$ |
| $x^2-y^2$, $2xy$ | 2 | $(42+2b)/315$ |

For example, $T=\operatorname{diag}(-1,-1,2)$ has squared norm six, so $c_T=\langle(3z^2-1)^2\rangle_b/6$ using $dz/2$ for the unweighted axial average. The weighted sum of the five eigenvalues is always $2/3$. Thus their mean is always the uniform value $2/15$.

Write $\delta T^i{}_j=-2G_T H T^i{}_j$. In the [tensor wave equation](../../checkpoint_2026_12_18/medium/SOURCES.md) the local matter term at zero radial pressure, divided by the positive gravitational coupling and density inside the potential bracket, is

$$
 D_T=\frac{2G_T}{\rho}-\frac12
 =\frac{2u}{3}-u^2 c_T-\frac12 .
$$

* At $b=0$ all five give $D_T>0.01554$ on the original annulus $4.67\le r\le4.69$ since $u\ge4.67^2/(1+4.67^2)$ and $D_T$ is increasing there.
* At $b=1$ the first gives $c_T=6/35$. Its $D_T$ increases throughout $0<u<1$ and even its limit at $u=1$ is $-1/210$. The other four remain positive on the annulus.

The shear modulus itself stays positive. For a metric history starting with $H=0$ and undisturbed streams, the kinetic source is proportional to the metric perturbation and its spatial derivatives, so the initial stress derivative reads out this instantaneous law. Later transport can change the response. The sign of this one contribution determines neither stability nor the sign of an echo.

## The same test with moving particles

The splitting has a retarded extension for **identical imposed histories** $H(t,r)$, starting with unperturbed particles. Here $t$ denotes collar time and $T$ still denotes a tensor. Use unit rest mass and the radial coefficients $D=\mathcal H_{pp}$ and $K=\mathcal H_{rr}$ of [the orbit calculation](STABILITY.md). Let $J_i$ be canonical angular momentum evaluated on $e_i$, $j=|J|$, $n=J/j$, and $p$ the canonical radial momentum. Define
$$
 E=\sqrt{1+Fp^2+j^2/r^2},\quad C=\frac{N j^2}{E r^2},\quad
 g_T(n)=n^\top Tn .
$$
The Hamiltonian is $N E-C H g_T$ to first order. The brackets $\{J_i,J_j\}=-2\epsilon_{ijk}J_k$ imply $\dot j=0$ since $j^2$ commutes with every $J_i$. All coefficients in this frame are independent of the angular position. For fixed initial $J,r,p$ the motion on $SU(2)$ is a common right translation of initial positions and preserves the uniform volume measure.

The perturbed direction obeys $\delta\dot n=-(4CH/j)n\times(Tn)$. Its mean vanishes by isotropy of the second moment. The variation of $\langle n_i n_j\rangle$ from this drift also vanishes, since the integrand is odd. The angular drift can therefore be dropped **in the linear stress**, even when individual directions turn. Radial motion takes the form $\delta r=g_T q$, $\delta p=g_T l$ with
$$
 \dot q=D l,\qquad \dot l=-Kq+(CH)_r,\qquad
 q(t)=D\int_0^t\frac{\sin(\kappa(t-v))}{\kappa}(CH)_r(v)\,dv,\qquad \kappa^2=DK.
$$
Use the continuous zero-frequency limit or hyperbolic continuation. Partial radial derivatives are taken at fixed $(p,J)$ before evaluation at $p=0$, $j=j_c(r)$. For example in unit-radius AdS, $(CH)_r=r^2 H_r-2rH/(1+r^2)$ on the circle. The displacement and radial velocity have zero mean since $\langle g_T\rangle=0$, and their vector moments vanish by reversal.

Write the complete mixed stress variation as $\tau_T T^i{}_j$. Put $dV_r=r^3 dr/\sqrt F$. For any smooth radial test $U$ supported in the patch the result is

$$
 \int dV_r\,N U\,\tau_T
 =
 \int dV_r\,N U\,\rho H\left(-\frac{2u}{3}+u^2 c_T\right)
 +\int dV_r\,\frac{\rho}{E}\,c_T\,(CU)_r q .
$$

To see the last term, the stress tested with $NUT$ gives the single-particle observable $CUg_T$ at zero metric perturbation. Its radial derivative multiplies $g_T q$, while its $p$ derivative vanishes on the circle. The direction derivative averages to zero by the drift argument. Multiply by the particle number density $\rho/E$ and divide by $T:T$. This gives $c_T=\langle g_T^2\rangle/(T:T)$ and includes transport of the radial volume density without differentiating a sharp profile.

Label responses by $m=0,1,2$ in table order. The same $q$ occurs in each row and $c_0+c_1=2c_2$. Thus **$\tau_0+\tau_1=2\tau_2$** as radial distributions at every time, even for a varying $b(r)$. The mean over the five tensor patterns reproduces the uniform response. Replacing $P_4$ by any even Legendre polynomial of degree at least six leaves all five individual responses unchanged, because the largest moment tested has degree four. This is a limitation of these five probes. Comparing self-consistently propagated waves would generally give different histories $H$, outside the premise of the identity.

[Exact checks](check_context.py) evaluate the connection, all five tensor images, drift averages, the AdS force and equilibrium moments using normalized spherical monomial integrals. The checks also verify counts in the saved search record offline.

## Relation to the literature

* [Asami et al., Eqs. (3.1)–(3.5)](https://arxiv.org/pdf/2210.17112v2) construct stationary AdS$_5$ Vlasov distributions from conserved quantities. Their exponential example has a Maxwell–Jüttner limit at zero rotation. Our support is singular in momentum. [Sokołowski and Golda, Eqs. (7)–(9)](https://arxiv.org/pdf/1602.07111v1) prove common ambient circle radius for timelike geodesics of pure AdS. That argument does not guarantee common periods once matter changes the lapse.
* [Clarkson and Maartens, Eqs. (2.4)–(2.12)](https://arxiv.org/pdf/2610.04284v1) organize the stress tensor into the first three angular multipoles. The same dimension of direction space occurs here because the particles have zero radial momentum. [Flauger and Weinberg, Eq. (22)](https://arxiv.org/pdf/1801.00386v1) obtain a retarded anisotropic stress from massive collisionless particles in cosmology. Their streaming kernel depends on that background.
* [Böhmer and Harko, §3.2](https://arxiv.org/pdf/0705.1756v2) restrict the nonradial cluster analysis to the Newtonian case. [Günther, Rein and Straub, Theorem 1.2](https://arxiv.org/pdf/2204.10620v1) establish linear stability for certain small Vlasov shells around Schwarzschild in spherical symmetry. Neither settles relativistic tensor stability in five dimensions.
* [Zhao and Pani, §V](https://arxiv.org/pdf/2606.11380v4) find tidal response especially sensitive to pressure anisotropy in their black-hole environments. [Hu, Lan and Guo, abstract and §5](https://arxiv.org/pdf/2610.03798v2) find frequency mixing from periodic shell motion. Here equilibrium pressure and shell position agree between the two preparations. A numerical follow-up could sample both populations with paired opposite directions and compare stress derivatives before comparing waveforms. [Wu and Most, Eq. (16) and §III D](https://arxiv.org/pdf/2611.12831v1) provide an example of particle stress deposition and cluster tests in three spatial dimensions.

## Scope of the comparison

On 30 December 2026 UTC, 13 literature searches returned 130 ranked hits from 89 distinct arXiv identifiers. Sixteen PDFs were retrieved and nine supplied the comparisons above. Recent manuscripts are treated as preprints. The [record](CONTEXT.json) preserves the queries, selected sections and public project metadata.

Compared with [the previous inventory](../../checkpoint_2026_12_28/response/CONTEXT.json), HDblast advanced 32 commits and this project two. The other five GitHub main branches were unchanged. Two Zenodo creator-name searches agreed on 249 public versions across nine concepts. Of these, 239 matched the ORCID search and ten remain name-only matches. The 14 additions comprised [the pressure relaxation edition](https://doi.org/10.5281/zenodo.25701682) and 13 HDblast records including [angular response](https://doi.org/10.5281/zenodo.25702407) and [the fourth level](https://doi.org/10.5281/zenodo.25743776). The comparison covers metadata and selected passages. It establishes no priority or experimental support.
