# What isotropic pressure determines

For a regular spherical equilibrium, knowing every component of the static stress tensor at every radius can still leave the angular momentum distribution undetermined. This possibility has precedents in both Newtonian and relativistic dynamics. The checks here concern two explicit positive **massive** examples, the interpretation of a proposed converse, and a way to distinguish the examples locally.

## A direct Newtonian precedent

[Dejonghe (1987), §4, Eqs. (49)–(54)](https://doi.org/10.1093/mnras/224.1.13) already gives the key construction. For a Newtonian Plummer sphere with relative potential $\psi$, the combination $\gamma=\psi^2(1+r^2)$ equals one on the physical curve. Multiplying the augmented radial pressure by $1+a(1-\gamma)^n$, $n\ge2$, keeps its value and first partial derivatives there. This preserves the density and both velocity dispersions. Dejonghe also compares line profiles. In our notation $(1-\gamma)^2=\psi^4[y-(\psi^{-2}-1)]^2$ with $y=r^2$. The square in [the sphere example](SPHERE.md) follows exactly this idea. The relativistic density identity, energy weights, positivity checks and self-gravitating backgrounds require their own calculations.

[An, §4.3](https://arxiv.org/pdf/1104.0014v2) discusses freedom in the Jeans moment hierarchy and the additional relations imposed by separability. [An, Eqs. (40)–(48)](https://arxiv.org/pdf/1201.6113v1) develops the Newtonian augmented density and fractional calculus approach. Specifying a function of two independent variables supplies much more information than specifying its value and first derivatives on one curve.

## Relativistic precedents and scope

* [Rein, §2](https://arxiv.org/pdf/gr-qc/9304028v1) uses energy and squared angular momentum to obtain the static Einstein system. [Martín-García and Gundlach, §III, discussion after Eq. (42)](https://arxiv.org/pdf/gr-qc/0112009v1) already argue by function counting that many distributions can give the same static spacetime and stress. Their static discussion includes massive particles. [Gundlach, discussion near Eq. (23)](https://arxiv.org/pdf/1610.08908v2) explains a separate simplification for massless particles, whose paths are unchanged by scaling the momentum. A nonzero rest mass removes that scaling freedom.
* [De Rijcke, Verbeke and Boelens](https://arxiv.org/pdf/1410.4110v1) treat inversion for momentum-isotropic distributions. Their introduction, near Eq. (5), credits Buchdahl's background and Fackerell's earlier distribution for it. Their conclusion about the Plummer limit is specific to the family they study. In [the Buchdahl example](BUCHDAHL.md) the energy-only background comes from inverting the prescribed metric pressure. The second distribution varies with momentum direction. It falls outside the particle isotropy hypothesis of [Harada and Thaller, Definition 3.1](https://arxiv.org/pdf/1806.10539v3).
* [Asami and Yoo, Eqs. (9)–(11)](https://arxiv.org/pdf/2103.13714v4) provide a comparison for computing relativistic moments in a thermal AdS equilibrium. Both examples here use zero cosmological constant and an asymptotically flat metric.

## Testing the converse in a fixed convention

[Gauy and Ramos-Caro, arXiv v1, §III B, Proposition 1](https://arxiv.org/pdf/1707.08666v1) state an equivalence between $P_\theta=kP_r$ and a distribution $\mathcal F(E,L)=\xi(E)L^{2(k-1)}$. Their [published abstract](https://doi.org/10.1103/PhysRevD.97.064012) explicitly includes asymptotic flatness in the necessity claim. The proof comparison below refers to the preprint on pp. 5–6. It tests the reading in which the pressure condition applies to the **energy-integrated** stress of one solution.

Set the rest mass to one, use the clock at infinity and write $\sigma$ for their isotropic radius. Their metric functions give $x=A$ and areal radius $r=\sigma\sqrt B$. With $J=L^2$ our $f(E,J)$ corresponds to $\mathcal F(E,L)$. Their Eqs. (16), (18), (24) and (25) give the limits and weights
$$
 L_* = r\sqrt{E^2/x-1},\qquad D=\sqrt{L_*^2-L^2},\qquad
 (P_r,P_\theta)=\frac{4\pi}{r^3\sqrt x}
 \int_{\sqrt x}^1 dE\int_0^{L_*}dL\,\mathcal F(E,L)
 \left(LD,\frac{L^3}{2D}\right).
$$
Here $P_\theta$ is one tangential pressure. For the finite sphere the upper part of the energy integral is empty of matter after the clock rescaling. For the Buchdahl sphere occupied energies extend up to escape. In both examples $L^2\mathcal F\to0$ at $L=0$.

At fixed $E$, a monomial $L^{2j}$ yields radial and tangential angular integrals
$$
 I_j=\tfrac12 L_*^{2j+3}\mathrm B(j+1,3/2),\qquad
 T_j=(j+1)I_j,\qquad j>-1.
$$
This confirms the sufficient direction for $j=k-1$, $k>0$, whenever the moments exist. The step just after (24)–(25) imposes the pressure ratio on the inner integral at each energy. The relation between the final pressures alone allows cancellation between energies.

For example take $k=1$ on the Buchdahl background. Per unit $\alpha$, at each $x_0<q=E^2<a$ the difference of the inner integrals is
$$
 E\,[\delta g_1 I_1+2\delta g_2 I_2]
 = E I_1 \left[\delta g_1+\frac87 L_*^2\delta g_2\right].
$$
Since $\delta g_2>0$ and $L_*^2$ takes different positive values close to the center at that fixed energy, this difference cannot vanish for every radius. After energy integration it is exactly zero at every radius by
$$
 \delta(P_\theta-P_r)=y\,\partial_y\delta P=2hy[y-Y(x)]=0
 \quad\text{on }y=Y(x),\qquad h=H(a-x)_+^8/x^4.
$$
The background has positive pressure at every finite radius. The $k=1$ example therefore violates necessity under the integrated reading even in the $n=2$ geometry of that paper. A requirement imposed separately at every energy would be stronger. This comparison leaves the explicit power-law solutions and their sufficiency intact. Independent review of the assumptions and proof would be valuable.

## Which data could resolve the ambiguity?

For a [circular population](CIRCLES.md) at fixed radius the density is a normalized great-circle average of orbit normals. [Quellmalz et al., Eq. (10) and Theorem 2](https://arxiv.org/pdf/2303.05179v1) give its harmonic eigenvalues and half-derivative smoothing on even functions. [Aramyan, Theorem 1](https://arxiv.org/pdf/2411.05365v1) uses an additional cosine-weighted transform for point recovery of general continuously differentiable functions. The stationary population with radial motion has a different inverse problem.

The [local tidal calculation](AXIAL.md) prescribes an initial deformation inside matter. A possible numerical test would compare two sampled distributions on the same mesh, verify initial stress agreement and measure the difference in the initial tidal derivatives as sampling and resolution improve. [Wu and Most, Eq. (16) and §III D](https://arxiv.org/pdf/2611.12831v1) describe stress deposition and relativistic cluster tests. [Fier et al., abstract](https://arxiv.org/pdf/2608.12540v2) consider an approximate inspiral radiation model with a halo around a black hole. The identical static metrics here imply identical test geodesics. Waveform distinguishability would require an additional dynamical argument.

## Search and project inventory

On 30 December 2026 UTC, 20 bounded literature searches returned 200 ranked hits from 113 distinct arXiv identifiers. Twenty-two PDFs were retrieved and 13 supplied comparisons above. The [record](CONTEXT.json) includes queries, versions, selected passages, two publisher checks and a limited INSPIRE citation lookup. Recent manuscripts are treated as preprints. This search establishes no priority.

Compared with [the previous inventory](../../checkpoint_2026_12_30/solid/CONTEXT.json), HDblast advanced three commits and this research repository two. The other five tracked GitHub main branches were unchanged. Two creator-name searches of public Zenodo metadata agreed on 251 versions across nine concepts. Of these, 241 matched the ORCID search and ten remain name-only matches. The additions were [the previous gravitational echo edition](https://doi.org/10.5281/zenodo.25775545) and [the HDblast switch control](https://doi.org/10.5281/zenodo.25775931). Coverage was metadata and selected project texts.

The useful connection is experimental design. In [the switch calculation](https://github.com/maldonado-research/HDblast/blob/45cb1883ea10bde60f8109b33667f42b3c996d36/research/HDBLAST_ACTIVE_20261230/README.md) an undriven control can imitate a driven timing score. Here the two preparations match the full static metric and stress before probing a higher moment. The projects supply separate physical examples. The shared control principle provides no empirical evidence for either model.

[Offline checks](check_context.py) reproduce the three angular integrals and verify counts in the saved record.
