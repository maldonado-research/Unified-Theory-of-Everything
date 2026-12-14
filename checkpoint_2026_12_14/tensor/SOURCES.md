# Tensor waves on a moving boundary

The tensor equation and the junction law are established results. The model-specific questions are which stress perturbations the proposed material can support and how much a moving shell can amplify initial data before it turns. The dates below identify arXiv versions, and page numbers count PDF pages.

## What fixes the equation and the boundary

[Kodama, Ishibashi and Seto, 7 August 2000](https://arxiv.org/pdf/hep-th/0004160v3), pp. 3–4 and 9–10, Eqs. (19)–(23) and (90)–(93), use $\delta g_{ij}=2r^2h\,T_{ij}$ for a transverse traceless tensor harmonic. Their $H_T=h$ is gauge invariant. A displacement of the brane has no tensor component. With reflection symmetry, the normal derivative of $h$ is $-\kappa_5^2\pi_T/2$ in their orientation. Here $\pi_T$ is the perturbation of the **mixed-index** anisotropic stress. In particular, the variation of an isotropic pressure times the spatial metric must not be counted as a tensor source. Zero $\pi_T$ gives a normal Neumann condition. This step depends on the material model.

[Kodama and Ishibashi, 30 September 2003](https://arxiv.org/pdf/hep-th/0305147v3), p. 13, Eqs. (5.3)–(5.6), give a useful normalization check. In five dimensions, put $F=1+r^2-\mu/r^2$, $dx/dr=1/F$, and use bulk time $T$. The vacuum equation for a single tensor coefficient is
$$
 h_{TT}-r^{-3}\partial_x(r^3 h_x)+\frac{F}{r^2}(k_T^2+2)h=0.
$$
In terms of $\psi=r^{3/2}h$ the ordinary one-dimensional wave potential is
$$
 V_T=F\left[\frac{15}{4}+\frac{k_T^2+11/4}{r^2}+\frac{9\mu}{4r^4}\right].
$$
The absence of a tensor displacement does not eliminate the scalar bending problem in a different sector.

**The first physical degree on a unit three-sphere is two.** [Lindblom, Taylor and Zhang, 23 September 2017](https://arxiv.org/pdf/1709.08020v1), Table 1 on p. 4 and Eqs. (39)–(40), (45)–(47) on pp. 7–8, construct the two tensor families 4 and 5. Denote their total degree $k$ by $\ell$. Then $k_T^2=\ell(\ell+2)-2$ with $\ell\ge2$, so $k_T^2+2\ge8$. Some master-equation references print the lower limit as one, including Eq. (5.2) of Kodama and Ishibashi. One can check the exclusion directly. For a transverse traceless eigentensor $T_{ij}$ on the unit sphere, commuting derivatives gives $\nabla_i\nabla^j T^{ik}=3T^{jk}$. Expand the integrated squared norm of $\nabla_iT_{jk}+\nabla_jT_{ki}+\nabla_kT_{ij}$. Integration by parts gives $3(k_T^2-6)\|T\|^2\ge0$. The putative degree-one tensor would have $k_T^2=1$. At fixed total degree $\ell\ge2$ the two families have $2\sum_{j=2}^\ell(2j+1)=2(\ell-1)(\ell+3)$ independent harmonics, where $j$ is the secondary angular index in that table.

## What changes when the shell moves

[Clarkson and Seahra, 29 May 2005](https://arxiv.org/pdf/gr-qc/0505145v1), pp. 3–5, Eqs. (20)–(22), (27) and (31), provide the static Schwarzschild–AdS comparison. Their potential uses horizon-radius units. Their static condition $\partial_r(r^{-3/2}\psi)=0$ is Robin on $\psi$. Their horizon mode $e^{i\omega(T+x)}$ travels toward decreasing $x$ for the convention $e^{i\omega T}$. A condition selecting resonances at the horizon differs from specifying initial data on a finite-time slice.

At a moving wall $x=X(T)$ with $v=dX/dT$, zero normal derivative becomes $h_x+v h_T=0$. Thus $\psi_x+v\psi_T=3F\psi/(2r)$ at the wall. [Ruser, Durrer, Vonlanthen and Wittwer, 16 July 2009](https://arxiv.org/pdf/0901.3683v3), p. 4, Eqs. (20)–(24), retain exactly this velocity term in planar AdS coordinates. [Seahra, 17 July 2006](https://arxiv.org/pdf/hep-th/0602194v2), pp. 3–4, Eqs. (16a)–(16b), gives a moving-boundary characteristic benchmark. [Bachelot, 29 June 2014](https://arxiv.org/pdf/1402.1071v3), pp. 25–26, §V, gives the constant-velocity example $z=\alpha t$ in pure AdS. These geometries have different potentials. [Fan, 8 July 2021](https://arxiv.org/pdf/2106.14376v2), pp. 13–14, Eqs. (27)–(33), uses an adiabatic condition to study a quasi-static brane around an AdS black hole. A bound uniform in the angular degree should justify any replacement of the moving boundary by a static one.

## Regularity and recent comparisons

- [Ginoux and Murro, 8 July 2024](https://arxiv.org/pdf/2007.02544v6), Theorems 1.2 and 3.2, pp. 3 and 10, distinguish smooth solvability with compatible data from energy estimates for symmetric hyperbolic systems. [Costeri, Dappiaggi and Juárez-Aubry, 21 September 2026](https://arxiv.org/pdf/2609.24465v1), Eq. (3.3) and Theorem 3.6, pp. 31 and 33, discuss Klein–Gordon propagators with Robin conditions on globally hyperbolic spacetimes with timelike boundary, including Neumann at zero Robin parameter. At fixed degree the tensor coefficient obeys the same radial equation as a massless scalar with the corresponding scalar angular eigenvalue. Applying a smooth global theorem still requires checking the domain, regularity of the joins and compatibility of the data.
- [Sherpa et al., 24 August 2026](https://arxiv.org/pdf/2608.22855v1), pp. 8–9, Eqs. (24)–(30), examine a test scalar near a bounce on a charged AdS shellworld. Their regularity argument leaves coupled metric perturbations open. [Jia et al., 15 September 2026](https://arxiv.org/pdf/2609.17077v1), p. 14, Eqs. (70)–(72), specify the energy norm in a thick-brane pseudospectral problem. Its geometry and evolution generator differ from those of the moving shell. Neither comparison determines the growth factor here.
- [HDblast, front detection, 14 December 2026](https://doi.org/10.5281/zenodo.25180533) bounds the signal in a thin strip behind a geometric front with a prescribed tensor drive and quiet initial data. An energy estimate for free initial radiation at a wall with zero tensor stress answers a different question. It gives no detection threshold or measured shortcut. The [earlier material comparison](../../checkpoint_2026_12_12/compression/ARCHIVE.md) explains the distinction between volume and directional response.

## Scope of the search

On 14 December 2026, 26 targeted Firecrawl paper-index searches returned 312 entries with 217 distinct primary identifiers. Seven searches used a date filter. The [inventory](SOURCES.json) records ranked identifiers and hashes of 28 versioned arXiv PDFs retrieved for selective comparison, including one direct lookup. Twelve PDFs are cited above. Multiple identifiers may describe the same work. These comparisons cannot establish priority or validate the assumed matter model.
