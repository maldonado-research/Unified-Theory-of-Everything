# What fixes the wave equation in matter?

The optical delay and equilibrium pressures alone do not determine the transmitted tensor waveform. The missing ingredient is the stress response to shear. The references below distinguish the geometric equation, material law and interface. Page numbers count PDF pages. All results are specific to their stated dimensions and sectors.

## A normalization test in the bulk

[Kodama, Ishibashi and Seto](https://arxiv.org/pdf/hep-th/0004160v3), pp. 3–4, Eqs. (19)–(23), and [Ishibashi and Kodama](https://arxiv.org/pdf/1103.6148v2), pp. 18–19, Eqs. (4.1)–(4.2), give the tensor equation on a warped product even with matter. For $\delta g_{ij}=2r^2 H T_{ij}$ and tangential pressure $p_t$, the lower-index stress perturbation is $r^2(\tau_T+2p_t H)T_{ij}$. Only the mixed-index coefficient $\tau_T$ enters on the right. On a unit three-sphere let $k=\ell(\ell+2)=k_T^2+2$ with $\ell\ge2$, as in the [harmonic check](../../checkpoint_2026_12_14/tensor/SOURCES.md). With orbit metric $-N^2dt^2+dr^2/F$, $dx/dr=1/(N\sqrt F)$, the equation reads
$$
 H_{tt}-r^{-3}\partial_x(r^3 H_x)+N^2 k H/r^2=\kappa_5^2 N^2\tau_T .
$$
If $\tau_T=-2GH$, the potential for $r^{3/2}H$ obeys
$$
 \frac{V}{N^2}=\frac{k}{r^2}+\frac{3F}{4r^2}
 +\frac{3}{2r}\left(F\frac{N'}N+\frac{F'}2\right)+2\kappa_5^2 G
 =\frac{15}4+\frac{k+3/4}{r^2}+\frac{9m}{4r^4}
 +\kappa_5^2\left(2G-\frac{\rho-p_r}2\right).
$$
Here primes mean radial derivatives. The last equality uses [the static Einstein equations](../budget/RELATED.md) with unit anti-de Sitter radius and $F=1+r^2-m/r^2$. [Kodama and Ishibashi](https://arxiv.org/pdf/hep-th/0305147v3), p. 13, Eqs. (5.3)–(5.6), provide the vacuum limit. The [algebra check](check_sources.py) conjugates the differential operator and compares vacuum values and integrals to [the wave code](waves.py). The scalar-type potential used for the [earlier launch](../budget/SOURCES.md) is different.

## What sets the stress

- [Battye and Moss](https://arxiv.org/pdf/astro-ph/0703744v1), pp. 7, 10, Eqs. (45) and (60), obtain $c_v^2=\mu/(\rho+P)$ and $P\Pi^T=2\mu(H_I^T-H^T)$ for an elastic component. [Sitwell and Sigurdson](https://arxiv.org/pdf/1306.5762v4), pp. 4, 6, Eqs. (24) and (52), give an elastic tensor stress and a quadratic action. The local law above assumes a reference with zero stored tensor offset and no additional memory. These cosmological examples do not determine the shear modulus of an anisotropic cloud.
- [Le, Lau, Ajith and Yagi](https://arxiv.org/pdf/2612.06782v1), p. 16, Eqs. (A1), (A11)–(A12), retain background shear and directional response in polar stellar perturbations. [Zhao and Pani](https://arxiv.org/pdf/2606.11380v4), p. 3, Eqs. (13)–(18), give different axial potentials for strictly static and irrotational fluid prescriptions on a common anisotropic background. Both are four-dimensional examples. Importing either axial potential into the three-sphere tensor equation would change the problem.
- [Baym, Patil and Pethick](https://arxiv.org/pdf/1707.05192v2), pp. 2–3, Eqs. (13), (17)–(18), separate the momentum distribution, particle energy and metric terms in the stress. [Weinberg](https://arxiv.org/pdf/astro-ph/0306304v2), p. 4, Eqs. (16)–(17), obtains a time convolution from collisionless transport of massless particles. [Lin and Wang](https://arxiv.org/pdf/2612.26846v1), pp. 26, 29, derive the time-slice Hamiltonian and phase measure for spherical Einstein–Vlasov dynamics in four dimensions. The [stream calculation](STREAMS.md) uses the corresponding canonical conventions in four spatial dimensions. It derives a separate local coefficient and tests exactly where an instantaneous elastic approximation fails.

## A moving interface

[Mukohyama](https://arxiv.org/pdf/hep-th/0006146v2), pp. 3, 12–13 and 17, Eqs. (9), (65), (68) and (C3)–(C5), treats two sides without assuming mirror symmetry. With normal from minus to plus and jump $[X]=X_+-X_-$, the tensor variables reduce to $f_{(T)}=2R^2H$, $k_{(T)}=R^2\partial_n H$, $\tau_{(T)}=R^2\pi_T$. Therefore $[H]=0$ and $[\partial_n H]=-\kappa_5^2\pi_T$. The pressureless [dust donor](../../checkpoint_2026_12_14/tensor/JUNCTION.md) has zero tensor stress. The rescaled field $\psi=R^{3/2}H$ then satisfies
$$
 [\partial_n\psi]=\frac{3}{2R}[\partial_n r]\psi .
$$
The motion enters the normal derivative. Mirror symmetry at the receiver instead yields the one-sided law of Kodama, Ishibashi and Seto, pp. 9–10, Eqs. (90)–(93).

[Acuña-Cárdenas, Sarbach and Tessieri](https://arxiv.org/pdf/2407.02718v1), p. 9, Eqs. (69)–(70), impose continuity of a Regge–Wheeler field and its tortoise derivative for their step potential. That matching would omit the displayed rescaling jump here. [Hu, Lan and Guo](https://arxiv.org/pdf/2610.03798v1), p. 5, Eqs. (3.1)–(3.2), include displacement when pulling a polar perturbation onto the moving worldtube. No independent tensor displacement exists on the round three-sphere. The polar calculation is particularly relevant before returning to the scalar-type launch and its expansion observable.

## Scope

On 18 December 2026, 25 successful targeted Firecrawl paper-index searches returned 375 ranked records with 278 distinct primary identifiers. The [inventory](SOURCES.json) also records 44 versioned arXiv PDFs retrieved and hashed for screening, including direct follow-ups. The 13 cited papers were checked at selected passages. Date filters can include revisions, and multiple identifiers can describe one work. This search cannot establish novelty or empirical validity.
