# What damping tells us about propagation

In the [wall equations](EQUATIONS.md), the outgoing wave condition gives an instantaneous contribution $-C^2\delta\theta$ to the pressure perturbation. A positive $C^2/K$ damps short-wavelength velocity divergence. Establishing how fast information moves along the wall requires a separate calculation.

Thirteen focused searches of the Firecrawl paper index on 12 December 2026 returned 122 hits across 109 distinct identifiers. These can include several records for one study. The [ledger](SOURCES.json) gives the queries, ranked records and ten selected PDF checks. Equation numbers refer to the linked arXiv versions.

## An outgoing wave can give a local load

[Bizoń and Kluszczyński](https://arxiv.org/pdf/2612.01120v1), 1 December 2026 preprint, Eqs. (1)–(5), obtain an endpoint load proportional to velocity when a single exterior string is initially empty. Their wave solution gives slope $-\dot Q/c$ and impedance $\rho c$. [Mouchet](https://arxiv.org/pdf/0807.1383v1), Eqs. (30)–(33), uses a spring between an oscillator and a two-sided string. Finite spring stiffness gives an extra dynamical equation and a cubic frequency condition. The two sides account for the factor of two in his wave load.

The [internal strings](../material/HEAT.md) here propagate along each material trajectory in its own conformal clock. Their speed along the string does not set a speed across the wall. The trace must obey the outgoing condition on the interval being tested. A returning wave changes that condition.

## A comparison with an exact solution

Consider a flat, constant-coefficient comparison with scalar displacement $x$, inertia $K>0$, modulus $B>0$ and instantaneous viscosity $N>0$. For a Fourier mode with time dependence $\exp(st)$,

$$
Ks^2+(B+Ns)k^2=0.
$$

Both roots have negative real part for real $k\ne0$. At $k=i\kappa$ there is a positive root $s\sim N\kappa^2/K$ for large $\kappa$. This growth in complex momentum is a warning about spatial support.

[Hanyga](https://arxiv.org/pdf/1903.03814v8), §3, Eqs. (9)–(12) and (16), studies the corresponding viscoelastic problem, including stress relaxation. [González Santander, Mainardi and Mentrelli](https://arxiv.org/pdf/2602.03897v3), Eqs. (2.1)–(2.9), give the Kelvin–Voigt half-line transfer at distance $\ell$ from the driven end. With $K=\rho$, $B=G_e$ and $N=G_e t_\varepsilon$ it is

$$
\frac{\widetilde x(\ell,s)}{\widetilde x(0,s)}
=\exp\left[-\ell s\sqrt{\frac{K}{B+Ns}}\right].
$$

As $s\to+\infty$, decay as $\exp[-\ell\sqrt{Ks/N}]$ is too slow for any positive arrival delay. The [static wall check](TUBE.md) realizes this denominator with $N=C^2$ when the perturbed pressure decouples from the driven scalar. It also checks the forcing numerator and the support of a localized response. The comparison alone cannot decide the combined response of evolving coefficients, scalar waves and reservoir memory.

## What a relaxation time would change

- [Endlich et al.](https://arxiv.org/pdf/1211.6461v1), Eqs. (67)–(72), find $\Delta\omega_L=-i(\zeta+4\eta/3)k^2/(2w_0)$ at low momentum for an uncharged fluid with enthalpy density $w_0$, bulk viscosity $\zeta$ and shear viscosity $\eta$. Extrapolating that expansion to arbitrary momentum would exceed its domain.
- [Piattella, Fabris and Zimdahl](https://arxiv.org/pdf/1103.1328v1), Eqs. (2.6)–(2.9), (2.15)–(2.16), distinguish $\Pi=-\zeta\theta$ from a truncated relaxation equation $\tau_\Pi\dot\Pi+\Pi=-\zeta\theta$. Their propagation test uses $c_s^2+\zeta/[(\rho+p)\tau_\Pi]\le1$. [Bemfica, Disconzi and Noronha](https://arxiv.org/pdf/1901.06701v2), Eqs. (1)–(5) and Appendix Theorem 1, give a sufficient condition in a bulk-viscosity model with conserved particle density. The condition includes nonequilibrium inertia $\epsilon+P+\Pi$ and a density derivative of $P$. Neither criterion applies directly to the coupled wall scalar. In particular, the [heat amplitude](../material/HEAT.md) $M$ evolves with the scalar velocity. Its evolution does not replace the instantaneous pressure term with a relaxation law.

## Which data must be localized?

[Gavassino, Disconzi and Noronha](https://arxiv.org/pdf/2307.05987v2), Eqs. (3), (6)–(8) and Theorem 1, give a sufficient support test involving local evolution, the complete initial state and every frequency branch at complex momentum. [Serantes](https://arxiv.org/pdf/2612.02945v1), 2 December 2026 preprint, Eqs. (1.1)–(1.4) and Theorem 1, characterizes polynomial spectral curves obeying $\operatorname{Im}\omega\le|\operatorname{Im}k|$ in units with light speed one. The theorem provides a realization of the curve. It does not establish that the original evolving wall and its continuum have those properties.

[Gavassino](https://arxiv.org/pdf/2604.07031v2), Eqs. (3)–(9) and Fig. 2, gives a counterexample in which local microscopic evolution mimics a nonlocal equation for an observable through specially prepared hidden data. For the wall, a localized test must include the full initial profiles of both strings, their momenta and endpoint compatibility. A real-wavenumber decay plot alone cannot establish finite propagation.
