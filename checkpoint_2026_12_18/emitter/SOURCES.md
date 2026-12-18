# Which initial data can generate a delayed stress?

An emitter has to carry its energy before the signal arrives. Two questions then arise. Can angular information remain hidden in a freely falling particle distribution until a chosen time? If internal fields carry that information, what determines their stress and their behavior at the edge of the material? Page numbers below count PDF pages in the linked versions.

## What the geodesics fix

[Sokołowski and Gołda](https://arxiv.org/pdf/1602.07111v1), pp. 2–3, Eqs. (7)–(8), give the harmonic motion of a timelike geodesic in the ambient space in **proper time**. [Cotăescu](https://arxiv.org/pdf/1802.01959v4), pp. 7 and 12, Eqs. (27) and (54), gives a second harmonic description in **static coordinate time**, valid in arbitrary dimension. In units of the AdS radius the special Cartesian position is $x=r n/\sqrt{1+r^2}$, with $n$ a unit direction. The coordinate formula $x=A\cos T+B\sin T$ applies also on unwrapping time. The spatial motion repeats without identifying spacetime events. For the kinetic stress, [Acuña-Cárdenas, Gabarrete and Sarbach](https://arxiv.org/pdf/2106.09235v2), p. 21, Theorem 3, Eq. (103), express the divergence of a momentum moment in terms of the Liouville derivative of the distribution. Setting this derivative to zero gives stress conservation for the collisionless gas.

The [particle test](BALLISTIC.md) uses more than periodicity. With the specified energy weighting, each polynomial moment has a finite range of temporal harmonics. A comparison from tomography illustrates the sampling issue. [Wünsche](https://arxiv.org/pdf/quant-ph/9706024v1), pp. 29–30, Eq. (5.7), reconstructs a normally ordered moment of degree $k+l$ from $k+l+1$ evenly spaced quadrature angles. The shared mathematics is projection on axes that rotate with a common phase. The gravitational calculation measures position, flux and second velocity moments together, which also constrain temporal derivatives. Its finite sample bounds concern those stress measurements. They do not reconstruct an arbitrary distribution on the eight-dimensional space of orbit labels.

Backreaction changes the question. [Moschidis](https://arxiv.org/pdf/1812.04268v1), p. 5, Theorem 1 (rough version), constructs small spherically symmetric data forming trapped spheres for the coupled **massless** Einstein–Vlasov system with reflecting boundary at infinity. [Ben-Dayan et al.](https://arxiv.org/pdf/2612.13982v1), December 2026 preprint, p. 1, report numerical evidence that more negative cosmological constants can suppress shell formation in their static massless models. Neither setup gives free massive transport on the fixed AdS core. Likewise, [Maliborski and Rostworowski](https://arxiv.org/pdf/1303.3186v2), p. 1, construct time-periodic self-gravitating scalar solutions in spherical symmetry, while [Fodor and Forgács](https://arxiv.org/pdf/1708.09228v2), pp. 1 and 4, study nonspherical time-periodic vacuum geons perturbatively in four spacetime dimensions. Both illustrate autonomous evolution with oscillations already present. A finite interval of exact spherical stress followed by emission requires a separate mechanism.

## Where a signal can be stored

[Minguzzi](https://arxiv.org/pdf/1406.5915v3), p. 4, Theorem 1, gives a vacuum conservation result for a relatively compact region swept out by timelike segments between two locally achronal surfaces under the dominant energy condition. Under those hypotheses vanishing **total** stress on the initial surface implies vacuum throughout. A stationary energy reservoir can have vanishing angular perturbation while carrying nonzero total stress. The [earlier AdS multiplier argument](../../checkpoint_2026_12_15/incident/SOURCE.md) separately tests a conserved stress with compact spacetime support under the null energy condition.

[Figotin and Schenker](https://arxiv.org/pdf/math-ph/0604001v2), pp. 7–8, Eqs. (1.36)–(1.42), attach a separate string with internal coordinate $s$ to each point $x$ of a physical string. Equation (1.39) includes the hidden energy and Eq. (1.40) the reciprocal forcing. Their retarded formula (1.41) assumes the hidden strings were at rest in the remote past. With prepared initial data there is also a homogeneous solution. For instance, on the infinite line with unit internal speed,

$$
 \psi(s,\tau)=F(s-\tau),\qquad
 \psi(0,\tau)=F(-\tau),\qquad
 \tfrac12\int_{\mathbb R}(\psi_\tau^2+\psi_s^2)\,ds
 =\int_{\mathbb R}|F'(s)|^2\,ds .
$$

A pulse in $F$ supported strictly to the left of zero gives a quiet beginning at the readout point. This elementary free solution illustrates the cost of the incoming data. In a coupled system one must also include the field driven by the readout and the interaction energy. [Figotin and Schenker's general treatment](https://arxiv.org/pdf/math-ph/0608003v2), p. 22, Eqs. (3.10)–(3.15), includes that interaction in the system part of the energy. Their Hamiltonian construction alone supplies neither a gravitational stress tensor nor evidence for a microscopic string in matter.

There is a related precedent in tidal dynamics. [Steinhoff et al.](https://arxiv.org/pdf/1608.01907v2), p. 3, Eqs. (1.4)–(1.5), couple a dynamical quadrupole to the electric tidal field in a covariant worldline action with redshift factors. [Saketh et al.](https://arxiv.org/pdf/2611.14077v2), 2026 preprint, pp. 8–9, Eqs. (44)–(47), sum the response of several oscillators for neutron stars. A finite set of undriven linear modes of constant frequencies gives a real analytic linear readout in proper time. Such a readout cannot vanish on an open interval and then start. An internal wave with smooth, spatially localized initial data avoids that analyticity assumption. A continuum of internal modes still needs a constitutive law and an independent physical justification.

## What material labels and their speeds guarantee

[Beig](https://arxiv.org/pdf/gr-qc/0211054v2), p. 4, Eqs. (2.3)–(2.4), formulates the action using a map to a material body whose differential has rank three with timelike kernel. [Aoki et al.](https://arxiv.org/pdf/2204.06672v2), p. 5, Eqs. (1.1)–(1.2), explain comoving scalar coordinates in four-dimensional spacetime. The [interior model](PRINCIPAL.md) needs four spatial labels in five dimensions and adds an independent clock. Only the spatial labels define the material lines. [Schimming and Gad](https://arxiv.org/pdf/1305.2110v1), pp. 5 and 11, Eqs. (3.4)–(3.5) and Proposition 5.5, explain why the rank matters. For a wave map, conservation tests the contraction of the equation with the differential of the map. A submersion gives the converse. Adding independent oscillator fields requires solving their equations before using the rank of the remaining gradients.

**A check on the physical interpretation of a positive kinetic term.** In [Natário](https://arxiv.org/pdf/1912.08221v2), p. 15, Eqs. (99)–(101), the three-label sigma model has two luminal sound speeds and a negative bulk modulus. The dimension dependence follows directly. Freeze the material parameters and consider a homogeneous, isotropic comparison solid with $d$ spatial labels, unit reference metric, strain matrix $B^{IJ}=\partial_\mu X^I\partial^\mu X^J$ and rest energy density

$$
 \rho=\rho_0+\tfrac{\mu}{2}(\operatorname{tr} B-d),\qquad \mu>0 .
$$

For isotropic compression $B=yI$ the relative number density is $n=y^{d/2}$. At fixed material content the volume scales as $1/n$, so

$$
 p=-\frac{d(\rho/n)}{d(1/n)}=n\frac{d\rho}{dn}-\rho=\mu y-\rho,\qquad
 K_{\rm bulk}=\left.n\frac{dp}{dn}\right|_{n=1}
 =\left(\frac{2}{d}-1\right)\mu .
$$

A stress-free reference state sets $\rho_0=\mu$. The result reproduces $-\rho_0/3$ for $d=3$ and gives $-\mu/2$ for $d=4$. This example has no clock, anisotropic prestress or oscillator energy. Assigning the same modulus to the proposed emitter would require a fresh constitutive calculation with its actual constraints. The example explains why causal characteristic speeds alone cannot establish stability under compression.

## The edge requires its own calculation

[Le](https://arxiv.org/pdf/2605.25417v3), 2026 preprint, p. 6, Eq. (2.4), integrates radial balance across a static four-dimensional spherical shell. A free boundary constrains radial traction while allowing tangential pressure. The angular multiplicity in that balance is two, compared with three on $S^3$. Under perturbations the normal itself can change. [Le, Lau, Ajith and Yagi](https://arxiv.org/pdf/2612.06782v1), December 2026 preprint, p. 19, Eqs. (B58)–(B59), retain the tilt of a sheared stellar surface and the radial displacement of the pressure profile. [Natário and Nazaré](https://arxiv.org/pdf/2605.28932v3), 2026 preprint, p. 6, Eqs. (31)–(35), exhibit gravitational forcing through the traction condition of an elastic body in a weak plane wave. These examples concern material surfaces. Their boundary laws cannot simply be imposed at a smooth density taper.

[Laurent and Léautaud](https://arxiv.org/pdf/2307.02155v1), p. 12, Definition 2.1 and Theorem 2.2, describe local unique continuation across an oriented strongly pseudoconvex surface. The Carleman estimate on p. 22, Eq. (44), controls both the field and its first derivatives. In the [edge calculation](BOUNDARY.md) the common wave principal part permits summing the estimates over components and absorbing bounded lower-order couplings. The positive definite target metric in that argument must stay regular through vacuum. When the target metric vanishes at the edge, dividing by its common density introduces unbounded coefficients.

[Andersson, Oliynyk and Schmidt](https://arxiv.org/pdf/1410.4894v1), pp. 6–8, section 2.2 and Theorems 3.1 and 3.3, obtain local existence for the Einstein–elastic system subject to constitutive and initial-data hypotheses. A proposed replacement edge would need its own estimates, compatibility conditions and constraint checks.

### What failure of a stability estimate means

There are several distinct tests in the literature.

- [Destrade and Scott](https://arxiv.org/pdf/1304.6751v1), pp. 1 and 11, Eq. (3.23), obtain a bifurcation condition by setting surface wave speed to zero in a prestrained half-space. Those constrained hyperelastic laws differ from the clock and label model.
- [Trakhinin](https://arxiv.org/pdf/1705.11120v3), p. 13, Theorem 4.3, gives an ill-posedness criterion for a particular linear problem with coefficients frozen at the boundary of a compressible elastic medium. It involves both collinearity of the deformation vectors and failure of a pressure sign condition. Neither criterion transfers directly to a vanishing density with an unbounded logarithmic derivative.
- [Luczak](https://arxiv.org/pdf/2411.13726v1), pp. 3 and 5, Eq. (1.8) and Theorem 1.4, estimates smooth linearized relativistic gas solutions in weighted spaces with squared sound speed comparable to distance from the vacuum boundary. Here the interior characteristic speed of the collar remains luminal as its kinetic weight vanishes. A successful weight in the gas model therefore has different physical assumptions.
- [Hao](https://arxiv.org/pdf/2612.10248v1), December 2026 preprint, pp. 1 and 27–28, Theorem 6.3, uses growing eigenmodes for a rotating magnetohydrodynamic cylinder to obtain exact linearized solutions with unbounded amplification. The [taper calculation](BOUNDARY.md) rules out a specified estimate using approximate fields and their residuals. Unbounded growth of exact unforced solutions would require a further argument.

## Scope

The [search record](SOURCES.json) contains 53 targeted queries of Firecrawl's paper index on 18 December 2026, including 12 date-filtered queries. Each requested ten results. One returned nine. The 529 ranked hits contained 452 distinct primary identifiers. Multiple identifiers can refer to the same work. We retrieved and hashed 62 versioned arXiv PDFs and checked passages in the 26 cited above. This comparison leaves priority, physical realizability and independent validation of the emitter open.
