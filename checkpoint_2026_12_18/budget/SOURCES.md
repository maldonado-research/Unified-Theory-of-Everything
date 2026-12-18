# How does the support change the signal?

A spherical mass can change the clock in an empty cavity. It can also change the equation obeyed by a gravitational perturbation in the vacuum outside the matter. The second effect gives a separate check on any calculation that transports a prepared signal using only the first arrival time.

## Static support and a common time coordinate

A close antecedent is [An T. Le](https://arxiv.org/pdf/2605.25417v3), PDF pp. 24–25, Theorem A.1 and Eq. (A.3). A smooth annulus with zero radial pressure in four spacetime dimensions at zero cosmological constant gives a flat, redshifted cavity. In the author's mass convention the dominant energy condition (DEC) requires $5m\le 2r$ wherever the density is positive. Timelike circular orbits require $3m<r$. Even this stronger inequality only permits a distribution concentrated on circular orbits. The paper's elastic stability analysis concerns a different matter law. See also p. 10, Eq. (3.7), for the cavity clock with radial pressure.

[Hassanabadi and Zare](https://arxiv.org/pdf/2611.08145v1), pp. 4–7, Eqs. (4.5), (4.11), (4.23) and (5.2)–(5.3), construct a smoothly truncated Einstein cluster around a black hole. Their inner vacuum gap has a multiplicative time normalization fixed by the outer geometry. An independent choice of unit lapse on both sides would lose the clock comparison. Their circular-orbit stability test keeps the geometry fixed.

For a moving material layer a closer comparison is [Ostrowski](https://arxiv.org/pdf/2511.15540v2), pp. 3, 10 and 13, Eqs. (4)–(7), (52)–(57) and (82). The angular momentum is attached to the comoving label. In the four-dimensional example the stable branch has $R_0>6M$, and absence of shell crossings imposes a separate ordering test. In [our radial calculation](STATIC.md) the enclosed mass likewise stays with the moving layer until crossing. A test particle displaced through a prescribed density profile generally samples a different enclosed mass. The two restoring forces can even have opposite signs.

Here the [five-dimensional background](STATIC.md) has three tangential directions, unit AdS radius and $F=1+r^2-M(r)/r^2$. Write $g_{TT}=-e^{2\nu}$. At $p_r=0$ the analogous local checks are

$$
3p_t/\rho=r\nu'=\frac{r^2+M(r)/r^2}{F},
\qquad
\left(\nu-\tfrac12\log F\right)'=\frac{M'(r)}{2r^2F}.
$$

Thus for $M(r)\ge0$, $F>0$ and $\rho>0$, DEC gives $4M(r)\le r^2(3+2r^2)$ while timelike circular motion requires $2M(r)<r^2$. The leading **log lapse deficit** in the cavity relative to empty AdS is $\int dM/[2r^2(1+r^2)]$ in the outer vacuum clock. This is the appropriate replacement for an inverse-radius moment in the four-dimensional weak-field example. The exponent at finite mass contains $F$ itself. An integrated surface pressure cannot certify the pointwise volume inequality.

[Maeda and Martínez](https://arxiv.org/pdf/1810.02487v5), p. 8, DEC6, give the applicable test for a general stress in a time-oriented region. Require $T(u,v)\ge0$ for **two independently chosen** future causal vectors. Equal null vectors test only the null energy condition. Apply the test to the sum of material support and signed perturbation, keeping the cosmological constant on the geometric side. A sampled check can find violations but requires separate control between samples to certify an entire history.

Two limits matter for interpreting the mass budget.

* [Wright](https://arxiv.org/pdf/1506.02858v3), p. 8, §4.2, assumes $\Lambda\ge0$ in the charged cosmological extension of the compactness inequalities. The negative cosmological constant here lies outside that hypothesis.
* [Ben-Dayan et al.](https://arxiv.org/pdf/2612.13982v1), pp. 4–6 and 9, §3.3, report four-dimensional Einstein–Vlasov photon shells with negative $\Lambda$ and numerical examples above $2m/r=8/9$. Their massless distribution and compactness variable differ from ours. This motivates testing a kinetic source with its own evolution equation. It supplies no threshold for the prepared disturbance.

## Matching to a moving donor

[Mas and Serantes](https://arxiv.org/pdf/1507.01533v1), pp. 3–5, Eqs. (10)–(11) and (15), use proper time $s$ and $\beta_\pm=\sqrt{F_\pm+\dot R^2}$. Their AdS interior has zero mass. [Brito, Cardoso and Rocha](https://arxiv.org/pdf/1602.03535v3), p. 2, Eqs. (6)–(8), provide a four-dimensional check on the jump sign with multiple vacuum regions. For an outward normal and an outgoing label $U=T-r_*$, $dr_*/dr=1/F$, the [clock conversion](TIMING.md) on either static side follows immediately,

$$
\frac{dU}{ds}=\frac{\beta-\dot R}{F}=\frac{1}{\beta+\dot R}.
$$

Changing the inner mass while holding the exterior and emission velocity fixed changes the jump and the ratio of the two clock rates. The relevant optical problem ends at a finite-radius moving surface. [Gao and Wald](https://arxiv.org/pdf/gr-qc/0007021v2), pp. 12–14, Theorem 2, concern endpoints on a timelike conformal boundary under null energy, null generic and global causal hypotheses. Their boundary time-delay result cannot set the sign or size of this local retiming.

## A vacuum benchmark beyond the arrival time

Use [Kodama and Ishibashi](https://arxiv.org/pdf/hep-th/0305147v3), pp. 6 and 8, Eqs. (2.15) and (3.1)–(3.8), in the vacuum collar between the cloud and the donor. Their $2M$ equals the enclosed mass parameter $M_c$. For the **scalar-type gravitational** sector put $n=3$, $K=1$, $\lambda=-1$, $m=\ell(\ell+2)-3$ with $\ell\ge2$ and $x=M_c/r^2$ here only. In the collar clock the potential is $V_S=FQ/(16r^2 H^2)$, with

$$
H=m+6x,\qquad
Q=16m^2\left(m+\frac{15-r^2}{4}\right)
   +[36m^2-432m(1+r^2)]x+O(x^2).
$$

At zero mass this gives the [earlier vacuum potential](../synchronization/SOURCES.md) with $V_S=4P$, consistent with the critical five-dimensional case in [Ishibashi and Wald](https://arxiv.org/pdf/hep-th/0402184v4), p. 26. Differentiating at **fixed areal radius** and including the changes of $F$ and $H$ gives

$$
\left.\frac{\partial V_S}{\partial M_c}\right|_0
=-\frac{m+27/2+(19/2)r^2+24(1+r^2)(3+r^2)/m}{r^4}<0.
$$

For example, at $\ell=20$, $r=4.69$ the vacuum formula gives $V_S(0)=455.0386180$ and derivative $-1.4282576$. The [offline check](check_sources.py) derives the slope from the full polynomial and compares the potential with both the empty AdS pulse code and the finite-mass receiver code. This local sign places no sign constraint on a detector response. The map between $r_*$ and $r$ also varies. For a signal of order $\delta$ with support mass of order $|\delta|$, the change in the wave equation from this potential first multiplies the signal at order $\delta|\delta|$ at fixed scales.

A test at that order needs three additional ingredients.

1. In the matter, evolve the stress perturbation consistently. [Kodama and Ishibashi](https://arxiv.org/pdf/hep-th/0308128v4), pp. 21–22, Eqs. (5.37)–(5.44), exhibit source terms for perturbations of an electrovacuum background. Simply replacing the vacuum mass by $M(r)$ misses the matter response. [Speeney et al.](https://arxiv.org/pdf/2401.00932v2), pp. 4–5, Eq. (12), show a four-dimensional example with metric, fluid and density perturbations and specified sound speeds.
2. Match the perturbation on the displaced donor. [Hu, Lan and Guo](https://arxiv.org/pdf/2610.03798v1), pp. 5–6, Eq. (3.1), include the Lie derivative from pulling the moving interface back to its background worldtube. Their four-dimensional calculation identifies a term to track in a five-dimensional derivation.
3. Include quadratic gravitational sources. [Menon and Suneeta](https://arxiv.org/pdf/2006.05735v2), p. 39, report vanishing second-order resonant terms for selected five-dimensional vacuum tensor modes. A compact scalar-type pulse with matter has different initial data and couplings.

Long-term stability would require a separate test. [Idrissov](https://arxiv.org/pdf/2610.17629v1), p. 1, treats a radial threshold, while [Pitre, Schneider and Poisson](https://arxiv.org/pdf/2604.05980v1), p. 1, find growing even-parity modes for sampled $\ell\ge2$ in a barotropic thin shell. Both take a Minkowski interior and Schwarzschild exterior in the basic case. Neither calculation decides stability of a finite AdS annulus.

[Search record and PDF hashes](SOURCES.json) cover a targeted review through 18 December 2026. Pages count from the start of each linked PDF. The 2026 versions are used as preprint comparisons. These checks establish no priority claim.
