# When the optical data already beat the wave estimate

The [two-degree result](TWO_MODES.md) gives uniqueness in the ideal limit. Does a finite pulse actually improve the inference? First check an independent restriction from the mass outside the observed band. Then ask how much a reading error can change the unconstrained wave estimate.

## A necessary bound without a density profile

Use the notation of [the optical first integral](../budget/INVERSE.md), a calibrated $D$, zero radial pressure and nondecreasing enclosed mass. Above the observed upper radius $h$, suppose all matter ends by $b\ge h$, with known total $M$ and $C_h M<1$. The vacuum clock has $E(b)=1$, with $E=N/\sqrt F$. The static equations give
$$
 2(\log E)'=\frac{C m'}{1-Cm},\qquad
 D_h(1-C_h m_h)=1/E(h).
$$
Since $C$ decreases, bound the integrand from below and above by replacing $C$ with $C_b$ and $C_h$ respectively. Integrate in $m$ and exponentiate. For $\delta=M-m_h$, $\alpha=C_h/(1-C_hM)$, $\beta=C_b/(1-C_b M)$ and $Q=[D_h(1-C_hM)]^2$,
$$
 \boxed{1+\beta\delta\le Q(1+\alpha\delta)^2\le1+\alpha\delta.}
$$
In particular $Q>1$ contradicts the assumptions. For $0<Q\le1$, with $L=2Q\alpha-\beta$,
$$
 \frac{2(1-Q)}{L+\sqrt{L^2+4Q\alpha^2(1-Q)}}\le\delta
 \le\frac{1-Q}{Q\alpha}.
$$
Map these limits to the mass anchor $z=(M-\delta-m_0(h))/w(h)$ using [the known optical profile](TWO_MODES.md). This uses no wave amplitudes. It is only a necessary interval. A full extension has to match the absolute times, interior, density, and any additional optical measurements.

## The same launch with two observation bands

Use A static, $M=\mu/100$, $b=R_e$, and 801 radial optical samples per band. Both bands end at wall time 0.00075 at the smaller radius, so the same anchor $z_*=0.05858133116245$ was used to generate the data. The larger radius corresponds to the earlier time. The table uses the optimized 12 pulses below with maximum duration 0.000096 and 120 steps per pulse. Errors are estimate minus input.

| First time | Necessary optical interval for $z-z_*$ | Wave error in $z$ | Consistent with this interval? |
|---|---:|---:|---|
| 0.0001 | $[-7.1\times10^{-13},8.07\times10^{-11}]$ | $-6.04\times10^{-8}$ | No |
| 0.0006 | $[-4.16\times10^{-6},8.67\times10^{-5}]$ | $-4.11\times10^{-8}$ | Yes |

The wider band reaches very near the outer edge. All four finite estimates tested there, including the [initial design](TWO_MODES.md), fall **outside** the necessary interval. Retain the optical bound and reject those point estimates as exact reconstructions. The interior estimate passes this one test. The comparison uses the stipulated $D$ samples only. Pulse preparation presumes calibrated arrival labels even for the short part preceding the earlier endpoint. Any extra optical data used to calibrate them could further constrain the mass. For the earlier identical-timing pair with $b$ the annulus edge, both anchors lie in an interval of width about 0.00209.

The displayed endpoints use floating point quadrature. Their last digits are diagnostic. Multiplying the supplied $D$ by $1-10^{-10}$ in the wider band moves the interval roughly $-10^{-7}$ in mass, much more than its original width. An uncertain clock requires propagating the optical error as well.

## Which pulse durations least amplify bounded reading errors?

Use a family of unit-height bumps with area $A=4^6\mathrm B(7,7)$ at unit duration. For each mode and endpoint, estimate the zero-width tail from measured values $y_i=B_i/2$ at the end of each bump of duration $T x_i$ with $0<x_i\le1$,
$$
 \widehat K=\sum_i w_i\frac{y_i}{AT x_i},\qquad
 \sum_i w_i x_i^j=\mathbf{1}_{j=0}\quad(0\le j<n).
$$
These $w_i$ are extrapolation weights. The constraints reproduce the constant term of every polynomial of degree below $n$ in duration. If each signed reading has absolute error at most $\eta$, the worst change is exactly $\eta g/(AT)$ where $g=\sum_i|w_i|/x_i$. The errors can take either sign independently.

**A sharp design for this error model.** Put $u=\cos(\pi/(2n))$. The minimum is
$$
 \boxed{g_{\min}=n\cot\frac{\pi}{4n},\qquad
 x_j=\frac{u-\cos(j\pi/n)}{1+u},\quad j=1,\dots,n.}
$$
Use Lagrange interpolation weights at zero. To verify optimality take the Chebyshev polynomial
$p(x)=(-1)^{n-1}T_n((1+u)x-u)$.
It vanishes at zero and has magnitude at most one on the interval. Apply polynomial exactness to $p(x)/x$ to get $g\ge p'(0)=n(1+u)/\sin(\pi/(2n))$. At each proposed node $p(x_j)=(-1)^{j-1}$, exactly the sign of the corresponding Lagrange weight. The lower bound is attained, even allowing competitors with additional nodes. This is an application of polynomial approximation. No claim of priority is made.

For $n=3$ the duration ratios become approximately $0.196152,0.732051,1$. The earlier $1/16,1/4,1$ give $g=24.556$, compared with $11.196$ now, a factor of 2.19 at **fixed maximum duration**. This optimizes reading error alone. Finite-duration bias, clock error, common calibration, bandwidth, energy cost and random noise could favor other designs.

For the two-degree difference between two endpoints the corresponding absolute change in $\mathcal J$ is at most
$$
 \frac{4\eta g}{432 A T}\left(\frac1{\dot U_i(t_1)}+\frac1{\dot U_i(t_2)}\right).
$$
The twelve readings can attain this with appropriate signs. Using the local column slope, the reading size giving a 1% change of the **unconstrained** anchor on the wider band is $2.11\times10^{-16}$ for the earlier ratios with $T=8\times10^{-6}$, $4.62\times10^{-16}$ for optimized ratios at the same duration and $5.55\times10^{-15}$ after also increasing $T$ twelvefold. The [script](check_identify.py) injects both extreme sign patterns and checks the actual nonlinear inverse. These displaced estimates violate the exterior bounds. They measure conditioning of the estimator and cannot be interpreted as allowed physical alternatives. No detector noise floor is assumed.
