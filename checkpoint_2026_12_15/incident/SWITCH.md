# A short preparation time has a cost

The initial gravitational norm and the amount of supporting matter answer different questions. For one family of sources we can bound the second even without evaluating every stress component. Keep the vacuum metric $h$, its gauge and normalization, the final data and the allowed radial collar fixed. Allow the time switch $q$ of [the source construction](SOURCE.md) to vary over smooth transitions from zero to one in $[-b,0]$. Assume a nonzero compact initial master displacement, and use a fixed nonzero real angular harmonic $\mathbb S_\ell$.

**As $b$ decreases, the least spherical mass parameter per unit amplitude in the stationary circular family grows as $b^{-2}$ up to fixed positive factors.** The same power holds for the stationary kinetic construction with a fixed base distribution positive on a sufficient open velocity set. The lower bound even allows a different switch at each duration. This is a cost for this source design, not for all possible histories.

## Pressure needed to switch on the metric

On a closed radial interval $I$ of positive length on which the angular potential of the metric is nonzero at $T=0$, write the orthonormal radial pressure as
$$
 S_{\hat r\hat r}=[A(T,r)q''+B(T,r)q']\mathbb S_\ell,\qquad
 A=-3F/(\kappa_5^2 f).
$$
The [principal symbol](KINETIC.md) determines $A$. All coefficients come from a fixed smooth vacuum solution. For sufficiently short switches we have $|A|\ge a_0>0$ and $|B/A|\le C$ on the strip at those radii. For fixed $r$ let $P(r)$ be the maximum in time of the absolute coefficient of the harmonic. Integrating the first-order equation for $q'$ from **either** zero endpoint gives
$$
 |q'(T)|\le \frac{P(r)}{a_0}e^{Cb}\min(T+b,-T).
$$
Since the net change is one, $P(r)\ge4a_0 e^{-Cb}/b^2$. No monotonicity assumption is needed.

For a stationary circular background with zero radial pressure the dominant energy condition gives $\rho+S_{00}\ge |S_{\hat r\hat r}|$, by adding the two radial null tests and using the opposite radial pair. Angular averaging cancels $S_{00}$ and gives $\rho(r)\ge P(r)\langle|\mathbb S_\ell|\rangle$. The mass integral over $I$ supplies the lower bound. A common rescaling of any fixed smooth switch gives a matching upper power. Each component involves at most two time derivatives, the radial support remains in a fixed collar, and the denominator in the [density envelope](SOURCE.md) stays uniformly positive. This argument does not optimize the prefactor.

## A narrower kinetic restriction

For unit-mass particles on the [bounded orbits](KINETIC.md) with turning radii $a<c$, the local radial speed obeys
$$
 v_r^2=\frac{(r^2-a^2)(c^2-r^2)}{r^2(1+a^2)(1+c^2)}
 \le\frac{(c-a)^2}{(1+a^2)(1+c^2)}
 \le \eta=3.39\times10^{-6}
$$
for $4.65\le a<c\le4.692$. The first inequality follows by subtracting $(r^2-ac)^2/r^2$ in the numerator after division by $r^2$. The last expression before $\eta$ increases with $c$ and decreases with $a$. Thus any nonnegative population restricted to those orbits has $0\le p_r\le\eta\rho$.

Write $\rho_{\rm base},p_{\rm base}$ for the full stationary part of the matter coefficients. The total pressure cannot be negative. Put $s_*=\min(\max\mathbb S_\ell,-\min\mathbb S_\ell)>0$. Then
$$
 \eta\rho_{\rm base}\ge p_{\rm base}\ge
 \sup_{T,\Omega}(-S_{\hat r\hat r})\ge s_* P(r).
$$
Even a stationary pressure that is very small compared with the density can require a large amount of supporting matter. The moment construction gives the matching upper power because its Gram inverse is bounded on a **fixed** compact strip for a fixed base distribution. Its constant could be very large. Changing the orbital window changes the bound.

All statements hold at the level of linear source coefficients. Taking $b$ to zero at fixed physical amplitude would exhaust the available mass and invalidate the perturbation expansion. The estimated powers do not identify a wave energy flux or a feasible mass for a particular experiment.
