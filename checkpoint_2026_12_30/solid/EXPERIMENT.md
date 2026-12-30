# Reflection can preserve a difference that transmission loses

In this particular five-dimensional cloud, the leading difference in transmission can vanish at a mass where the leading difference in reflection is positive. The statement concerns two shear patterns with a common normalization. It does not mean that all information in the transmitted wave vanishes.

![Simulated return and transmission contrasts, and a sign change in the scaled transmission contrast](shear.png)

## Ports, profiles and numbers

Use the [finite-mass tensor problem](INVERSE.md) with the [tapered profile](../../checkpoint_2026_12_18/budget/STATIC.md)
$$
 y=(r-4.67)/0.02,\qquad M=q\,y^3(10-15y+6y^2),\qquad 0\le y\le1 .
$$
Set $N=\sqrt F$ at the outer edge. The static exterior encloses the dimensionless mass parameter $q$. Both ports are at the edges. These are prescribed wave conditions on a model interval. The [positive-energy result](ENERGY.md) uses different, reflecting end conditions. All the masses in the table pass its interior sign test.

Use $1+P_4(n_3)$ for the angular density relative to uniform. Drive a unit master amplitude in each of the three [pattern classes](CONTEXT.md) separately. The coefficients are $(54,34,44)/315$ for channels 0, 1 and 2. Also compute the uniform cloud with $42/315$. The strongest splitting is between the axial stretch and the shear mixing the axis with a transverse direction (0 minus 1). This comparison uses two polarizations of a single cloud. No fluid subtraction is necessary. The [reconstruction result](INVERSE.md) for general populations instead uses two diagonal inputs and reads **all five outputs**.

The [CSV](shear.csv) gives $q$ as `mass`, positive Laplace parameter $s$, optical length $L$, dimensionless reflection $R$ and delay-corrected transmission $T$ for the three channels and uniform directions, leading estimates `Rfront,Tfront` from (5) and the directly resolved differences `deltaR,deltaT`. A Laplace reading weights a response at time $t$ by $e^{-st}$. The transmission reading removes the common travel delay by multiplying by $e^{sL}$. Large $s$ emphasizes early arrivals. The table contains no sinusoidal frequencies or observations. All numbers below are differences per unit incident amplitude multiplied by a million.

| Mass parameter | $s$ | Reflected | Transmitted, delay removed |
|---:|---:|---:|---:|
| 1 | 256 | 2.75250 | 0.00178494 |
| 4 | 256 | 11.1024 | 0.0147559 |
| 7 | 256 | 19.5928 | 0.0392594 |
| 7 | 1024 | 2.56220 | 0.000532383 |
| 7 | 8192 | 0.00928106 | 0.000000876597 |

The ratio is about 499 at $(7,256)$. Both differences shrink at large $s$. A large ratio can accompany a signal too small to measure. The sum rule for an identical imposed history no longer holds exactly after feedback. For example at mass 7 and $s=8$, $10^6(R_0+R_1-2R_2)\simeq7.236$.

## A zero of the leading transmission coefficient

Let $I(q)=\int_0^L (A_0-A_1)(\kappa^2+b^2-V)\,dx$. The delay-corrected transmitted difference has leading term $I/(2s^3)$. The sign depends on a competition between radial restoration and gravitational propagation. Use $N=e^{-\beta}\sqrt F$, $S=1-3M/r^2-M^2/r^6$ and primes in the next expression for radial derivatives. Substitution gives
$$
 I=\frac{20}{315}\int_{4.67}^{4.69} e^{-3\beta}\rho u^2
 \left[4S+(1+2r^2)M'/r^3+\frac{F^2}{r^2}(7/2-2u)^2
 -F\left(\frac{15}4+\frac{35}{4r^2}+\frac{9M}{4r^4}+\rho(2u/3-1/2)\right)\right]dr.
$$

[Integer interval check](check_zero.py), outward bounds for $10^6 I$ on 4096 cells, with arithmetic rounded outward to multiples of $10^{-22}$,

| $q$ | Lower | Upper |
|---:|---:|---:|
| 1 | −2976 | −2888 |
| 1.12 | −221 | −112 |
| 1.13 | 38 | 149 |
| 7 | 959400 | 965281 |

To enclose the lapse put $H=r^2(1+r^2)$. Throughout the integral from $r$ to the edge the denominator of $dM/[2(H-M)]$ lies between $2(H(r)-q)$ and $2H(4.69)$. Apply these bounds to the remaining mass $q-M(r)$ and use $1-z\le e^{-z}\le1-z+z^2/2$ for $z=3\beta\ge0$. All denominators stay positive in the indicated mass range. The polynomial profile, lapse quadrature and coefficient are continuous in $q$. Therefore at least one mass in $(1.12,1.13)$ cancels this coefficient. The leading reflection integral stays strictly positive since $A_0-A_1>0$ in the interior. Neither a unique crossing nor cancellation at every finite $s$ follows.

A separate **numerical** crossing occurs for mass 1. At $s=5155.6$ and $5155.7$ the computed transmission differences are approximately $+2.73\times10^{-19}$ and $-2.02\times10^{-19}$. Both solvers give reflection differences near $6.50\times10^{-9}$. This exceptionally small difference is a test of the algorithms. The interval proof above concerns only the asymptotic coefficient.

## Avoiding a subtraction near one

[The adaptive solver](shear.py) integrates (2) from plane $L$ with $(\Psi,Z/s)=(1,-1)$, tracking the lapse and optical distance. At the left, the incident and reflected amplitudes are $P,Q$ as in [the derivation](INVERSE.md). Divide both outputs by $P(0)$ and remove the known transmission delay. To compute small differences separately write $R=Q/P$, $J=A/(s^2+\kappa^2-A)$,
$$
 d=\frac{V-J(\kappa^2+b^2-A)}{2s},\quad e=d+(b-s)J,\qquad
 R'=d-(s+b)J+2(s+d)R+eR^2,\quad
 (\log P)'=-s-d-eR .
$$
Primes here are optical. Integrate from $R(L)=0$ and remove the common $-s-V/(2s)$ from the log equation in each channel. The transmission difference is $T_1\,\mathrm{expm1}(\log P_1-\log P_0)$ at the left. DOP853 uses relative tolerance $4\times10^{-13}$, absolute tolerance $4\times10^{-18}$ and maximum step $1/64$ in $y$. The [cell propagator](GRID.md) uses independent lapse, potential and transfer formulas. Grid agreement tests the calculation, without supplying certified error bars for individual readings.
