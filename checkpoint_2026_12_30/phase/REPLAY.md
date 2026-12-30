# What the sign changes tell us about the orbits

Assume spherically symmetric, time-even distributions of unit-mass particles. The [fourth moments](AXIAL.md) of two equilibria sharing a static gravitational field and the same stresses cannot differ by arbitrary radial functions. A single angular channel throughout the sphere suffices to determine all three fourth-moment contrasts. If they differ at all, the tangential contrast must reverse sign **at least twice** for regular compact clouds. These statements follow from stationary transport and do not require the polynomial ansatz of [the example](SPHERE.md).

## Fourth-order Jeans equations

Use $p=p_r$, $z=p_\perp^2$ in an orthonormal frame, $W^2=1+p^2+z$ and $d=(\log N)'$ with derivative in areal radius. Along a unit-mass geodesic, $NW$ and $r^2 z$ are constant. The stationary transport equation after division by $\sqrt F$ is
$$
 p\,\partial_r f+(z/r-dW^2)\partial_p f-2pz\,\partial_z f/r=0.
$$
Multiply in turn by $p^3/W^3$ and $pz/W^3$, and integrate with $d^3p=\pi\,dp\,dz$. At $z=0$ the flux coefficient vanishes. Use regular distributions with compact momentum support or sufficient decay for integration by parts. For the absolute moments this gives
$$
 A'+(2/r-d)A=3B/r-3dP,\qquad
 B'+(4/r-d)B=C/r-2dP_t .
$$
Here $P_t$ is the pressure per tangential direction. In particular $A,B,C$ weight the fourth velocity products by particle energy, which explains the lapse in the integrating factors.

For two spheres with the same $N,P,P_t$, put $a=\Delta A/N$, $b=\Delta B/N$, $c=\Delta C/N$. Then
$$
 (r^2a)'=3rb,\qquad (r^4b)'=r^3c . \tag{1}
$$
A regular center sets both integration constants to zero. Integrating twice gives
$$
 b(r)=\frac1{r^4}\int_0^r s^3 c(s)\,ds,\qquad
 a(r)=\frac{3}{2r^2}\int_0^r s(1-s^2/r^2)c(s)\,ds .
$$
Thus the sup-norm errors in $b,a$ are at most $1/4,3/8$ times the sup-norm error in $c$. These sharp operator bounds on unrestricted inputs follow by integrating the nonnegative kernels. They apply **after** calibrating the local tide, including the proper-time differentiation. They supply no bound for that differentiation. For information restricted to an annulus one must supply the two integration constants, for instance from known $a,b$ at one edge. With a known stress-free outer edge, nonnegative equilibrium distributions and $|p|/W\le1$ force $A,B,C$ to vanish there, so one can integrate (1) backwards. The central uniform bounds above need not hold for that direction.

For the [local axial pattern](AXIAL.md) the off-diagonal angular tidal derivative alone supplies $\Delta C$ wherever its coefficient is nonzero. Recovery by these integrals needs radial coverage from an endpoint with the stated data. The compact experiment on one smaller band has less coverage. The mixed experiment there gives all three locally.

## Required zeros

Assume $a,b$ are bounded at the center and vanish at a common outer radius $R$, with continuous $c$. Equation (1) gives
$$
 \int_0^R r b\,dr=0,\qquad
 \int_0^R r^3 c\,dr=0,\qquad
 \int_0^R r c\,dr=2\int_0^R r b\,dr=0.
$$
For the last equality integrate $(r^4 b)'/r^2$ by parts. If any fourth moment differs, then both $b$ and $c$ are nonzero functions by (1) and the center conditions. Thus $b$ changes sign. A single change of sign in $c$ at $r_*$ would give a strict sign to the integral of $r(r^2-r_*^2)c(r)$, contradicting the two zero integrals. An interval of zeros between opposite signs permits the same choice of $r_*$ in that interval. Hence there must be at least two changes. The result concerns radial signs of the equilibrium contrasts, independently of how any detector weights them.

## An extension to any even order

Use the [general moments](MOMENTS.md) $M_{n,b}$ at fixed $n\ge 2$. Suppose the two clouds have the same lower moment tensors through order $2n-2$ and consider
$$
 u_b=\Delta M_{n,b}/N^{2n-3},\qquad b=0,\ldots,n.
$$
The weight $p^{2(n-b)-1}z^b/W^{2n-1}$ in the transport calculation for $b<n$ gives
$$
 M_{n,b}'+\left(\frac{2b+2}r-(2n-3)d\right)M_{n,b}
 =(2n-2b-1)\left(\frac{M_{n,b+1}}r-d M_{n-1,b}\right).
$$
The last term cancels in the contrast. Thus
$$
 (r^{2b+2}u_b)'=(2n-2b-1)r^{2b+1}u_{b+1}.
$$
Given the entire highest tangential profile $u_n$ one can descend through all the others by integration from a regular center. Each step has sup-norm bound $(2n-2b-1)/(2b+2)$ on unrestricted inputs.

At the same endpoints as above integrate after multiplying by $r^{2(j-b)}$ for $0\le j\le b$. The boundary term $r^{2j+2}u_b$ vanishes. Consequently
$$
 (2n-2b-1)\int_0^R r^{2j+1}u_{b+1}\,dr
 =2(b-j)\int_0^R r^{2j+1}u_b\,dr.
$$
Start at $b=j$ and ascend. The first $n$ moments $\int_0^R r^{2j+1}u_n\,dr$ for $0\le j<n$ all vanish. Any nonzero continuous $u_n$ must therefore change sign at least $n$ times, since a polynomial in $r^2$ of degree at most $n-1$ with roots at fewer changes could remove every reversal. This is a restriction on physical radial profiles. The first tidal derivative here probes only $n=2$ directly. See [the range theorem](RANGE.md) for sufficiency of the zero integrals at small amplitude, [minimal sign counts](MOMENTS.md) for sharp examples and [higher derivatives](HIGHER.md) for the corresponding spherical experiment.

## A calculation directly from particle momenta

[check_replay.py](check_replay.py) compares all 41 rows of [velocities.csv](velocities.csv) without importing [sphere.py](sphere.py). It checks both transport identities symbolically. For the numerical comparison it constructs the distribution itself and integrates the moments, instead of taking derivatives of the augmented pressure. The perturbation is per unit multiplier.

1. Use $x=N^2$, $y=Y(x)=r^2$, $D=m/r^3$, $S=11x^2$, $P_*=(2-x)^4$, $R_*=(6+5x)(2-x)^3$. Expand in powers of $x-1$ at $Y=0,D=1/6$ using
$$
 (SD+P_*/2)Y'=11x(1-2DY),\qquad 4SYD'=(R_*-6SD)Y'.
$$
   Primes here are in $x$. For order $j\ge1$ the second equation determines $D_j$ with divisor $(66+44j)Y_1$, $Y_1=33/7$. Then the first gives $Y_{j+1}$.
2. Let $e=6/5$. Fit $Y(e-v)/(e-v)$ on $0\le v\le1/5$ with a polynomial at Chebyshev nodes. The three coefficients of the augmented pressure, multiplied by $11x^{l+2}$ for $l=0,1,2$, are $v^8(Z^2,-2Z,1)$ for $Z$ the fitted polynomial and $v=e-x$. Each term $v^j$ in these polynomials contributes to $g_l(q)$ its coefficient times
$$
 \frac{(e-q)_+^{j-l-5/2}}
 {11\pi\,\mathrm B(3/2,l+1)\,\mathrm B(l+5/2,j-l-3/2)} .
$$
   This is checked by inserting the power into equation (1) of [SPHERE](SPHERE.md). The base distribution uses the same formula with $e=2,l=0,j=4$.
3. At each $x$, integrate $f=\sqrt q\sum_l J^l g_l(q)$ directly using momentum magnitude $p_{\rm tot}=\sqrt{q/x-1}$, $\mu=p_r/p_{\rm tot}$, $J=Y(x)p_{\rm tot}^2(1-\mu^2)$ and $d^3p=\pi p_{\rm tot}\,dq\,d\mu/x$. The five-point Gauss–Legendre angular rule handles all powers through degree eight. For $q=x+(e-x)t$ use Gauss–Chebyshev quadrature of the second kind on $[0,1]$, removing the weight $\sqrt{t(1-t)}$. At $x=e$ the perturbation is set to zero.

With 72 decimal digits of working precision the measured maxima are

| Series order, fit degree, energy nodes | Absolute change in density or pressure | Relative gap in tabulated nonzero $A,B,C$ |
|---|---:|---:|
| 40, 13, 32 | $7.49\times10^{-24}$ | $2.52\times10^{-13}$ |
| 64, 23, 48 | $4.69\times10^{-37}$ | $2.52\times10^{-13}$ |

The two numerical refinements agreed to $7.3\times10^{-16}$ relative or better in all 120 nonzero fourth moments. Sampled $B$ changes sign between $x=1.015$ and $1.020$. Sampled $C$ changes sign in $(1.005,1.010)$ and $(1.050,1.055)$. A finite grid cannot exclude extra zeros. These are numerical comparisons, with no rigorous truncation bounds for the center series or the interpolation. Exact equality of the lower moments follows from the augmented pressure construction.
