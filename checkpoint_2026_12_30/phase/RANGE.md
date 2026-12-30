# Exactly which tangential profiles occur?

Fix the regular finite [sphere](SPHERE.md), $n\ge2$, and $0<d<Y(Q)$. Use squared radius $y=r^2$. Let $C$ be any smooth real function on $y\ge0$ vanishing for $y\ge d$. Its value at the center is unrestricted. Consider two spherically symmetric, time-even equilibrium distributions of unit-mass particles on this metric with the same energy-weighted velocity moments through order $2n-2$.

**Range up to amplitude.** A nonzero multiple of $C$ can occur as the difference in the fully tangential order-$2n$ moment divided by $N^{2n-3}$ if and only if
$$
 \int_0^d y^j C(y)\,dy=0,\qquad j=0,\ldots,n-1. \tag{1}
$$
Every sufficiently small multiple of either sign occurs. We can use the energy-only background and a partner of degree at most $n$ in $J=L^2$. The partner is unique within this class at fixed amplitude by [radial transport](REPLAY.md) and [moment recovery](MOMENTS.md). No global bound on allowable amplitudes for arbitrary shapes is implied.

Here $C$ denotes a **lapse-divided contrast**, so at $n=2$ it is the difference of the two quantities called $C$ in [the tidal calculation](AXIAL.md) divided by $N$. Necessity of (1) follows by substituting $y=r^2$ into the transport constraints. We construct the converse and give an exact error identity.

## From the proposed data to the distribution

Define
$$
 R(y)=\frac{1}{2(n-1)!}\int_0^1(1-t)^{n-1}C(yt)\,dt,\qquad
 h(y)=-\frac{R^{(n+1)}(y)}{n!}. \tag{2}
$$
This formula is smooth at the center. For $y>0$,
$2(n-1)!\, y^n R(y)=\int_0^y(y-s)^{n-1}C(s)\,ds$.
Expanding the kernel and applying (1) proves $R=0$ for $y\ge d$. Differentiation, followed by integration back from $d$, gives
$$
 C(y)=2\partial_y^n[y^nR(y)],\qquad
 R(y)=\int_y^d(y-s)^n h(s)\,ds . \tag{3}
$$
The sign in (2) follows by differentiating the last integral $n+1$ times.

Write $K=\prod_{j=1}^n(j-1/2)=(2n-1)!!/2^n$. For the radial component of order $2j$ write $U_j=x^{-j+3/2}\delta M_j$, where $\delta$ denotes a change per unit amplitude and $x=N^2$ is independent of $y$. The radial equation in [MOMENTS.md](MOMENTS.md) becomes
$$
 U_{j-1}=-\frac{2x^2}{2j-1}\partial_x U_j .
$$
Prescribe
$$
 U_n(x,y)=2K\int_{Y(x)}^d(y-s)^n h(s)\,ds,\qquad
 U_{n-1}(x,y)=\frac{4K}{2n-1}x^2Y'(x)h(Y(x))(y-Y(x))^n .
$$
These vanish when $Y(x)\ge d$. Descend to $\delta P=x^{-1/2}U_1$. Each $x$ derivative removes at most one power of $y-Y(x)$, so for $0\le j<n$ the radial change has a zero of order at least $j+1$ on the physical curve. This kills every angular component through order $2n-2$, since order $2j$ uses at most $j$ partial derivatives in $y$.

The pressure is polynomial of degree at most $n$ in $y$. Use the Abel inverse (5) in [SPHERE.md](SPHERE.md) on each coefficient. All inputs are smooth through the center and vanish above $x_*=X(d)<Q$. The resulting energy coefficients are bounded and vanish above $x_*$. The allowed $J$ on that interval are bounded and the background energy coefficient has a strictly positive minimum there. Small enough amplitudes therefore give nonnegative distributions. Forward moment integration reproduces the prescribed $U_j$ through order $n$ since the radial equations have zero data at $Q$. The lower moments agree, so the same metric solves Einstein's equations.

## Normalization and stability

At fixed $x$, the tangential component uses
$K^{-1}\prod_{i=1}^n(y\partial_y+i)=K^{-1}\partial_y^n y^n$,
where multiplication by $y^n$ acts first. On the curve this sends $U_n$ to $2\partial_y^n(y^nR)$ because lower-limit terms vanish through $n$ derivatives of the integral. Thus the prescribed $C$ is attained per unit amplitude. Equivalently, Rodrigues' formula for the Legendre polynomial gives
$$
 C(y)=2\,n!\int_y^d s^n P_n(2y/s-1)h(s)\,ds .
$$
The orthogonality constraints can also be read directly from this kernel. For $n=2$, $h$ here equals the function $H$ of [the two-station analysis](NOISE.md), since $\delta P=x^{3/2}Y'(x)h(Y(x))(y-Y(x))^2$.

The following is an exact weighted norm identity, also valid for the difference of any two profiles in this range,
$$
 \int_0^d y|C'(y)|^2\,dy=(2\,n!)^2\int_0^d y^{2n+1}|h(y)|^2\,dy . \tag{4}
$$
Indeed for $D=y\partial_y$,
$$
 C'/2=\prod_{i=1}^n(D+i+1)R',\qquad
 -n!y^n h=\prod_{i=1}^n(D-i+1)R' .
$$
In measure $y\,dy$, integration by parts gives $D^\dagger=-D-2$. There are no boundary terms since the functions vanish near the surface, are flat at $d$ and remain smooth at zero. Thus the two products are adjoints up to sign and commute, so their squared norms on $R'$ agree. This establishes (4). Recovering this weighted input costs one derivative of the ideal tangential profile. Errors near the center receive small weight. This identity gives no uniform pointwise bound or guarantee for the subsequent inversion to a distribution.

## Cell averages from the tangential channel alone

Suppose $C$ is known from the center out to the evaluation radius. Recovering a **tail integral** needs no derivatives, even though the tail extends outward from that radius. For $0<y\le d$ define
$$
 V(y)=\int_y^d h(s)\,ds,\qquad
 K_{n-1}(t)=\sum_{j=0}^{n-1}(2j+1)P_j(2t-1).
$$
Then
$$
 2\,n!\,y^n V(y)=C(y)-\int_0^1 K_{n-1}(t)C(yt)\,dt . \tag{5}
$$
To see this, insert the Legendre kernel for $C(yt)$ and exchange integrals. For $s<y$ the $t$ interval ends at $s/y$. On rescaling that interval to $[0,1]$ the degree-$n$ polynomial is orthogonal to the lower-degree weight, so this contribution vanishes. For $s\ge y$ the full interval contributes. Integration against $K_{n-1}$ evaluates any polynomial of degree less than $n$ at 1 by orthogonality. The degree-$n$ term of $P_n(2yt/s-1)$ in the shifted Legendre basis is $(y/s)^n P_n(2t-1)$ by comparison of leading coefficients. Its integral against $K_{n-1}$ vanishes and its endpoint value is $(y/s)^n$. Subtraction therefore leaves exactly (5).

If the input profile has uniform absolute error at most $\epsilon$, then $\|K_{n-1}\|_2=n$ on $[0,1]$ gives
$$
 |\delta V(y)|\le\frac{(1+n)\epsilon}{2\,n!\,y^n}.
$$
For $n=2$, $K_1(t)=6t-2$ has integral of its absolute value $5/3$, improving the bound to $2\epsilon/(3y^2)$. The mean of $h$ on $0<l<r\le d$ is $[V(l)-V(r)]/(r-l)$, with absolute error bounded by the sum of the two endpoint bounds divided by $r-l$. Small cells and near-center recovery can be poorly conditioned. These bounds assume calibrated profiles and exact integration. The [two-station method](NOISE.md) uses more local moment information at the two endpoints and dispenses with the inward profile.

## The calibrated spherical observable

The profile directly accessible in [the spherical experiment](HIGHER.md) is $\Phi_n$, with matched lower moments, defined there from the $(n-1)$st proper-time derivative. Take the deformation constant throughout a core containing $0\le y\le d$. Under the same regularity or formal initial-coefficient assumptions, equation (4) there and $u_0=2K R$ give
$$
 \Phi_n=2\prod_{a\in S_n}(D+a)R,\qquad
 S_n=\{1\}\cup\{j+3/2:1\le j<n\}.
$$
For a smooth profile vanishing for $y\ge d$, with the order-$2n$ contrasts also required to vanish beyond $d$, the necessary and sufficient constraints up to small amplitude now read
$$
 \int_0^d y^{a-1}\Phi_n(y)\,dy=0\qquad (a\in S_n).
$$
Indeed any regular contrast with the stated support obeys the same product formula for $R=u_0/(2K)$ by transport. Integration by parts gives necessity. To realize a proposed profile, invert one $D+a$ at a time using $\int_0^1 t^{a-1}\Phi(yt)\,dt$ on the current input $\Phi$. The zero integral for $a$ ensures that the output still vanishes for $y\ge d$. Its integral at any remaining exponent $b$ is the previous one divided by $a-b$, again by integration by parts. After all inversions, divide by two to get a smooth $R$ of the stated support. The construction beginning with $h=-R^{(n+1)}/n!$ then applies.

For the variables of this construction the derivative bound is
$$
 \|\sqrt y\, C'\|_2\le\|\sqrt y\,\Phi_n'\|_2
 \le\left(\prod_{j=1}^{n-1}\frac{j+3/2}{j+1}\right)\|\sqrt y\,C'\|_2 .
$$
On $y\,dy$ the operator $D+1$ is skew-symmetric by integration by parts on these test functions. Thus $\|(D+1+a)f\|^2=\|(D+1)f\|^2+a^2\|f\|^2$ in this measure. Both differentiated products have the common factor $D+2$ on $R'$. Replace each remaining $D+1+(j+1)$ by $D+1+(j+3/2)$ in turn to get the bounds. Combined with (4), they concern one derivative in squared radius **after** calibration. They give no control on errors in measuring time derivatives.

[Exact tests](check_range.py) check the constants, polynomial kernels, constraints, inversion, norms, calibrated profiles and tail integral on three profiles for each $2\le n\le7$, including a sign-changing input.
