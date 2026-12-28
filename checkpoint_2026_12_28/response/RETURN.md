# When can depth imitate material delay in a local echo?

**Result for the first return.** Three exact, calibrated local tidal histories, one per distinct angular degree, determine both parameters of the common relaxation law and the density of relaxing mass almost everywhere. The proof works, for example, at degrees 20, 48 and 96. Two histories already distinguish any relaxing law from instantaneous stiffness. One history can be exactly ambiguous when the profile is free.

The result concerns the [ideal stationary observer](DETECTOR.md) and the [single relaxation law](RELAXATION.md) in the five-dimensional linear experiment. Fix the same compact narrow cloud, fully quiet initial conditions and matched soft reference. At each degree the incident pulse is known, has a right-hand front of finite order $n=5$ and is smooth from the right over the direct window. Record the signed return continuously from the inner edge's first arrival through the outer edge's first arrival. There is no additional incoming difference or boundary return. Use the same unknown integrable, nonzero active mass density for every degree. We consider only the mixed coefficient in cloud mass and incident amplitude. Rates are common in coordinate time $T$.

## Why one echo is insufficient

Let $x_a=0.8$, $x_o=x_a-d/2$, and use the dimensional model coordinates
$$
 y=2(x-x_a), \qquad w=v-u_0-2x_a,\qquad 0\le y\le w\le d.
$$
The observed time $Y$ of the [table](tide.csv) is $w/d$. Define $u(y)=d\nu/dy$, with $d\nu=f^2 c\,r^{-7}\alpha\,dM$ as in the transmission study. Throughout this note $u$ denotes a density. The first echo from a layer appears at $w=y$. After removing the constant tidal factor, its kernel starts at order $(w-y)^{n+5}$ with a nonzero coefficient independent of $y$ and the relaxation constants, by the choice of weight. This follows from the [retarded integral](../../checkpoint_2026_12_27/quiet/ECHO.md) with the stationary endpoint or from the leading symbol below. The one-sided kernel on the closed triangle is smooth. The incident characteristic solution, layer ODEs and retarded Riemann kernel have smooth coefficients there, with the source-time integral running from the layer front to the last contributing time and one-sided derivatives at the end of the pulse. No derivative of an unknown density is needed.

Differentiate $n+6$ times in $w$ and divide by the known leading factorial coefficient. This gives an operator $K_{k,\theta}$ on $u$ equal to the identity plus a smooth Volterra integral. Here $k=\ell(\ell+2)$ and $\theta=(b,\lambda)$ with $b=a\lambda$, $0<b\le\lambda$. The instantaneous comparison uses $b=0$. For integrable densities the last derivative can be taken weakly. Initial derivatives of the undifferentiated trace through order $n+5$ vanish. Thus this transformation loses no information.

Each such operator is invertible on continuous functions and on $L^1$ by the Volterra series. Its iterated kernels have factorial bounds on a compact interval. Its continuous inverse depends continuously on the two parameters and has a smooth integral tail, by the resolvent integral equation. Given one trace, a nearby law can reproduce it by changing $u$ to $K_{k,\theta'}^{-1}K_{k,\theta}u$. For example take a known smooth positive mass density bounded away from zero on the band, zero outside, and an initial active fraction $1/2$. The new fraction stays between zero and one for sufficiently small changes of the law. For a change in $b$ the density really changes, by the nonzero first coefficient of the quotient below. The sharp edges in this example are allowed by weak differentiation of the source. No restriction to the beta shapes of the numerical study is imposed here.

## The symbol at a layer

Write $s$ for the large real Laplace parameter, $t=1/s$, $R=r^2$, $f=1+R$. Keep $D_0,D_1,S,V$ from [the transmitted wave](RELAXATION.md), including the $t^4$ scaling in $D_i$. Define
$$
 J=\frac{D_1-D_0}{D_1}=Ht^2+O(t^4),\quad
 H=(k+9+12R)f/R,\qquad
 M_\theta=\frac{1+(\lambda-b)t}{1+(\lambda-bJ)t}.
$$
After factoring out the arrival exponential $e^{-sy}$, the symbol of $K_{k,\theta}$ has the form
$$
 F_\theta=A_k M_\theta,\qquad
 A_k=C_k(t)\exp\!\left[2\int_{x_a}^x(p+s)\,dx'\right]
           \frac{(1-t^2 S-2rt^2p)^2}{D_0D_1}.
 \tag{1}
$$
Here $p$ is the logarithmic derivative of the right-decaying vacuum solution $Y_+$, with $p'+p^2=s^2+V$ and $p=-s+O(t)$, prime in $x$. The common factor $C_k(0)=1$ is independent of depth and law.

Indeed for $x_o<x$ the spatial Green function is $Y_-(x_o)Y_+(x)/W$ with constant Wronskian $W=Y_-'Y_+-Y_-Y_+'$. Its source derivative gives $p$, and the incident field is also proportional to $Y_+$. Thus both factors in the [transmission numerator](../../checkpoint_2026_12_27/quiet/THEORY.md) now use $p$. The two propagation factors from $x_a$ to $x$ give $Y_+(x)^2/Y_+(x_a)^2$. Removing $e^{-sy}$ leaves the exponential in (1). The normalization of the Green function at $x_a$, propagation to the observer and incident front are common temporal factors. The Wronskian supplies one inverse power of $s$, the material quotient four, and the input $n+1$. The leading power $s^{-n-6}$ is removed by differentiation. The large-$s$ argument on a smooth potential extension is local to the onset of each layer, as in the transmission proof. Higher terms of $C_k$ need never be estimated.

## Composition matters

Let $I$ integrate once from zero in the depth coordinate. A coefficient $A_j(y)t^j$ represents the operator $I^j$ **after** multiplication by $A_j(y)$. For $j\ge1$ its kernel is $A_j(y)(w-y)^{j-1}/(j-1)!$. The symbol represents the Taylor coefficients of the actual retarded kernel at fixed source depth. This identification follows by integrating its Laplace transform by parts. All expansions below are finite, with smooth higher-order remainders. They do not assume that a Taylor series converges.

Compare laws $\theta=(b,\lambda)$ and $\theta'=(b',\mu)$. If they give equal data with densities $u$ and $\tilde u$, then
$$
 \tilde u=Q_k u,\qquad Q_k=K_{k,\theta'}^{-1}K_{k,\theta}.
$$
So differences of $Q_k$ across degrees annihilate $u$. To obtain the symbol $Q=1+\sum_{j\ge1}q_j t^j$, expand $K_{k,\theta}=K_{k,\theta'}Q_k$. Taylor expanding a multiplication factor through an integral $I^j$ gives
$$
 \frac{F_\theta}{F_{\theta'}}=
 Q+\sum_{j\ge1,\ i\ge1}
 {j+i-1\choose i} t^{j+i}q_j B_i,\qquad
 B_i=\frac{\partial_y^i F_{\theta'}}{F_{\theta'}} .
 \tag{2}
$$
Indeed the $i$th Taylor term multiplies $(w-y)^{j-1}/(j-1)!$ by $(w-y)^i/i!$. This accounts for the binomial coefficient. The derivative here acts **after removing** $e^{-sy}$. In particular $B_1=p+s$ plus the logarithmic derivative of the rational factors, and $B_{i+1}=\partial_y B_i+B_1 B_i$. Use $\partial_y=(f/2)\partial_r$. The depth-independent $C_k$ cancels.

## Three tests of equality

An annihilating operator starting with $I^j$ times a continuous multiplier bounded away from zero implies $u=0$. Differentiate $j$ times and divide by the multiplier to obtain a homogeneous second-kind Volterra equation. The remaining integral has bounded kernel, so Grönwall's inequality applies. Two such equations with multipliers that never vanish simultaneously suffice as well. Multiply each differentiated equation by its own multiplier and add them before dividing.

**1. Determine the product.** Write $\Delta$ for the difference between two distinct $k$ values. Ordinary division gives
$$
 \frac{F_\theta}{F_{\theta'}}-1
 =\frac{(1-J)[(b'-b)t+(b'\lambda-b\mu)t^2]}
 {(1+(\lambda-bJ)t)(1+(\mu-b')t)} .
$$
Thus $q_1=b'-b$ and $q_2$ is independent of degree. In $B_1$ the coefficient of $t$ is $\partial_y(4r)-V/2$. From (2) the first degree difference is
$$
 \Delta q_3=-(b'-b)\Delta k\, f/(2R).
$$
Nonzero mass forces $b'=b$. This also excludes a match to instantaneous material when $b>0$.

**2. Test distinct rates at fixed positive product.** Suppose $\lambda\ne\mu$. Divide $Q-1$ by $b(\lambda-\mu)$ and denote its coefficients by $P_j$. The [symbol calculation](check_return.py) uses (2), and a [second calculation](check_three.py) expands the products directly. The following are finite polynomial identities. $P_2,P_3,P_4$ are independent of $k$. The degrees in $k$ of $P_5$ through $P_8$ are at most $1,1,2,2$ respectively. Put $[k^i]P$ for coefficient extraction. Then
$$
 [k]P_5=\frac{f}{2R}(3b-\lambda-\mu-9/r),\qquad
 [k^2]P_7=\frac{f^2}{8R^2}(7b-3\lambda-3\mu).
$$
A first divided difference in $k$ extracts the first multiplier at order five. If both candidate drops are at most $2/3$, it is strictly negative everywhere and two degrees suffice. More generally, a second divided difference on three distinct degrees starts at order seven and extracts the second multiplier. Unless $7b=3(\lambda+\mu)$, it alone rules out equality.

**3. Resolve the exceptional case.** When $7b=3(\lambda+\mu)$ the second divided difference begins at order eight or later. At any zero of $[k]P_5$ one has $br=27/2$ and $(\lambda+\mu)r=63/2$. Set $z=\lambda r$. Since both rates are at least $b$, $27/2\le z\le18$. At such a point the exact coefficient is
$$
 [k^2]P_8=-\frac{f}{18r^6}
 \left[(-18z^2+567z)f+440r^6+546r^4-3861r^2-4023\right].
$$
The quadratic in $z$ is at least 4374 on this interval. The bracket is at least $440r^6+546r^4+513r^2+351>0$. The fifth and eighth order multipliers therefore have no common zero. Apply the paired Volterra argument above. The contradiction proves $\lambda=\mu$ and hence a unique $a=b/\lambda$. A single calibrated degree then recovers the density.

**Limits.** We do not claim three degrees are necessary. This proof uses exact full first-return histories, with up to $n+6+8=19$ time differentiations in the exceptional test. It gives no usable precision guarantee. The [finite table](DESIGN.md) addresses two fixed laws on restricted families of profiles, a different and much smaller inference problem. Multiple rates, variable proper clocks across the band, uncontrolled sources, other angular modes and late boundary echoes can invalidate this argument.

A [separate monomial test](check_resonance.py) constructs the triangular matrices without the composition formula. At $r=3/2$, $b=9$, $\lambda=10$ and $\mu=11$, the fifth-order slope and seventh-order quadratic vanish together. The eighth-order quadratic is exactly $-36764/243$. This checks the local algebra at a chosen radius outside the numerical band.
