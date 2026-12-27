# Can the return signal separate depths?

Forward transmission has a shared first arrival. A wave that travels back toward the source carries a different clock. A layer at $x$ first contributes at **$v=u_0+2x$**. This gives a second way to look for the radial distribution.

We study a **separate narrow annulus** so the entire return can be tested in the same short interval. The observation is a scalar master field in the inner vacuum. The calculation does not include conversion to an emitter reading or expansion of the outer wall. It also does not compare noise in two physical detectors.

## Geometry and return kernel

Use the [same launch](FORWARD.md), degree 20 and the same three beta shapes for mass per fractional depth. Set $a=0.8$, $b=2(x-a)/d$ and put the cloud at $0\le b\le1$. Measure the paired difference on the outgoing characteristic $u=u_0+d$ using $Y=(v-u_0-2a)/d$ from 0 to 1. All points are inside the inner edge or at that edge. These samples follow a light ray. They would require a reconstructed null trace or multiple observers. The short window excludes returns from the emitter. There is no added incident difference.

Put $z=(u'-u_0)/d$ and $y=(v'-u_0-2a)/d$ for source points. With $R$ the backward Riemann kernel,
$$
 R(z,y)=1-\frac{d^2}4\int_z^1\int_y^Y V(a+d(h-t)/2)R(t,h)\,dh\,dt .
$$
The source at depth $b$ lies on $y=b+z$. Let $q=Y-b$ and use hats for $D/\rho,E/\rho$ in the [matter calculation](../../checkpoint_2026_12_19/compression/SIGNAL.md). The response per unit mass at $b\le Y$ is
$$
 K(Y,b)=\frac{3}{4fr^3}\left[
 \widehat D(q,b)+\int_0^q
 \{d R\widehat E+(R_z-R_y)\widehat D\}(z,b+z)\,dz
 \right].
$$
In the integrand the material coefficients are evaluated at $z,b$ and $R$ at $z,b+z$. Here $r=\tan(a+db/2)$ and $f=1+r^2$. The boundary sign is positive because $D_x=(D_y-D_z)/d$ and $y=Y$ cuts the layer before $z=1$. Integration by parts on the null rectangle gives this term, the two derivatives of $R$ and zero from the other edges. The response vanishes for $b>Y$.

If the incident front starts at order $n$, $\widehat D=O(q^{n+6})$. The leading integrated $\widehat E$ term is the same as in [transmission](THEORY.md), now at elapsed time $dq$. In particular the coefficient of $q^{n+5}$ is nonzero for a unit change of slope and nonzero incident leading coefficient. For $n=5$ the response of a layer starts at order ten. The trace for a distribution is a triangular integral with upper limit $Y$. In the interior of the interval the kernel is smooth up to the diagonal from below. Differentiating eleven times leaves a nonzero diagonal multiplier times the unknown stiff mass density plus an integral with bounded kernel. The homogeneous equation has only the zero solution by Grönwall's inequality. This proves ideal uniqueness almost everywhere for integrable mass densities. Such differentiation is highly sensitive to error.

## A check on the return sign and scale

At $Y=1$ shrink $d$ and the thickness together. The leading profile coefficient is
$$
 -\frac{km f^2(1+w)}{2r^7}\frac{d^5}{4!}
 \int_0^1 b_{ij}(b)\int_0^{1-b}(1-b-z)^4G(z)\,dz\,db
$$
with $r=\tan a$. To include the next term evaluate the prefactor inside the integral at $x=a+db/2$ and multiply the inner integrand by
$$
 1+\frac{d(1-b-z)}5\left(4r-\frac12\int_{0.30}^{x}V(y)\,dy\right).
$$
Indeed the first correction to the incident pulse is the negative half integral of the potential times one time primitive, from the characteristic equation. In the [frequency pairing](THEORY.md) an observer to the left replaces the second logarithmic derivative in the product by the right derivative $-s+O(1/s)$, the same as the first. This contributes $4r/s$ relative to the leading term. The short return path has length $O(d)$ and potential scattering on it enters one order later. The extra time integration gives the factor $(1-b-z)/5$. This check uses the one-sided pulse on its first interval.

| Width | Largest relative error at leading order | After first correction |
|---|---:|---:|
| $d$ | 0.00812 | 0.0000269 |
| $d/10$ | 0.000815 | 0.000000267 |
| $d/100$ | 0.0000815 | 0.00000000267 |

## Three readings on the return

[The implementation](echo.py) rescales the incident integration to $0\le z\le Y$ at each return time to avoid losing the small front to cancellation. It computes $R$ with six iterations, integrates over $0\le b\le Y$, $0\le z\le Y-b$ and tabulates [81 readings](echo.csv). For the known three-population mixture, put $M$ equal to the three columns divided by three times the absolute peak over all entries. The [bounded-error argument](../../checkpoint_2026_12_19/compression/DESIGN.md) applies exactly. Take rows 64, 76 and 80, corresponding to $Y=0.80,0.95,1$. The [rational certificate](check_design.py) verifies that $v=M_J^{-1}(-1,1,-1)^t$ has $\|Mv\|_\infty=1$ and $\|v\|_\infty=\|M_J^{-1}\|_\infty=g\simeq68553.19$. The best worst-case maximum fraction error under uniform additive error $\eta$ is $\min(1/2,g\eta)$, even allowing use of every row.

[Changing orders](check_echo.py) from 20 and 56 to 26 and 74 changes the inferred fractions by less than $10^{-8}$ across the entire composition cube in this test. For the exact tabulated matrices this numerical test takes positive and negative row sums of $M_J^{-1}M'_J-I$ with **common** units. The methods share equations and floating point arithmetic. The sensitivity to grid changes is small in this example, while the amplification of arbitrary additive errors is still large. This leaves open the much harder experiment on a broad cloud with an actual receiver.
