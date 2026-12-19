# Why the preparation changes what can be inferred

The [forward problem](SIGNAL.md) compares two pressure slopes. Here the slopes can depend on radius, since in the dilute limit the displacement equations have no radial derivatives. Keep both runs initially identical. In a region with a nonzero incident signal, ideal time-resolved data can distinguish the slopes under this matter law. Preparing the matter to start with no compression or compression rate delays the leading contribution **by two powers of elapsed time**.

## A causal kernel for one layer

Set $s=-x$, $u=T-x$, $v=T+x$, with $s_F\le s\le s_L$ the initial labels, and $v_0=V_i(0)$. Let $dM_s=(2/3)r^3 f\rho\,ds$ be the positive mass measure in increasing $s$ for a unit total profile. Let $R(u,v_0;u',v')$ be the backward Riemann function for $4\phi_{uv}+V\phi$. It satisfies the same homogeneous equation in primed coordinates and equals one on both terminal characteristics. Iteration of
$$
 R=1-\frac14\int_{u'}^u dU\int_{v'}^{v_0} dW\ V((W-U)/2)R(u,v_0;U,W)
$$
gives a smooth bounded solution on the compact strip away from the center and conformal boundary.

Write $\widehat D=D/\rho$ and $\widehat E=E/\rho$ using the coefficients per unit density in [the source equation](EINSTEIN.md), extended to zero density by their formulas. Take the source time as $T'$, so $u'=T'+s$ and $v'=T'-s$. The maximum source time is $q=u-s$ since $v_0>u+2x_F$ for our observation window. The collar trace is
$$
 \phi(u,v_0)=\int_{s_F}^u K(u,s)\,dM_s,\qquad
 K=\frac{3}{4fr^3}\left\{
  -\widehat D(q,r)+\int_0^q
       [R\widehat E-(\partial_{x'}R)\widehat D]\,dT'\right\}.
$$
The derivative acts at fixed source time. The retarded integral with zero initial difference has weight $1/2$ in $dT'\,dx'$. Integrating $D_{x'}$ by parts gives the negative front term because the upper time limit is $u+x'$. The other surface terms vanish. This treatment permits rapid radial variation of the density without numerical derivatives. The kernel gives the contribution per unit mass of one layer in a dilute continuum. A finite isolated gravitating surface requires separate junction conditions.

## Which term arrives first?

At the given radius let $Z_0^{(j)}(0)$ be the first nonvanishing time derivative of the reference compression, counting its value as order zero. For the two preparations take $j=0$ or $2$. Since the two materials start with the same displacements and velocities, their equations give
$$
 X(T')=\frac{3f^2(1+w)}r\Delta\sigma Z_0^{(j)}(0)
 \frac{(T')^{j+2}}{(j+2)!}+O((T')^{j+3}),\qquad L=O((T')^{j+4}).
$$
Thus $\widehat E=-2\sqrt r X/3+O((T')^{j+4})$ and $\widehat D=O((T')^{j+4})$. The boundary value $R=1$ yields
$$
 \boxed{K(s+q,s)=-\frac{3f(1+w)}{2r^{7/2}}\,
    \Delta\sigma\,Z_0^{(j)}(0)\frac{q^{j+3}}{(j+3)!}
    +O(q^{j+4}).}
$$
In the fixed-label test $Z_0(0)=-3H(0)$. For prepared layers $Z_0''(0)=fk\Omega(0)/(3r^5)$. Both coefficients are independent of the unknown pressure slopes. At the middle of the degree-20 launch, their values are 3.17965948 and 0.59146669, respectively. With $\Delta\sigma=1$, the coefficients of $q^3$ and $q^5$ are approximately $-0.10803432$ and $-0.0010048042$. These are local, per unit mass and per unit marker. They do not give the whole pulse by simple multiplication.

### A restricted uniqueness result

Suppose the density, common data, geometry and normalization are known. Compare two bounded smooth slope profiles, equal before the start of a compact interval, with strictly positive density there. On this interval assume the indicated $Z_0^{(j)}(0)$ is bounded away from zero, and sufficient regularity for the time derivatives below. The kernel factors as $\Delta\sigma(s)$ times a regular kernel, even where $\Delta\sigma=0$. This follows by driving the zero-data difference system with $Z_0$ alone before multiplying by $\Delta\sigma$. All dependence on the candidate slopes in that regular kernel stays bounded on the finite window.

If the two traces agree, differentiate the difference integral $j+4$ times in $u$. All earlier boundary terms vanish. The first surviving term is a nonzero continuous factor times $\Delta\sigma(u)$, plus an integral over earlier labels with bounded kernel. Hence $|\Delta\sigma(u)|\le C\int_{s_a}^u|\Delta\sigma(s)|\,ds$, where $s_a$ is the start of the interval. Grönwall's inequality forces equality of the slopes there. The argument also works for a known pair of species with unknown local fraction of each.

One can use the equal-clock expansion history in the direct window as well. Under the regularity of [the receiver map](RESPONSE.md), it is a causal integral of the collar trace with diagonal $-2km/(9a_{\rm wall}^{7/2})\ne0$. This follows by integrating the shifted dust states and eliminating the vacuum triangles in causal order. The resulting integrals have bounded differentiated kernels on the regular window. One differentiation and the same inequality recover uniqueness of the input trace from equality of expansions. The clock $U_i(t)$ is monotone. Consequently the layer contribution to the wall begins one power later, at orders four and six in the elapsed wall time, respectively.

This is an injectivity argument. It presupposes exact signed differences and a specified matter law. It requires no numerical differentiation of the measured histories in our finite tests. It gives no stable inverse in the uniform norm for arbitrary profiles, no claim through a zero of the diagonal input, and no inference of the incident wave from the same unknown data. [Unrestricted conserved stresses](SILENT.md) can be invisible outside the matter.

## Separate numerical check

[The integral implementation](integral.py) uses double integration of the local oscillator equations in $(\zeta,\psi)$ with an integration matrix for polynomials on Gauss nodes. The position and velocity terms cancel in the **difference** system. We apply the pressure difference before integrating and construct the two stress coefficients from $\Delta\zeta,\Delta\psi$. This differs from evolving $L$ as a dynamical variable. Five iterations suffice in the short test. The [characteristic solver](coupling.py) uses neither a Green function expansion nor this integration matrix.

For the incident wave let $P(x)=\Phi_0(0,x)$ and $F''=V$, with $F=-(k+3/4)\log\sin x+\tfrac14\log\cos x$. Replace the free wave once in Duhamel's formula to obtain
$$
 P(x-T)-\tfrac12\int_{x-T}^{x+T}P(y)
   \left[F'((y+x+T)/2)-F'(y)\right]dy .
$$
We differentiate the expression at fixed $T$ to evaluate the matter forcing. For the outgoing wave the analogous first iterate is
$$
 R_1=1+F((v_0-u)/2)-F((v_0-u')/2)-F((v'-u)/2)+F((v'-u')/2).
$$
For a rectangle of side lengths $h_u,h_v$ in the null labels, the integral operator has sup norm at most $\delta=h_uh_v\max|V|/4$. Thus $\|R-R_1\|_\infty\le\delta^2/(1-\delta)$ when $\delta<1$. This estimate alone gives no relative error bound on the small final signal.

[The numerical comparison](check_integral.py) tests the cubic and quintic onsets by shrinking $q$ from $10^{-6}$ to $10^{-9}$ at the launch midpoint. At the last step each coefficient has relative error below $10^{-5}$. For the middle profile, at four equally spaced positive receiver times through 0.0008, raising the quadrature order from 18 to 24 changes the result by less than $10^{-8}$ of its sampled peak. The characteristic and integral results agree to within $10^{-7}$ of each respective peak after second-order extrapolation using 400 and 800 characteristic intervals. This compares the core trace. It does not independently solve the wall equations.
