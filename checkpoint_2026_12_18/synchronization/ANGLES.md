# How much of the marker sky does the source need?

**A shared initial field suffices for the leading angular pattern.** If the source has only a new, arbitrary marker map, exact synthesis of that same pattern requires information from arbitrarily close to the antipode. A known finite set of angular degrees changes this conclusion.

## What is being synthesized?

Take the angular factor in the [short rise calculation](LIMIT.md), stripping off the common time dependence and overall constants. For the unit three-sphere write
$$
 D=-\Delta_{S^3},\quad \lambda=k^2=\ell(\ell+2)=n^2-1,\quad n=\ell+1,\quad
 P=D(D-3),\quad b=-\beta=1+e>0,\quad d=\frac{2}{9a^2 h_m}>0 .
$$
Here $a,e,h_m$ are frozen background values. Let $m$ denote the smooth initial marker contrast, with degrees zero and one absent. The signed trace factor is $-Sm$ where
$$
 S=P^{-1}(b+dD),\qquad
 \sigma_n=\frac{b+d(n^2-1)}{(n^2-1)(n^2-4)}
 =\frac{d+b/3}{n^2-4}-\frac{b/3}{n^2-1},\qquad n\ge3 .
$$
The inverse always acts on this restricted space. The two exceptional degrees require separate gravitational equations. For a recipe $-Am$ define the worst relative mismatch
$$
 E(A)=\sup_{m\ne0}
 \frac{\|P A m-(b+dD)m\|_{L^2(S^3)}}{\|(b+dD)m\|_{L^2(S^3)}} .
$$
This weights errors as they enter the leading expansion rate with the prescribed common time profile. Zero signal gives $E=1$. An isotropic multiplier gives $E=\sup_{n\ge3}|1-A_n/\sigma_n|$ by orthogonality. The unrestricted-degree propagation bounds below concern **the formal sequence of leading coefficients**. The short rise expansion holds at fixed degree. Taking a supremum of those coefficients supplies no uniform estimate on the actual rate at fixed nonzero duration.

## One earlier field can supply both patterns

Let $\psi$ be a smooth scalar with no exceptional harmonics, shared by both preparations in matching angular coordinates. Set
$$
 \boxed{m=P\psi,\qquad -Sm=-(b+dD)\psi.}
$$
Each output uses only derivatives at the same angle. Every allowed smooth marker map occurs, since dividing its coefficients by $\lambda(\lambda-3)$ preserves smoothness. Inferring $\psi$ *from* a newly measured $m$ would still require the inverse. A seed with low harmonics needs a convention for their removal on the trace side.

Four and two are the minimum derivative orders for a nonzero, single-scalar, rotation-invariant linear differential pair working on all degrees. An invariant scalar differential operator is a polynomial in $D$. Its leading symbol at a point is rotation invariant in the tangent space, hence a constant times a power of squared momentum. Subtract that power of $D$ and repeat at lower order. If the two operators for the marker and the unsigned target are $p(D),q(D)$ then
$$
 X(X-3)q(X)=(b+dX)p(X)
$$
on infinitely many eigenvalues and hence identically. The linear factor is nonzero at both roots of the quadratic, so $p$ must contain $X(X-3)$ and $q$ must contain $b+dX$. Extra common factors are possible. The proof counts derivative order for this specific class of recipes only.

This construction requires shared radial preparation, agreement on angular orientation and a common clock. It gives no dynamics for that agreement. An elliptic constraint on gravitational initial data can already encode correlations. Reconstructing a gravitational master variable may itself be nonlocal in angle. A restriction on synthesizing this **scalar trace** from marker values alone cannot establish superluminal communication or rule out local evolution of correlated constrained fields.

## Why the same seed works one order further

The corrected launch in [the short rise calculation](LIMIT.md) appears to need further angular inversions. **Both extra denominators cancel.** In this section $S$ denotes the temporal gate, $I=\int_0^z S$, $J=\int_0^z I$, and $\lambda=k^2$ as above. Use the [vacuum potential](../../checkpoint_2026_12_15/scalar/BULK_TEST.md) with $x=\mu/r^2$, $f=1+r^2-x$ and
$$
 \eta(r)=\frac{12x}{\lambda-3+6x},\quad W(r)=\frac{f}{r}\eta(r),\qquad
 B_\mu(r)=-\frac{\lambda+3/4}{r}+\frac{13\mu}{4r^3}-\frac r4 .
$$
Direct differentiation at fixed $\mu$ gives
$$
 \boxed{\mathcal V/f=2W'(r)+B_\mu'(r).}
$$
The radial derivative contains the only angular denominator. Let $R$ be the donor radius at first contact, $a$ the receiver radius, $r_0=\tan(-U_i(0))$ the launch radius. Write $u_w=dU_w/dt$, $u_i=dU_i/dt$, $s_d=d\tau/dt$ along corresponding rays at activation. Use the [donor](../../checkpoint_2026_12_15/return_wave/DONOR.md) quantities $H_d,\beta_o,\rho$ normalized by radius as in that reference.

The [exterior integral](../../checkpoint_2026_12_15/incident/TRANSMISSION.md) per receiver time is $(u_w/2)\int_R^a(\mathcal V/f)\,dr$ since $dV=2dr/f$ at fixed $U$. Its endpoint terms are
$$
 u_w W(a)=(-\beta-H)\eta(a),\qquad
 u_w W(R)=s_d(\beta_o-H_d)\eta(R).
$$
Indeed $u_w=1/[a(H-\beta)]=s_d/[R(\beta_o+H_d)]$, and $f/r^2$ equals the corresponding difference of squared normal and expansion rates. The receiver contribution $-(G-1)\beta-\dot A/A=2H-\beta/2+(\beta+H)\eta(a)$ cancels the upper term. The dust contribution $s_d[5\rho/2+(\beta_o-H_d)\eta(R)]$ cancels the lower one. In the empty core $W=0$. Thus the combined coefficient of $T$ in the corrected initial displacement is
$$
 \boxed{L(\lambda)=2H-\beta/2+5s_d\rho/2+
 \frac{u_w}2[B_\mu(a)-B_\mu(R)]
 +\frac{u_i}2[B_0(R)-B_0(r_0)].}
$$
For the interior ray trace alone omit the last term. Both versions are affine in $\lambda$. For the displacement the slope is
$$
 L_1=\tfrac12 u_w(1/R-1/a)+\tfrac12 u_i(1/r_0-1/R)>0
$$
for $r_0<R<a$. All other time terms inside the launch numerator in [the implementation](next_order.py) are at most affine, including the clock adjustment. Multiplication by $T$ raises the degree to at most two. The denominator is proportional to $\lambda(\lambda-3)$. Thus a seed $m=P\psi$ supplies the entire corrected displacement as a sum of **three common time profiles** multiplying $\psi,D\psi,D^2\psi$. Temporal differentiation preserves this structure. This also holds when the implementation retains the terms proportional to the width inside the correction. There is no assertion of this cancellation at every order.

### When are all three time profiles necessary?

For a sharper statement keep $l\ne0$ fixed and expand the prescribed displacement strictly through the first correction. Remove the overall $hF_0^2/\Lambda$ and write the remaining expression as
$$
 F(\lambda,z)=2l(\beta-d\lambda)IS+h\,Q(\lambda,z).
$$
Here $Q$ includes the width term from $T'$ and the remaining correction evaluated at zero width inside its coefficient. Set $y=\lambda-\beta/d$ as a polynomial variable. This change of origin does not require a physical mode at $\beta/d$. The $y^2$ coefficient is $-h L_1 l d I^2$. The $y^0$ coefficient is
$$
 h\left[
 c I^2+\beta\{-5+\tfrac32 l(3\gamma-4H)\} SJ
 +2Hl(3h_m-2\beta)zIS\right],
 \qquad c=3\beta+l[3H h_m-(2H+3\gamma/2)\beta].
$$
To verify it, at $y=0$ the leading $T$ and its time derivatives vanish. The width adjustment in $T'$ contributes $3\beta I^2-5\beta SJ$. In the remaining material correction use
$\psi_1-l U_1=l[2\gamma zI+(4H-3\gamma)J]$ for the first perturbation primitive and background velocity corrections, obtained by integration by parts. Substitution in $T_1'$ gives the displayed result.

Suppose the gate starts as $S=C z^p(1+e_1z+e_2z^2+\cdots)$, $C>0$. The $y^1$ coefficient begins with $-2ld IS$ of order $2p+1$. Its correction and both other coefficients start at order $2p+2$ or higher. For the benchmark rounded gate with kernel exponent four and width $1/40$, the onset has $p=7$, $e_1=-4221/80$, $e_2=4459/4$. To obtain these numbers in [the gate integral](predict.py), put $t=-1+42zv$, $0\le v\le1$, near onset. The clamped cubic has $p=2$, $e_1=-2/3$, $e_2=0$.

Divide $I^2,SJ,zIS$ by $C^2 z^{2p+2}$ and put their coefficients of powers zero through two in three rows. The determinant is
$$
 \begin{cases}
 e_1(55e_1^2-81e_2)/1847577600 & p=7,\\
 e_1(15e_1^2-16e_2)/518400 & p=2 .
 \end{cases}
$$
Both are nonzero for the corresponding gates. Since $H<0$ makes the $zIS$ coefficient nonzero for $h>0$, the constant and quadratic coefficients are independent. The earlier onset of the linear coefficient proves independence of all three. Evaluation on any three distinct degrees has an invertible Vandermonde matrix. Therefore **three is minimal** for this strictly truncated history on a contracting background with at least three active degrees. The claim counts separable time profiles, not independent random seeds. It concerns exact equality to this truncated formula, with no lower bound on the error of a two-profile fit at finite precision.

### Numerical size in the local material model

The separate [local material calculation](material.py) evolves two angular coefficients $P_m,Q_m$ independent of degree. Its launch numerator is proportional to $\dot P_m+\lambda\dot Q_m+L(\lambda)(P_m+\lambda Q_m)$. Thus three profiles still suffice. At the original width, with the benchmark rounding, [the checker](check_angles.py) uses degrees 2, 20 and 48 to interpolate $\lambda(\lambda-3)$ times the displacement as a quadratic. The maximum error at the held-out degree 12 is below $10^{-11}$ of its peak. For the three fitting degrees, divide each displacement history by its own peak absolute value. On 50, 100 and 200 equal receiver-time intervals sampled from the same 200-interval run, the third singular value divided by the first is about $1.7620$, $1.7564$ and $1.7524$ times $10^{-7}$, respectively. The third direction is numerically distinct but small. This ratio measures the relative error of the best rank-two approximation in matrix spectral norm for these normalized samples. It gives no bound on the propagated expansion error.

## If the angular band is known

Return to the leading angular operator $S$. Suppose exactly $N$ distinct degrees are allowed, at nodes $\lambda_j>3$. A polynomial in $D$ of degree $N-1$ interpolates the desired values. This is minimal. For $w_j=1/\prod_{i\ne j}(\lambda_j-\lambda_i)$, the top coefficient of the interpolant is
$$
 \sum_j w_j\sigma_{n_j}=(-1)^{N-1}
 \left(\frac{d+b/3}{\prod_j(\lambda_j-3)}-\frac{b/3}{\prod_j\lambda_j}\right)\ne0.
$$
This follows by decomposing $1/\prod_j(X-\lambda_j)$ into simple fractions at $X=3,0$. Thus an exact isotropic differential recipe directly from the marker for $\ell=2,\ldots,48$ needs order **92**. If $N\ge2$, limiting the degree to $N-2$ gives the exact best relative error
$$
 \frac{|\sum_j w_j\sigma_{n_j}|}{\sum_j |w_j|\sigma_{n_j}} .
$$
Indeed the weighted sum of the fitted values must vanish. The triangle inequality gives the bound, and signed relative errors proportional to $\operatorname{sign} w_j$ attain it by making the top coefficient zero.

A constant multiplier alone has minimum error $(\sigma_3-\sigma_{49})/(\sigma_3+\sigma_{49})$ on the stated band, by balancing the two endpoint errors. Since $\sigma_{49}/\sigma_3\le5/2397$, this is at least $2392/2402>0.9958$. At the opposite extreme, every nonzero polynomial has unbounded relative error on the unrestricted sequence because $\sigma_n\sim d/n^2$. Exact finite-band differentiation is sensitive to unmodeled fine structure.

## A bound from finite angular propagation

Call a continuous linear map from smooth scalars to smooth scalars of **reach $R$** if each output uses only input within geodesic distance $R$ of that point. Allow any response kernel supported there, including distributions, and no other information about $m$. Write $E_*(R)$ for the infimum over those maps. For $0<R\le1/3$,
$$
 \boxed{\frac{1-C}{1+C}\le E_*(R)
 \le 1-\frac{19 R^2}{24(1+b/(8d))},\qquad C=\frac{36R^2}{\pi-5R^3}.}
$$
In particular the best guaranteed improvement over zero signal scales as $R^2$ for fixed $b,d$ as $R$ shrinks. For illustration, $R=0.00272$ radians gives $E_*(R)>0.99983$. This reach comes from the [earlier last-emission slice and original gate](../../checkpoint_2026_12_15/incident/DELAY.md). The example would apply to the leading rule if that slice were the first access to the marker with that angular budget. It does not constrain an earlier preparation or a bounded band.

### Why no short-range linear filter can do much better

Averaging a map over conjugation by rotations preserves reach and cannot increase $E$, by invariance of $P,D$ and convexity of the norm. It therefore suffices to consider rotation-invariant maps. Fix an output point and denote the corresponding distribution on the input sphere by $K$, supported where the polar distance $\theta\le R<\pi$. Averaging a degree $n-1$ harmonic over rotations about that point gives its value there times the regular radial solution
$$
 Z_n(\theta)=\frac{\sin(n\theta)}{n\sin\theta}.
$$
This follows by substituting $\sin\theta\, Z_n$ in the radial Laplace equation with $Z_n(0)=1$. Thus $A_n=\langle K,Z_n\rangle$ for $n\ge1$.

These multipliers extend to the Fourier coefficients of an even distribution $f$ on the circle supported on $[-R,R]$. For smooth periodic $v$ define
$$
 \langle f,v\rangle=2\pi\left\langle K,\frac{\theta}{\sin\theta}
 \int_{-1}^1 v(t\theta)\frac{dt}{2}\right\rangle .
$$
Cut off the test function smoothly away from the cap before reaching $\pi$. It is smooth at the pole by evenness. Testing with $e^{-in\theta}$ and dividing by $2\pi$ gives $A_{|n|}$, defining $A_0$ by continuation. The three coefficients $A_0,A_1,A_2$ are unconstrained by the error metric.

Assume $E<\infty$. Then $|A_n|\le(1+E)\sigma_n$ for $n\ge3$, so the series $f=A_0+2\sum_{n\ge1}A_n\cos(n\theta)$ converges absolutely and $f(R)=0$. Write $F=\|f\|_\infty$. Support implies $|A_n|\le RF/\pi$ for every coefficient. Subtract the value at $R$ on the cap and use $|\cos(n\theta)-\cos(nR)|\le\min(n^2R^2/2,2)$. The $n=1,2$ terms contribute at most $5R^3F/\pi$. For the rest,
$$
 \frac{\sigma_n}{\sigma_3}\le \frac{5}{n^2-4}\le\frac9{n^2},
 \qquad
 \sum_{n\ge1}\min(R^2/2,2/n^2)
 \le\int_0^\infty\min(R^2/2,2/x^2)\,dx=2R .
$$
Consequently $(1-5R^3/\pi)F\le36(1+E)\sigma_3 R$. Combining with $(1-E)\sigma_3\le|A_3|\le RF/\pi$ proves the lower bound.

### A local wave construction

As an auxiliary processor on the unit sphere evolve
$$
 u_{ss}+(D+1)u=0,\qquad u(0)=m,\quad u_s(0)=0,\qquad
 A_R m=d\int_0^R\frac{(R-s)^2}{2R}u(s)\,ds .
$$
The propagation speed is one in angular time $s$. The weighted history can be accumulated at each point. Since each mode evolves as $\cos(ns)$, integration gives
$$
 \frac{(A_R)_n}{\sigma_n}=
 \left(1-\frac{\sin(nR)}{nR}\right)
 \frac{1-4/n^2}{1+b/[d(n^2-1)]}.
$$
For $z>0$, $1-\sin z/z$ lies between $(19/120)\min(z^2,1)$ and $1+1/\pi$. Use the alternating series up to $z=1$, monotonicity of $\sin z/z$ to $\pi$, and $|\sin z|\le1$ beyond. For $R\le1/3$, $\min(n^2 R^2,1)\ge9R^2$. With $n\ge3$ this proves the upper bound on $E_*$. This is a mathematical local wave filter. An implementation by the [proposed material](../emitter/ACTION.md) with finite energy has yet to be derived.

## Exact reach

A full angular time $\pi$ suffices with the same auxiliary wave. Take
$$
 S m=\int_0^\pi \frac{\pi-s}{\pi}
 \left[\frac b3\sin s-\frac{d+b/3}{2}\sin(2s)\right]u(s)\,ds
$$
on the allowed subspace. For $p=1,2$ and $n\ge3$ the integral of $(\pi-s)\sin(ps)\cos(ns)$ is $-\pi p/(n^2-p^2)$, giving precisely $\sigma_n$.

For any $R<\pi$, suppose an exact filter existed and form $f$ as above. Matching its high Fourier coefficients forces the distribution identity
$$
 (-\partial_\theta^2-1)(-\partial_\theta^2-4)f
 =2\pi[(b-d)-d\partial_\theta^2]\delta_0+T(\theta)
$$
with $T$ a trigonometric polynomial of degree at most two. On the open complement of the cap $T$ must vanish, hence it vanishes identically. At frequency one this would give $0=b$, impossible. Even errors tending to zero at this fixed reach are impossible. Their high Fourier tails converge uniformly in sum to the prescribed tail by summability of $\sigma_n$. On an exterior arc the free low polynomial must cancel that tail, so its three coefficients converge by evaluation at three distinct angles in $(R,\pi)$. The limit contradicts the same identity.

There are also indistinguishable marker maps for *any* deterministic pointwise procedure with no prior information. Otherwise the exact zonal kernel of $S$ at one point would annihilate every smooth input supported in the open exterior with vanishing degree-zero and degree-one moments, by comparison with zero data. Its restriction there would then factor through those finitely many moments and equal a linear combination of the low harmonics. Subtracting that combination globally and averaging over pole-preserving rotations would give a cap-supported kernel with the same high coefficients, already excluded. This last argument concerns exact recovery. The quantitative bounds above assume linearity.

[Checks of angular cancellation, rank, interpolation, wave integrals and constants](check_angles.py)
