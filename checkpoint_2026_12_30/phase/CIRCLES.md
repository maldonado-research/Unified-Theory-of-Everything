# What changes on a two-sphere of positions?

**In four spacetime dimensions a stationary population of circular geodesics cannot hide a different fourth direction moment behind the same static density.** The sharp gain from an error in angular density to the corresponding error in the fourth moment is $13/12$ in the norms below. Recovering the entire orbit distribution is less stable.

The [earlier example](../../checkpoint_2026_12_30/solid/CONTEXT.md) used a three-sphere of positions. Each tangent space there had three dimensions and a two-sphere of unit directions. Here the positions form a two-sphere and the unit tangent directions at one point form a circle. This changes the information contained in the density.

## Which data enter?

On a regular interval take a static spherical metric
$$
 ds^2=-N(r)^2dt^2+dr^2/F(r)+r^2d\Omega_2^2,\qquad N,F>0.
$$
Work at a fixed radius of a stationary, collisionless ensemble of massive particles on circular geodesics. The radial geodesic equation gives $N N_r\dot t^2=r|\dot x|^2$ for the unit position vector $x$ with dots denoting proper time derivatives. Thus all have the same nonzero physical speed $v$ and
$$
 u=v^2=\frac{rN_r}{N}\in(0,1),\qquad |dx/dt|=Nv/r.
$$
The angular equation gives constant-speed great circles. For unit direction $n$, the oriented unit normal $p=x\times n$ is conserved. Conversely $x\cdot p=0$ and $n=p\times x$. Changing $p$ to $-p$ reverses the orbit.

A finite stationary angular measure disintegrates into a measure $\mu$ on oriented normals and uniform phase at each $p$. Indeed one can average any test over one period without changing its integral. The phase average depends only on $p$. Weight by the local static-frame energy of each particle and use normalized angular area $d\sigma=d\Omega_2/(4\pi)$ so that $\mu(S^2)$ is the angular mean density. A radial disintegration gives the statement at almost every occupied radius.

Define $A_j\mu$ by testing against any continuous tangent $j$-tensor $H$,
$$
 \langle H,A_j\mu\rangle=
 \int d\mu(p)\int_{x\perp p} H(x)\cdot (p\times x)^{\otimes j}\,\frac{d\phi_x}{2\pi}.
$$
Dots indicate full contraction. For $d\mu=f\,d\sigma$ the output has density
$$
 (A_j f)(x)=\int_{p\perp x}(p\times x)^{\otimes j} f(p)\,\frac{d\phi_p}{2\pi}.
$$
Both integrals average a uniform orthogonal pair when $f=1$. Swapping their order follows by rotation invariance. $A_0$ is the normalized Funk transform, the average over a great circle. In an orthonormal static frame the density, energy flux and tangent stress are respectively
$$
 D=A_0\mu,\qquad T^{\hat 0\hat a}=v (A_1\mu)^a,\qquad
 T^{\hat a\hat b}=u(A_2\mu)^{ab}.
$$
The radial stress and radial flux vanish. The tangent trace is $uD$. The physical fourth moment in the fixed-momentum response has weight $v^4 A_4\mu$. These are energy-weighted moments per volume. Dividing by local density near a vacuum edge changes the noise question.

## Spectrum and uniqueness including singular orbit measures

Use normalized spatial $L^2$ with the full Frobenius norm on tensors. For a degree $\ell$ spherical harmonic $f_\ell$ on the normals,
$$
 \|A_j f_\ell\|_2^2=\lambda_{j\ell}\|f_\ell\|_2^2,\qquad
 \lambda_{j\ell}=\int_0^{2\pi}\cos^j\alpha\,P_\ell(\cos\alpha)\,\frac{d\alpha}{2\pi}.
$$
Here $P_\ell(1)=1$. To prove this, square the phase integral at $x$ using two normals $p,q$ on its equator. The contraction of the two powers of the velocities' unit directions is $(p\cdot q)^j$. At fixed $p$ the angle $\alpha$ from $p$ to $q$ around $x$ is uniform, and averaging $x$ over the equator of $p$ averages $q$ over the latitude $p\cdot q=\cos\alpha$. The harmonic latitude average is $P_\ell(\cos\alpha) f_\ell(p)$ by the zonal harmonic addition formula. This also proves $A_j^*A_j f_\ell=\lambda_{j\ell} f_\ell$ and orthogonality across degrees. The identity is pointwise for harmonic inputs. Pairing a finite measure with these smooth tests gives
$$
 \langle A_j f_\ell,A_j\mu\rangle=\lambda_{j\ell}\langle f_\ell,\mu\rangle
$$
in real harmonics, without taking a squared norm of a singular output.

Put $c_h=\binom{2h}{h}/4^h$ for $h\ge0$ and $c_h=0$ for negative indices. The generating function factors as $(1-te^{i\alpha})^{-1/2}(1-te^{-i\alpha})^{-1/2}$. Consequently
$$
 P_\ell(\cos\alpha)=\sum_{a+b=\ell,\ a,b\ge0}c_a c_b e^{i(a-b)\alpha}.
$$
Even $j$ tests only even $\ell$ and odd $j$ tests only odd $\ell$. In particular
$$
 \lambda_{0,2h}=c_h^2,\qquad \lambda_{1,2h+1}=c_h c_{h+1}.
$$
Both are strictly positive. The density determines the reversal-even part of $\mu$. The energy flux at known $v>0$ determines the odd part. Equality on all harmonics implies equality of finite measures by density of spherical polynomials in continuous functions. Recovering the full law loses half an angular derivative since $c_h\sim 1/\sqrt{\pi h}$. Odd-law recovery also divides by $v$.

If $D$ is constant, the even part is uniform. If the flux vanishes, the odd part is zero. At constant density the even moments obey
$$
 A_2\mu=D\,\gamma/2,\qquad
 (A_4\mu)_{abcd}=\frac D8(\gamma_{ab}\gamma_{cd}+\gamma_{ac}\gamma_{bd}+\gamma_{ad}\gamma_{bc}),
$$
where $\gamma$ is the orthonormal tangent metric. In particular the two tangent pressures equal $uD/2$ and the static radial conservation equation $(N_r/N)D-2p_t/r=0$ holds. A population bias proportional to $P_4(p\cdot e)$ about a fixed axis $e$ would leave a density bias $P_4(0)P_4(x\cdot e)=3P_4(x\cdot e)/8$ per unit coefficient, even before one measured the stress. With a single contributing matter source, fixing the spherical solution of Einstein's equations fixes its stress and hence its energy-weighted angular law. Different particle labels with identical total energy measures remain indistinguishable.

## The fourth moment can be recovered without amplifying fine scales

For each even density harmonic $D_{2h}$ apply $A_4$ to $D_{2h}/P_{2h}(0)$, using $P_{2h}(0)=(-1)^hc_h$. Denote the resulting direct map from density to fourth moment by $\mathcal R$. Its squared gain per degree is
$$
 g_h=\frac{\lambda_{4,2h}}{c_h^2}
 =\frac38+\frac12\frac{c_{h-1}c_{h+1}}{c_h^2}
      +\frac18\frac{c_{h-2}c_{h+2}}{c_h^2}.
$$
The formula follows by expanding $\cos^4\alpha$. For $h\ge1$ the first ratio is
$R_h=1+1/[(2h-1)(h+1)]$. For $h\ge2$ the second is $R_{h-1}R_h^2R_{h+1}$. Both decrease wherever these expressions apply. The first three gains squared are $3/8,9/8,169/144$ and the limit is one. Thus
$$
 \boxed{\|\mathcal R\,\Delta D\|_2\le\tfrac{13}{12}\|\Delta D\|_2.}
$$
Equality holds for pure degree four, including a small signed change between positive orbit densities. The trace-free rank-four projection alone has sharp gain $\sqrt{35}/12$ since its contraction kernel is $\cos(4\alpha)/8$ on the tangent circle. Indeed the trace-free projection of the fourth power in two dimensions keeps only its fourth Fourier harmonic. For the second moment the squared gain is $(1+R_h)/2$ for $h\ge1$ and $1/2$ for $h=0$, with sharp norm $\sqrt5/2$.

These estimates extend from finite harmonic series to $L^2$ density by orthogonality. If the original orbit measure is singular but its density lies in $L^2$, smooth it by a rotational approximate identity. The outputs converge weakly as measures and the densities converge strongly in $L^2$, identifying the same limit for the fourth moment. For noisy density one may discard any odd component, an orthogonal projection that cannot increase the error against the true even density. Missing even modes still contribute truncation error. For a known speed the physical bound is multiplied by $v^4$. The estimate assumes angular data at a known radius, with no line-of-sight integration.

## A bound when tangential speeds vary

This extension needs an extra assumption. At a given radius suppose the occupation is still uniform around each orbital plane conditional on the speed, as in a distribution depending on conserved energy and angular momentum in a central field. A stationary family of eccentric orbits with aligned periapses need not obey this assumption. Use only the **purely tangent** moments. Let $w=v_t^2\in[0,1]$ and let $\mu_j$ be the orbit-normal energy measure weighted by $w^j$. The density, tangential stress trace and fourth tangent moment are $D=A_0\mu_0$, $P=A_0\mu_1$, $U=A_4\mu_2$ respectively. Radial orbits with $w=0$ require a compatible plane disintegration or separate removal.

Compare two such clouds having identical constant $D>0$ and $P=uD$. The even parts of $\mu_0$ and $\mu_1$ are $D\,d\sigma$ and $uD\,d\sigma$ by the same inversion. In the reversal-symmetrized law the conditional mean of $w$ at almost every normal is $u$. Thus the only remaining difference in $U$ comes from the conditional variance of $w$. If $|w-u|\le\delta$ in both clouds the variances lie between zero and $b=\min(\delta^2,u(1-u))$, using $w^2\le w$. Pointwise almost everywhere,
$$
 \|\Delta U(x)\|_F\le \sqrt{3/8}\,D\, b .
$$
Indeed the variance difference is bounded in absolute value by $b$, and the squared norm pairs two directions with nonnegative kernel $(n\cdot n')^4$ of circle mean $3/8$. This quadratic suppression concerns instantaneous fourth moments. It says nothing by itself about radial forces, past trajectories or stability.

[Exact checks](check_circles.py) compare independent Legendre integrals, check the gain ratios, verify the tangent fourth trace-free kernel and test a finite speed mixture.
