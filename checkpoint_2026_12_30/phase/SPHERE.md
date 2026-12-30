# Equal gravity and pressure, different angular momenta

**Construction in four spacetime dimensions.** There are regular, asymptotically flat, self-gravitating collisionless spheres of unit-mass particles with exactly the same metric, density and isotropic pressures, yet different equilibrium distributions. One distribution depends only on energy. A second depends quadratically on the squared angular momentum and differs on occupied phase space. Their fourth velocity moments differ. We specify both, including an explicit range for the perturbation strength.

This is a restricted counterexample to treating **integrated** pressure isotropy as sufficient to deduce energy-only dependence. The distinction between a prescribed pressure on the physical curve and an identity in independent potential and radius variables is central. See the [literature comparison](CONTEXT.md) for earlier nonuniqueness results and the scope of the comparison with Proposition 1 of Gauy and Ramos-Caro.

## Two independent arguments for the pressure

Take $8\pi G=c=1$, $\Lambda=0$ and
$$
 ds^2=-N^2dt^2+dr^2/F+r^2d\Omega_2^2,\qquad F=1-2m/r.
$$
In the static orthonormal frame let $W=\sqrt{1+p_r^2+p_\perp^2}$. The energy and squared angular momentum are constants of the geodesic flow,
$$
 E=NW,\qquad q=E^2,\qquad J=L^2=r^2p_\perp^2 .
$$
A nonnegative function $f(E,J)$ thus solves stationary collisionless transport. It is even in each momentum direction. Write $x=N^2,\ y=r^2$ and regard them as independent in the momentum integrals. We use $P$ for the radial pressure and $P_t$ for **one** tangential pressure. For
$$
 f=\sqrt q\sum_{l=0}^d J^l g_l(q),\quad q\le Q,\qquad f=0\quad(q>Q)
$$
define $P(x,y)=\int f p_r^2\,d^3p/W$. Put $p_r=p\mu$ and $p_\perp^2=p^2(1-\mu^2)$. Integration with $d^3p=2\pi p^2dp\,d\mu$ gives
$$
 P=\sum_l y^l P_l(x),\qquad
 x^{l+2}P_l(x)=c_l\int_x^Q(q-x)^{l+3/2}g_l(q)\,dq,\qquad
 c_l=\pi\,\mathrm B(3/2,l+1). \tag{1}
$$
Here $\mathrm B$ is the beta function. The corresponding angular integral for $P_t$ has ratio $l+1$. For the energy density $\rho=\int fW\,d^3p$ it has ratio $2l+3$, with the radial integrand multiplied by $q/(q-x)$. Hence
$$
 P_t=P+yP_y,\qquad \rho=-P-2xP_x . \tag{2}
$$
Only after differentiation do we put $x=X(y)$, the lapse of the actual solution. Values of the polynomial extension at inaccessible momentum pairs need no physical interpretation.

## A regular finite sphere

Normalize the central lapse to one for now. Use $Q=2$ and choose
$$
 g_0^{(0)}(q)=\frac{(2-q)_+^{3/2}}{11 c_0\mathrm B(5/2,5/2)},\qquad
 P_0=\frac{(2-x)^4}{11x^2},\qquad
 \rho_0=3P_0+\frac{8(2-x)^3}{11x},\quad 1\le x\le2.
$$
All other coefficients initially vanish. Both stresses vanish beyond the edge. The central density is one and fixes the length unit. The power $3/2$ at cutoff permits a continuously differentiable distribution. The spherical Einstein equations read
$$
 m_r=\tfrac12 r^2\rho_0,\qquad
 X_y=X\,\frac{D+P_0/2}{1-2yD},\qquad
 D(y)=m/r^3=\tfrac12\int_0^1 t^2\rho_0(X(yt^2))\,dt. \tag{3}
$$
Pressure conservation follows from (2), so the angular Einstein equation follows as well. The center is regular. On a small interval the last integral is Lipschitz in $X$ in the supremum norm and $F$ stays away from zero. Integrating the second equation from $X(0)=1$ gives a contraction on a small closed ball of continuous functions. Differentiating the integral bootstraps smoothness in the interior. In particular $D(0)=1/6$ and $X_y(0)=7/33$.

As long as $1<X<2$, $X$ increases and $\rho_0$ decreases. Thus $D$ is nonincreasing. At a given $y$, integrate the lower bound $D(y)/(1-2vD(y))$ for $(\log X)'(v)$ on $0\le v\le y$. This gives $X(y)\ge F(y)^{-1/2}$ and excludes a horizon. There can be no breakdown at finite radius before reaching 2. If the solution extended to infinity with $X<2$, integrate $dX/dr\ge 2m(r)/r^2$ outwards and use monotonicity of $m$ to get $2-X\ge 2m(r)/r$. Since $\rho_0\ge(4/11)(2-X)^3$, one would have $m_r\ge(16/11)m^3/r$. Integration from any radius with positive mass would make $1/m^2$ negative. Thus the surface $R$ is finite.

Join to Schwarzschild vacuum there. With the original clock, $X=2F/F(R)$ outside. Restoring the unit lapse at infinity multiplies $N$ and $E$ by $\sqrt{F(R)/2}$. Compose the distribution with the inverse energy rescaling. The normalized cutoff is $\sqrt{F(R)}<1$, so all occupied particles are bound. All expressions below use the central clock. The construction is for an ordinary four-dimensional sphere with zero cosmological constant, separate from the earlier five-dimensional AdS annulus.

## A second distribution on exactly this geometry

Let $Y=X^{-1}$ on $1\le x\le2$. Set $a=6/5$ and
$$
 h(x)=\frac{(a-x)_+^8}{11x^4},\qquad
 \delta P(x,y)=h(x)[y-Y(x)]^2. \tag{4}
$$
The square follows [Dejonghe’s Newtonian construction, §4](https://doi.org/10.1093/mnras/224.1.13). Here the pressure and density use relativistic weights and both distributions source the metric. Write $\delta P_l$ for its three polynomial coefficients. The change, its $x$ derivative and its $y$ derivative all vanish on the physical curve. Equations (2) therefore give exactly the original stress and density for $P_0+\alpha\delta P$ at every radius. The metric in (3) remains a solution for any admissible $\alpha$.

For $q<a$ put
$$
 \delta g_l(q)=\frac{(-1)^{l+3}}{c_l\Gamma(l+5/2)\sqrt\pi}
 \int_q^a\frac{\partial_t^{\,l+3}[t^{l+2}\delta P_l(t)]}{\sqrt{t-q}}\,dt
 \quad(l=0,1,2), \tag{5}
$$
and set these coefficients to zero above $a$. To check (5) substitute in (1), interchange integrals and integrate the inner kernel over $x<q<t$. It equals $(t-x)^{l+2}\mathrm B(l+5/2,1/2)$. The remaining integral recovers the differentiated function by integration by parts, since all needed boundary terms vanish at $a$. The least regular coefficient behaves as $(a-q)^{7/2}$ there. More generally one can take smooth $h$ of compact support strictly inside $(1,2)$, for which no cutoff differentiability issue arises. Inversion generally changes particles at **lower** energies too.

The perturbed distribution is
$$
 f_\alpha=\sqrt q\left[g_0^{(0)}(q)+\alpha\sum_{l=0}^2 J^l\delta g_l(q)\right].
$$
The [rational bound](POSITIVE.md) proves $f_\alpha\ge f_0/4$ on the entire attainable phase space when $|\alpha|\le1/8$. At $l=2$ the differentiated function in (5) is simply $(a-t)^8/11$. Hence $\delta g_2>0$ for $1<q<a$. For every such energy there are radii with $1<X<q$ and a nontrivial interval of angular momenta. A quadratic with this leading coefficient cannot be constant there. One may extend $f_\alpha$ away from accessible invariants by a smooth energy-dependent nonnegative cutoff in $J$ with a margin by continuity. The equations sample only accessible pairs.

## What can distinguish the two?

For the fourth radial velocity moment $A=\int f p_r^4\,d^3p/W^3$, [the moment identity](MOMENTS.md) gives the difference per unit $\alpha$,
$$
 \delta A(y)=\frac32\sqrt{X(y)}\int_{X(y)}^a
              \frac{h(t)}{t^{3/2}}[y-Y(t)]^2\,dt>0\qquad(X(y)<a).
$$
For $X\ge a$ the difference is zero. The [initial tidal experiment](AXIAL.md) couples to this difference in the matter. The effect is small in the [numerical example](NUMERICS.md). Without a disturbance both static metrics coincide, including the vacuum exterior. The argument establishes neither long-time stability nor an externally observable waveform.
