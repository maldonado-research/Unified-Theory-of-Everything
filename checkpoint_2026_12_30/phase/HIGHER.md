# How many tidal derivatives reveal a hidden velocity moment?

**Ideal uniqueness with a local array.** For a known regular static sphere of unit-mass particles with spherically symmetric distributions in phase space, compare two initially even equilibrium populations with the same stress. Apply a common spherical deformation in a core strictly inside the matter. At every radius there, measure a particular combination of the radial and angular tides along the initial normal geodesics. Equality of its proper-time derivatives through order $d-1$ forces equality of every equilibrium velocity moment through order $2d$ in the core. This uses a regular center and an exact continuum of initial measurements.

Consequently for equilibria of [angular degree at most $d$](MOMENTS.md), the derivatives through $d-1$ suffice if the core contains all differences and the moments outside agree. For $d\ge2$ lower derivative orders can miss the [degree-$d$ invisible pair](MOMENTS.md) built there with $n=d-1$. The statement about actual derivatives assumes sufficient regularity of the Cauchy evolution in the measurement region. Without that regularity, the result is an identity of the formal initial Taylor coefficients determined by the equations. It does not assert convergence in time of a series.

## Which moment can enter first?

Use the [initial experiment](AXIAL.md) with its sign conventions and exact density compensation. In Gaussian coordinates let $P_i$ be canonical spatial momenta and $W=\sqrt{1+\gamma^{ij}P_iP_j}$. For a list $I$ of $l$ spatial indices define the covariant tensors
$$
 T_{l,I}=\frac{1}{\sqrt{\det\gamma}}\int f P_{i_1}\cdots P_{i_l} W^{1-l}d^3P.
$$
The first three are the local density, momentum and spatial stress. Use coordinate time derivatives along the Gaussian lines. The hierarchy is
$$
 \dot T_{l,I}=-D^aT_{l+1,aI}+(\operatorname{tr}K)T_{l,I}
                 -(l-1)K^{ab}T_{l+2,abI}. \tag{1}
$$
Indeed the Hamiltonian flow part is $P^a/W$ times the horizontal derivative $\partial_a+\Gamma^j_{ai}P_j\partial_{P_i}$ of $f$. At a spatial normal-coordinate point the connection and first spatial derivatives of the metric vanish, giving the displayed spatial divergence. The formula is tensorial under time-independent spatial coordinate changes. Differentiating the measure and $W$ at fixed $P$ gives the other terms. The identity also holds weakly by testing the transport equation with momentum polynomials times powers of $W$ on bounded momentum support. Successive differentiations below can be understood as recursions of smooth spatial moments at the initial slice. In particular differentiating the distribution pointwise at its energy cutoff to arbitrarily high order is unnecessary.

Let $n\ge2$ and assume equal original moments of order through $2n-2$ throughout the open core. Odd ones vanish initially. Use the symbol $\Delta$ for differences. The prepared data have the same metric and $K=\varepsilon k$, and the same multiplier $\lambda$ on both particle densities. Repeated time differentiation of (1) at the initial slice gives
$$
 \Delta \partial_\tau^{n-1}T_{2,ij}
  =(-1)^{n-1}(2n-3)!!\,\varepsilon^{n-1}\lambda\,
     \Delta T^{\rm eq}_{2n,ijI}(k^{\otimes(n-1)})^I . \tag{2}
$$
The superscript on the right denotes the original equilibrium. Each step increases rank by at most two. To reach rank $2n$ every step must take the last term of (1) and none may differentiate its coefficient. In particular derivatives of the common $\lambda$ cannot enter the contrast at this order.

To check feedback in this counting, $\dot\gamma=-2K$ and the equation for $\dot K$ in [AXIAL](AXIAL.md) uses $\gamma,K$, their spatial derivatives and $T_0,T_2$. At step $j$ all tensor derivatives with $l+2j<2n$ agree by induction from (1). The metric and curvature data $\gamma,K$ agree through time order $n-1$ since their evolution uses only lower derivatives of $T_0,T_2$. Spatial derivatives of equal functions agree on the open core. The density $T_0$ agrees through order $n-1$. Thus the first possible difference in the proper-time derivatives of the parallel-frame tidal tensor $\mathcal E$ occurs at $n-1$. It is the **negative spatial stress difference** from (2) plus one half its trace times the identity. All frame and metric derivatives needed at this order agree.

## One spherical input for every order

Take $k=I$ in an orthonormal frame in the core. Use $b=1$ there in the spherical construction of [AXIAL](AXIAL.md) and taper smoothly to zero still inside positive density. This tensor is regular at the center. Here $\lambda=1+3\varepsilon^2/\rho$ in the core. Use sufficiently small nonzero $\varepsilon$ to keep $\lambda>0$ also in the taper. The experiment specifies a common initial expansion or contraction rate with a second-order density change.

Write $N$ for the equilibrium lapse and $u_b=\Delta M_{n,b}/N^{2n-3}$ with the [moment indices](MOMENTS.md). Once the lower moments agree, the calibrated observable at this order is
$$
 \Phi_n=
 \frac{2\,\Delta\partial_\tau^{n-1}
              (\mathcal E_{rr}+\mathcal E_{\theta\theta})}
 {(-1)^{n-1}(2n-3)!!\,\varepsilon^{n-1}\lambda N^{2n-3}}
 =\sum_{b=1}^n\binom{n-1}{b-1}u_b . \tag{3}
$$
Here $r,\theta$ are orthonormal frame labels. In (2) each contraction supplies $|p|^2=p_r^2+p_\perp^2$. Twice the sum of the two tidal entries extracts the tangential trace of the stress difference. Multiplication by $p_\perp^2$ and the binomial expansion give (3). At $n=2$ this reads $(\Delta B+\Delta C)/N$.

## Explicit inversion by radial integrals

Use $L=r\partial_r$. The [Jeans relations](REPLAY.md) give $u_{b+1}=(L+2b+2)u_b/(2n-2b-1)$. Substitution into (3) gives
$$
 \Phi_n=\frac{(L+2)\prod_{j=1}^{n-1}(L+2j+3)}{(2n-1)!!}\,u_0 . \tag{4}
$$
For a proof let $P_{n,b}(L)$ be the polynomial taking $u_0$ to $u_b$ by this recurrence. Then $P_{n+1,b}+P_{n+1,b+1}=(L+2n+3)P_{n,b}/(2n+1)$ for $1\le b\le n$. Pascal's identity yields (4) starting from $P_{1,1}=L+2$.

On functions regular at the center invert each $L+c$ by
$$
 R_c g(r)=\int_0^1 t^{c-1}g(rt)\,dt,\qquad c>0 .
$$
This excludes the homogeneous solution proportional to $r^{-c}$. The inverses commute. Taking the ratio of the moment polynomial to (4) and cancelling matched factors gives
$$
 u_0=(2n-1)!!\,R_2\prod_{j=1}^{n-1}R_{2j+3}\,\Phi_n,
$$
$$
 u_b=(2n-2b-1)!!
     \prod_{j=1}^{b-1}(I-R_{2j+3})
     \prod_{j=b}^{n-1}R_{2j+3}\,\Phi_n,\qquad 1\le b\le n.
$$
Use $(-1)!!=1$. These expressions avoid spatial differentiation of the measurements. From $\|R_c\|_\infty=1/c$ it follows that $\|u_0\|_\infty\le3\|\Phi_n\|_\infty/[2(2n+1)]$. For $b\ge1$ a common bound relative to $\|\Phi_n\|_\infty$ is $\prod_{j=1}^{n-1}(1+1/(2j+3))=O(\sqrt n)$ since the remaining denominator factors dominate $(2n-2b-1)!!$. This bounds only the radial inversion with calibrated inputs and exactly matched lower moments. Estimation of high **time** derivatives, normalization in (3), and errors propagated from lower orders are separate problems.

Starting at $n=2$, equal tidal derivatives force $\Phi_n=0$ at each successive step and hence equality of all moments at that order. If the hypothesis holds for every order, the velocity measures agree pointwise in radius. The weighted velocity measure is the pushforward of $f W d^3p$ under $p\mapsto p/W$, supported on the closed unit ball. Polynomials are dense in continuous functions there and all odd moments vanish. The velocity map is injective for unit-mass particles. This argument uses determinacy on a compact set, without analytic continuation in time.

It is essential to specify the initial deformation in matter and measure throughout the core. The proof does not imply that a vacuum detector can perform this reconstruction. [The range calculation](RANGE.md) characterizes which calibrated profiles can occur up to amplitude. [Symbolic tests](check_higher.py) check the hierarchy, the trace projection and the integral inversion formulas.
