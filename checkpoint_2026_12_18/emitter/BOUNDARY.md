# Does the matter model stay regular at the cloud edge?

**For the stationary circular stress, a smooth edge permits linear uniqueness mode by mode, but a natural stability estimate fails at high angular frequency.** This distinction matters if the model is to evolve small errors in the preparation. The counterexample below uses the static part of the cloud alone. It does not require a switch or any active oscillators.

Work on the prescribed AdS background at leading matter order. Suppress the common positive mass multiplier. Near both edges assume the switch and oscillator sector vanish on an open collar. There the five scalars equal the spacetime labels in the reference solution. In the static orthonormal frame use
$$
 f=1+r^2,\quad z=\arctan r,\quad
 g=f(-dT^2+dz^2+\sin^2 z\,d\Omega_3^2),\qquad
 D=\rho\,{\rm diag}(1,0,p,p,p),\quad p=\frac{\sin^2 z}{3}.
$$
This is the [stationary stress](../../checkpoint_2026_12_15/incident/SOURCE.md) with zero radial pressure. The label metric and potential in the collar are
$$
 K=D+\rho c g,\qquad V=-\tfrac12({\rm tr}_g D+3\rho c),
 \qquad c=1/(8f).
$$
Here $\rho$ is smooth, positive inside and flat at the boundary of its support. Write
$K=\rho\,{\rm diag}(k_0,\ldots,k_4)$ in this frame, so
$k_0=1-c,\ k_1=c,\ k_2=k_3=k_4=p+c$.
All $k_a$ stay strictly positive on a closed finite annular collar. The factor $\rho$ vanishes. The unnormalized field equations for the reference solution extend smoothly across this edge. Dividing by $\rho$ there is invalid.

## A regular sigma model cannot replace the taper directly

Consider any smooth map with Lagrangian
$-K_{AB}(\phi)\partial\phi^A\cdot\partial\phi^B/2 - V(\phi)$,
with smooth positive definite $K$ through the vacuum values, smooth $V$ and no other sector in this collar. Suppose the stress vanishes on the open exterior $r>R$ for an open time interval. For every null $l$,
$$
 T(l,l)=K(d\phi(l),d\phi(l)).
$$
Null vectors span the tangent space. Thus $\phi$ is locally constant outside and the equations require $dV=0$ at that constant. This argument already excludes an invertible map there.

Even allowing the differential to collapse does not produce a fixed outer edge. Subtract the constant in a target chart. The resulting vector $w$ satisfies $\Box_g w=A^a\partial_a w+B w$ locally, with smooth bounded matrix coefficients for a smooth solution. This follows by factoring a derivative out of the quadratic connection term and using the mean value formula for the potential force. The exterior side of $r=R$ is strongly pseudoconvex. For a nonzero tangent null vector $v$,
$$
 \nabla^2 r(v,v)=
 \left(-ff'/2+f^2/r\right)(v^T)^2
 =\frac{f}{r}(v^T)^2>0 ,
$$
where the prime here denotes $d/dr$. For symbol $g^{ab}\xi_a\xi_b$ the second Hamilton derivative of $r$ is four times this Hessian with $v=g^{-1}\xi$.

Apply [Hörmander's local continuation theorem as given by Laurent and Léautaud](https://arxiv.org/abs/2307.02155), Definition 2.1, Theorem 2.2 and §2.3.3. The scalar Carleman estimate there applies to each component with the same weight. Summing absorbs the bounded first and zeroth order couplings at large parameter. Hence $w$ vanishes in a neighborhood across the surface. This contradicts a stationary density positive arbitrarily close to $R$ inside. The result concerns a regular sigma model on **both** sides of a fixed cylinder. It leaves moving supports, extra stresses and singular material laws open.

## A weighted estimate without differentiating the taper

Linearize the collar where the oscillator data and their coupling vanish. Use the inverse map $y(X)$, with $X$ the five material labels and $u$ the displacement, for instance $y(X)=\exp_X u(X)$ using the background connection. To first order $u$ is minus the Eulerian field variation. The exact density in a local chart is
$$
 \sqrt{-\det g(y)}\,\det(Dy)
 \left[-\tfrac12 K_{AB}(X)[(Dy)^{-1}]^A{}_a
 [(Dy)^{-1}]^B{}_b g^{ab}(y)-V(X)\right].
$$
Use orientation-preserving variations about the identity. Both $K$ and $V$ carry the factor $\rho(X)$. This puts **all** derivatives of the displacement inside that weight and avoids estimating $\rho'/\rho$ in the energy identity.

At a point put $B^a{}_b=e_b u^a$ in the static orthonormal frame, with $e_1$ radial, $\epsilon=(-1,1,1,1,1)$. Frame derivatives only contribute lower order terms. The part of the quadratic density containing two first derivatives, divided by $\rho\sqrt{-\det g}$, is
$$
 L_2^{\rm pr}(B)=
 -\tfrac12\sum_{a,b} k_a\epsilon_b(B^a{}_b)^2+
 \sum_{a<b}(\epsilon_a k_a+\epsilon_b k_b-c)
 (B^a{}_a B^b{}_b-B^a{}_b B^b{}_a).                 \tag{1}
$$
Indeed the background scalar Lagrangian is $-\rho c$. Expand the determinant to second order and the inverse as $I-B+B^2$. The second sum consists of minors, so its second derivatives cancel in the principal equations. It still contributes when derivatives hit $\rho$.

Resolve the displacement into finite-dimensional $SO(4)$ harmonic sectors on the three-sphere, including tangential vector components. Rotational invariance keeps these sectors separate. On each fixed sector, integrate over the angles and use real coefficient vector $u$. With dot and prime now denoting $T$ and $z$ derivatives, the full quadratic action density has the form
$$
 L=\rho\left[\tfrac12(\dot u^t H\dot u-u'^t H u')
 +\dot u^t J u'+\dot u^t P u+u'^t Q u+\tfrac12 u^t R u\right].
$$
The superscript $t$ is transpose. The matrices depend smoothly on $z$ up to the endpoint, $H$ is uniformly positive definite, $R$ symmetric and $J$ skew. Equal optical speeds give the same $H$ in both squares. The time-radial minor in (1) gives the skew term. All angular derivatives are bounded matrices for this fixed sector.

Let $v=u'-H^{-1}Q u$. Add $\Lambda\rho |u|^2/2$ to the time translation energy $\dot u^t L_{\dot u}-L$ and choose $\Lambda$ large enough that $\Lambda I-R-Q^t H^{-1}Q\ge I$. The resulting energy and flux obey
$$
 \begin{aligned}
 E&=\tfrac{\rho}{2}
 [\dot u^t H\dot u+v^t H v+u^t(\Lambda I-R-Q^t H^{-1}Q)u],\\
 F&=\dot u^t L_{u'}=-\rho\dot u^t H v,\qquad |F|\le E,\\
 \partial_T E+\partial_z F&=\Lambda\rho\dot u^t u\le C_\Lambda E .
 \end{aligned}                                                   \tag{2}
$$
The last line uses the homogeneous linearized equations. For smooth displacements with bounded first derivatives the flux at the vacuum edge vanishes. Integrate (2) on an interval ending at that edge, moving its interior endpoint toward the edge at unit optical speed. The moving boundary contributes at most zero. Grönwall gives uniqueness from zero initial differences throughout this shrinking collar. The same proof works with a fixed interior endpoint and zero difference of the displacement trace there. Completeness of the harmonics gives uniqueness for smooth solutions of this linear collar problem wherever $\rho>0$. Labels in the empty exterior are undetermined. This argument assumes solutions exist and supplies no estimate uniform in angular degree.

## A stability test that fails for every smooth outer taper in this family

Take a closed terminal collar $[z_0,z_+]$ of the circular cloud. Assume $\rho$ positive for $z<z_+$ and smoothly extended by zero outside. Write $\mathcal P$ for the linearized Euler–Lagrange operator divided by $\rho\sqrt{-\det g}$ on the positive region. Define $\|\cdot\|_\rho$ by the spatial measure $\rho\,dz\,d\Omega_3$ with ordinary squared frame components. Smooth positive metric factors here give equivalent norms. Set
$$
 \mathcal N(u,T)=\|(u,\dot u,u',\nabla_\Omega u)(T)\|_\rho .
$$
For every fixed $T_*>0$ there is **no** frequency-independent constant bounding
$$
 \mathcal N(u,T_*)\ \le\ C_*\left[\mathcal N(u,0)+
 \int_0^{T_*}\|\mathcal P u(T)\|_\rho\,dT\right]                 \tag{3}
$$
for all smooth tests supported spatially inside this collar. We construct growing approximate solutions. The key step is to cancel the entire coefficient of $\rho'/\rho$ before taking the large frequency limit.

### The radial equation for the tests

Use a real normalized spherical harmonic $Y$ of degree $\ell\ge1$, $n=\sqrt{\ell(\ell+2)}$, and the normalized tangent field $G=-\nabla_\Omega Y/n$. Thus $\operatorname{div}_\Omega G=nY$. In frame components use
$$
 u=e^{n\sigma T}(U^0(z)Y,U^1(z)Y,U^2(z)G),\qquad
 d=1/\sin z,\quad \sigma=1/\sqrt{3},\quad
 \lambda=\sqrt{\sigma^2+d^2}.
$$
This scalar sector is invariant. Angular gradients and divergence exchange the two harmonics, and the rough Laplacian on $G$ gives $-(n^2-2)G$ by the Ricci identity on the unit three-sphere. The coefficients are spherically symmetric and use only metric contractions.

Impose **zero radial variational momentum**, $L_{u'}=0$, throughout this interval for the test. This auxiliary ordinary differential equation is used solely to construct test functions. After removing the common exponential and positive geometric factors, the radial column of $\partial_B L_2^{\rm pr}$ in (1) gives the three rows
$$
 -k_0((U^0)'-n\sigma U^1),\qquad
 -c(U^1)'-k_0 n\sigma U^0+k_2 n d U^2,\qquad
 -k_2((U^2)'-n d U^1).
$$
In particular the $n d U^2$ term comes from the angular divergence and $-n d U^1$ inside the third bracket from the angular gradient. All frame corrections and terms with fewer derivatives in the radial momentum are bounded matrices multiplying $U$. The exact condition therefore reads
$$
 U'=n A U+B_0 U,\qquad
 A=\begin{pmatrix}
 0&\sigma&0\\
 -k_0\sigma/c&0&k_2 d/c\\
 0&d&0
 \end{pmatrix},                                                \tag{4}
$$
with $B_0$ smooth up to the edge independently of $n$ and $\rho$. The nonzero eigenvalues of $A$ have square
$$
 (k_2 d^2-k_0\sigma^2)/c=\lambda^2+(p d^2-\sigma^2)/c=\lambda^2 .
$$
The last equality uses the **specific stationary pressure** $p=\sin^2 z/3$. The three eigenvalues $\lambda,0,-\lambda$ are uniformly separated, and the positive branch also solves the wave relation $-\sigma^2+\lambda^2-d^2=0$.

### Growth and residual

Use a smooth real eigenbasis of $A$ on the interval. In that basis the system is $v'=[n\,{\rm diag}(\lambda,0,-\lambda)+B_1]v$ with $B_1$ uniformly bounded and smooth. Start at $z_0$ in the positive branch. Write $v=(a,b)$ for its first and remaining components. Then $|b|/a\le C/n$ and $a>0$ throughout for large $n$. Indeed while $a>0$ and $w=|b|/a\le1$, its upper derivative obeys
$$
 D^+ w\le -n\lambda w + C_1(1+w)^2 .
$$
The barrier $C/n$ with $C>4 C_1/\min\lambda$ closes this estimate, and $a'/a=n\lambda+O(1)$ keeps $a$ positive. Normalize at $z_+$ so that $a(z_+)=1$. It follows that
$$
 |U(z)|\asymp \exp\left(-n\int_z^{z_+}\lambda(w)\,dw\right),\qquad
 U'=n\lambda U+O(|U|),\quad
 U''=n^2\lambda^2 U+O(n|U|).
$$
The last identity follows by differentiating (4) itself.

In the equations the entire term containing $\rho'/\rho$ is proportional to $L_{u'}/\rho$ and vanishes. The remaining operator is the one for the same quadratic density with constant weight. By (1) its second derivatives are diagonal waves. In the normalized scalar sector they act, up to smooth bounded prefactors, as
$$
 U''-n^2(\sigma^2+d^2)U .
$$
All derivatives on geometric coefficients and all lower terms contribute at most $O(|U'|+(1+n)|U|)$. Hence after removing the exponential in time the residual is bounded by $C n |U|$ in angular square norm at each radius.

Multiply by a fixed smooth radial cutoff vanishing near $z_0$ and equal to one towards $z_+$. Where this cutoff varies the density is uniformly positive. Its error is exponentially small in weighted norm relative to the test, by comparing with any fixed interval strictly farther out with positive density. Call the cut tests $u_n$. We obtain
$$
 \|\mathcal P u_n(T)\|_\rho\le C n e^{n\sigma T}\|u_n(0)\|_\rho,
 \qquad \mathcal N(u_n,T)\asymp n e^{n\sigma T}\|u_n(0)\|_\rho .
$$

For each fixed $n$ these are limits of tests compactly supported in the positive collar in all norms of (3). To see this, also cut off on $\varepsilon\le z_+-z\le 2\varepsilon$ and let $\varepsilon$ tend to zero. The only potentially singular cutoff error needs control of $|\rho'|^2/\rho$. For $M=\sup_{|w-z|\le\varepsilon}|\rho''(w)|$, Taylor's formula towards decreasing density gives
$|\rho'|\le \rho/h+Mh/2$ for $0<h\le\varepsilon$ by nonnegativity. Taking $h=\min(\varepsilon,\sqrt{2\rho/M})$ (use $\varepsilon$ if $M=0$) gives
$$
 |\rho'|^2/\rho\le 2M+4\rho/\varepsilon^2.
$$
Both terms vanish faster than any power uniformly on this layer by flatness. They dominate the polynomial cost of differentiating the cutoff. Thus (3) would imply
$n e^{n\sigma T_*}\le C(n+e^{n\sigma T_*})$, impossible as $n$ grows.

Quantitatively, any constant in (3) for degree $\ell$ alone must grow at least as fast as $\sqrt{\ell(\ell+2)}$ at fixed $T_*>0$. This is compatible with (2), whose energy depends on the degree. The exponent $n/\sqrt{3}$ belongs to the growing **tests** in optical time. The argument supplies neither an exact unstable eigenmode nor a nonlinear evolution theorem. Changing the edge pressure changes (4) and calls for a separate test.

[Symbolic checks](check_boundary.py) verify the convexity sign, the action expansion, the direct scalar equations' density terms, the energy and flux identities and the wave and radial momentum conditions. The analytic estimates above supply the limiting argument.

## Existence in the energy space on a fixed collar

The following result applies in two settings.

* Keep a **single harmonic sector** of the circular collar and use the shifted energy (2). Constants can depend on the sector.
* Keep **all angular frequencies** on either smaller [collar with tension](TENSION.md). Use the positive spatial Hessian proved there. Constants can depend on the chosen collar and material.

Fix the background geometry and impose zero displacement at the artificial endpoint inside the cloud. Use the stationary linearized equations on this isolated collar. Let $\mathcal H=L^2_\rho$ and let $\mathcal V$ be the completion of smooth fields vanishing near the artificial endpoint in the norm
$$
 \|u\|_{\mathcal V}=\|(u,u',\nabla_\Omega u)\|_\rho .
$$
Smooth fields up to the vacuum edge may be used. Cutting them off at that edge costs vanishing norm by flatness of $\rho$, so there is no imposed vacuum trace. The embedding $\mathcal V\subset\mathcal H$ is dense and continuous. Derivatives are closable since convergence in the weighted norms implies ordinary local convergence away from the two ends.

Write the spatially integrated quadratic Lagrangian as
$$
 \tfrac12 m(\dot u,\dot u)+b(u,\dot u)-\tfrac12 a_0(u,u).
$$
The mass form $m$ is bounded, symmetric and coercive on $\mathcal H$. The mixed form $b$ is bounded on $\mathcal V\times\mathcal H$. The spatial form $a_0$ is symmetric and bounded on $\mathcal V$. In the two cases specified above,
$a=a_0+\Lambda\langle\cdot,\cdot\rangle_{\mathcal H}$ is coercive on $\mathcal V$ for a sufficiently large $\Lambda$. Denote by $M,A,B$ the operators of $m,a$ and the skew form $b(v,w)-b(w,v)$ respectively, using $\mathcal H\subset\mathcal V^*$ by the weighted inner product. The shifted equation is $M\ddot u+B\dot u+Au=0$.

On $\mathcal V\times\mathcal H$ with squared norm $a(u,u)+m(v,v)$ define
$$
 \mathcal G(u,v)=(v,-M^{-1}(Au+Bv)),\qquad
 D(\mathcal G)=\{(u,v)\in\mathcal V^2: Au+Bv\in\mathcal H\}.
$$
It is skew-symmetric. For either $s=\pm1$, solving $(I-s\mathcal G)(u,v)=(f_1,f_2)$ reduces to
$$
 (M+A+s B)u=Mf_1+s Mf_2+s Bf_1,\qquad v=s(u-f_1).
$$
The left form remains coercive because $B$ is skew. Lax–Milgram gives $u\in\mathcal V$, and the second resolvent row puts $Au+Bv$ in $\mathcal H$. Both ranges are therefore the full energy space. This also gives a dense domain, since a vector orthogonal to the domain can be written $(I-\mathcal G)y$ and pairing with $y$ forces $y=0$. The skew-adjoint generator criterion gives a strongly continuous group of isometries for the shifted problem.

Restoring the omitted term adds the bounded operator $(u,v)\mapsto(0,\Lambda M^{-1}u)$. Variation of constants yields a unique energy evolution for any initial pair and force in $L^1_T\mathcal H$ over a finite interval. In the weak equation read $B\dot u$ as $\partial_T(Bu)$. Uniqueness in $C_T\mathcal V\cap C^1_T\mathcal H$ also follows by mollifying a homogeneous difference in time on interior subintervals, using the energy identity for the mollification and passing to the endpoints by continuity.

This gives a linear initial-boundary value problem in a specified weighted space. To use it for the whole annulus one must remove the artificial endpoint conditions.

## Joining the repaired collars to the active material at linear order

On the prescribed metric there is a way to remove the artificial endpoint conditions. Use the [repaired edges](TENSION.md) and [interior linear theory](PRINCIPAL.md) under the hypotheses stated there. Arrange positive-width overlaps **inside** the coercive collars but away from vacuum, with **no oscillators or readout coupling** there. The physical oscillator region lies wholly inside the central patch, separated from the overlaps by inactive margins. The perturbation of the labels is $-u$ at first order. On each overlap the two descriptions give the same linear sigma equations after smooth bounded changes of frame and normalization of the force.

Take scalar data in the weighted first-derivative space above across the annulus, velocities in $L^2_\rho$ and oscillator data in the interior energy space. Use compatible scalar gradients in the first-order reduction. In particular, when multiplying initial displacements by a cutoff, take the gradient of the product. Work with the scalar equations in second-order form, and the bank equations in first-order form. Allow a volume force in $L^1_T L^2_\rho$ on the scalar equations. On compact interior subregions this gives a spatially square-integrable source in the velocity evolution, integrable in time. Let $P$ denote this combined system, with force normalized as in (3) near the edges.

Use three patches. The end problems use the groups just constructed. Extend the central equations onto a closed spatial manifold $S^1\times S^3$ beyond the overlaps. In the margins the five scalar principal parts can be normalized to the common wave $-\partial_T^2+\partial_z^2+\csc^2 z\,\Delta_{S^3}$ in Cartesian field components. Continue the positive angular coefficient smoothly around the added interval and interpolate the bounded lower coefficients there. Only the linear equations need extension. For this auxiliary evolution the physical bank can be padded outside its region by uncoupled oscillators with zero data since the linearized internal evolution has no spatial transport at the static background. Extend the lapse there smoothly and positively. Each local zero-data solution operator $G_i$ bounds the energy norm at $t$ by a constant times the time integral of the force norm up to $t$ on a fixed finite interval.

Choose a radial partition of unity $\chi_i$ and slightly wider cutoffs $\psi_i=1$ on $\operatorname{supp}\chi_i$. Derivatives of all cutoffs are supported in the overlaps. The central cutoffs equal one on the whole oscillator region. Set $G F=\sum_i\psi_i G_i(\chi_i F)$, extending after cutoff by zero across artificial endpoints. There is no external force on the bank equations. Writing only the scalar rows gives
$$
 P G F=F+\mathcal R F,\qquad
 \mathcal R F=\sum_i[P,\psi_i]G_i(\chi_i F).
$$
The commutators involve at most first derivatives of the scalar perturbation in regular regions. Thus
$$
 \|\mathcal R F(t)\|_\rho\le C\int_0^t\|F(s)\|_\rho\,ds.
$$
The series $\sum_{j\ge0}(-\mathcal R)^j$ converges on $L^1_T L^2_\rho$ by the factorial bound $(C T)^j/j!$. Accordingly $G(I+\mathcal R)^{-1}$ solves the forced zero-data problem. For initial data first localize the displacements, velocities and oscillator data with the same partition, then sum the local homogeneous evolutions using the wider cutoffs. Their residual consists of the same commutators and can be removed by this zero-data solver. Conversely, localizing a homogeneous solution with zero data by $\chi_i$ gives local solutions forced only by commutators. Summing their energy bounds and applying Grönwall gives uniqueness.

This yields a finite-interval weighted energy evolution on the fixed annulus for the linearized material equations about the prepared state. Vacuum labels remain undetermined. The construction assumes the regular interior estimates, leaves gravitational feedback out and provides no smoothness or nonlinear free-boundary theorem.
