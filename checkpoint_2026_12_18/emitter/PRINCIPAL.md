# Can a disturbance of the emitter travel faster than light?

Assume a positive definite material matrix $M$ and independent spacelike labels. Where the comoving oscillators carry positive energy, one combination of the five fields travels at light speed and four travel more slowly. Oscillator data travel with the material. These are characteristic speeds in a local rest frame. The result covers the **finite bank** in an open set of states and the **linearized countable bank** about the smooth static-label preparation. It gives a finite-time bound on disturbances in the interior. The [edge calculation](BOUNDARY.md) treats the separate problem of a vanishing density. Long-time stability and gravitational backreaction remain open.

## Include the motion of each oscillator's support

Use the [emitter action](ACTION.md) with signature $(-++++)$, a prescribed smooth metric and the interior of an occupied region. Suppress a common positive action multiplier. Put $W_\mu^A=\partial_\mu X^A$ for the clock and four labels, $A=0,\ldots,4$. Capital $I,J$ run from 1 through 4. Assume $B_s=(g^{\mu\nu}W_\mu^I W_\nu^J)$ is positive definite. Let $u$ be the future unit vector orthogonal to these four gradients and $D=u^\mu\nabla_\mu$. The reference label volume form gives
$$
 b=\sqrt{\det\gamma_0(X)\det B_s},\qquad \nabla_\mu(bu^\mu)=0 .
$$
Indeed the dual of the pullback of that form is the conserved current, up to orientation. At the identity in the prescribed static metric $b=1$.

Represent each oscillator by its value $q_j$ on the line through the spacetime point. Collect the proper frequencies in a diagonal matrix $\Omega(X^I)$ and put $p=Dq$. The action density per proper spacetime volume is
$$
 \mathcal L=L_\sigma+\tfrac b2(|Dq|^2-|\Omega q|^2),\qquad
 L_\sigma=-\tfrac12 M_{AB}B^{AB}-V+\tfrac12 Z_{AB}g_0^{AB}(X^I),
 \qquad M=K+Z .
$$
This uses the proper-time action with reference measure $\sqrt{\det\gamma_0}\,d^4X$. Equivalently integrate along lines in flow coordinates, where $bu$ transports that measure. Define $F=\partial_q L_\sigma$ at fixed $X,W$. Then
$$
 Dq=p,\qquad Dp=-\Omega^2 q+F/b,\qquad
 E=\tfrac12(|p|^2+|\Omega q|^2),\qquad bDE=p\cdot F .
$$
Here $D\Omega=0$. At the target $B^{AB}=g_0^{AB}$ gives $F=0$. The bank stress is $bE u_\mu u_\nu$, since varying the proper time of a line at fixed label and fixed history gives $-E\,\delta ds$ in the action.

For a finite bank define $Y_I^\mu=(B_s^{-1})_{IJ}\nabla^\mu X^J$, $Y_0^\mu=0$ and
$$
 \mathcal E_A=\nabla_\mu(M_{AB}\nabla^\mu X^B)+\partial_{X^A}L_\sigma ,
$$
where the partial derivative holds $W,q$ fixed. The clock equation is $\mathcal E_0=0$. The spatial equations, after using the oscillator equations, are
$$
 \mathcal E_I+bE Y_I^\nu a_\nu+F\cdot Y_I^\nu\partial_\nu q=0,
 \qquad a^\nu=Du^\nu .
$$
To see this, the stress divergence of the sigma part is $\mathcal E_A W_\nu^A+F\cdot\partial_\nu q$. The bank contributes $bE a_\nu+u_\nu p\cdot F$. Their sum, by the scalar action identity for stress divergence, is the sum of field equations times gradients. With the clock and bank equations imposed, only the four independent label gradients remain. Projection by $Y_I$ gives their coefficients. In particular $Y_I^\nu u_\nu=0$. The transverse force on a stationary bank in a nonconstant lapse is included.

Differentiating $DX^I=0$ gives $a^\nu W_\nu^I=-u^\mu u^\nu\nabla_\mu W_\nu^I$. The derivative terms in the resulting first-order equations for $W,q,p$ from the five $X$ equations are
$$
 (M_{AB}g^{\mu\nu}-R_{AB}u^\mu u^\nu)\nabla_\mu W_\nu^B
 +C_{Aj}^\mu\partial_\mu q_j,\qquad
 R_{IJ}=bE(B_s^{-1})_{IJ},\quad R_{0A}=R_{A0}=0,
$$
$$
 C_{Aj}^\mu=(\partial_{q_j} Z_{AB})\nabla^\mu X^B+Y_A^\mu F_j .
$$
In this reduction replace $\partial X$ by $W$ also when differentiating the constitutive coefficients. The component of $\partial q$ along $u$ can be replaced by $p$. The spatial derivatives of $q$ must be retained. There is no derivative of $p$ in these five equations.

## Independent kinetic check

Freeze a rest frame. Let $J_{Ii}=W_i^I$ be the spatial gradient matrix. Vary the gradients by $\epsilon a^I k_\mu$ for the labels and $\epsilon\beta_j k_\mu$ for the oscillators. Write $d=J^{-1}a$, $s=1+\epsilon\,\mathbf k\cdot d$ and $r=\sqrt{s^2-\epsilon^2 k_0^2 |d|^2}$. The determinant lemma and orthogonality give
$$
 b(\epsilon)=b r,\qquad
 u(\epsilon)=(s,-\epsilon k_0d)/r,\qquad
 D_\epsilon q(\epsilon)=[sp+\epsilon k_0(\beta-d\cdot\nabla q)]/r .
$$
The bank density's second derivative at zero is exactly
$$
 b k_0^2\big[|\beta-d\cdot\nabla q|^2+E|d|^2\big].
$$
The first square is the change at fixed material label. The second adds inertia $R$ to the five-field kinetic matrix and no spatial stiffness. For pure temporal $k$, adding the sigma term gives a strictly positive velocity Hessian when $M>0$ and $b>0$, even with spatially varying phases.

## A symmetrizer that includes the gradient coupling

Impose $u^\mu(\partial_\mu W_\nu^A-\partial_\nu W_\mu^A)=0$ and $DX^A=u^\mu W_\mu^A$ in the first-order reduction. Initial data must have $W^A=dX^A$. The curl $dW^A$ has vanishing Lie derivative along $u$ by Cartan's identity. The same holds for $dX^A-W^A$ so the constraints propagate.

At a point use a rest frame of spatial axes $i=1,\ldots,4$ and unit time direction $u$. Denote the time and spatial components of a variation of $W$ in that fixed frame by $P,H_i$, respectively. Write $\xi=\delta X$, $w=\delta q$, $v=\delta p$, $A=M+R$ and $C_i$ for the spatial components of $C$. With coefficients frozen the derivative terms give
$$
 A\partial_0P=\sum_i (M\partial_i H_i+C_i\partial_i w),\qquad
 \partial_0 H_i=\partial_i P,\qquad
 \partial_0(\xi,w,v)=0 .
$$
These equations display the principal part only. A direct estimate with $H_i$ would require spatial derivatives of the bank data beyond their natural energy. Use instead
$$
 Q_i=H_i+M^{-1}C_i w .
$$
Now $A\partial_0P=\sum_i M\partial_i Q_i$ and $M\partial_0Q_i=M\partial_i P$ at principal order. For a finite bank this is a pointwise change of basis on variations. Even when the frame depends on the state, it symmetrizes the original evolution matrices by pulling back the positive quadratic form
$$
 e=\tfrac12\left(P^t A P+\sum_i Q_i^t M Q_i+|\xi|^2+|\Omega w|^2+|v|^2\right).
$$
Use positive proper frequencies, or use unit weight for any zero frequency in a finite bank. In any unit spatial direction $l$, the normal flux up to sign is $P^tM\sum_i l_i Q_i$. Its absolute value is at most $e$ since $A\ge M$. Thus the symmetric time matrix stays positive on every spacelike slicing, with the time sign chosen as in the rest frame.

In the moving sector the squared speeds are the eigenvalues of $A^{-1/2}MA^{-1/2}$. They are between $m/(m+\|R\|)$ and 1 when $M\ge m\,{\bf 1}>0$. Equality at 1 requires a polarization in $\ker R$, precisely the clock direction if $E>0$. At $E=0$ all five are luminal. The remaining characteristics have zero rest speed, including transverse gradient variables of the reduction. This argument permits off-diagonal $M$ and repeated speeds.

At the identity choose orthonormal label components, so $R=\operatorname{diag}(0,E\,{\bf 1}_4)$. Write $M$ in clock and spatial blocks as
$$
 M=\begin{pmatrix} a & j^t \\ j & G\end{pmatrix}.
$$
For $E>0$ each slower polarization $(x,y)$ obeys $ax+j^ty=0$ by the clock row of $M(x,y)^t=c^2 A(x,y)^t$, with the polarization understood as a column. Thus
$$
 c_\alpha^2=\frac{\lambda_\alpha}{\lambda_\alpha+E},
 \qquad \lambda_\alpha\in\operatorname{spec}(G-jj^t/a).
$$
The Schur complement is positive. A flux that mixes the clock and labels affects the speeds even when the spatial block alone is unchanged. The index labels a field polarization, independent of the spatial direction of propagation.

For the [specified active region](ACTION.md), $M\ge(C/2){\bf 1}$ and $E=E_*\le C$. The five moving modes therefore obey
$$
 1/3\le c^2\le 1.
$$
Here $C$ is the scalar $\rho/(8f)$ in the action, distinct from the coupling matrices $C_i$. During a quiet interval with $Z=0$ the radial label polarization has squared speed $C/(C+E_*)=1/(1+\eta^2)$, equal to $1/2$ on the plateau. The three angular polarizations have squared speed $(C+\rho p_{\rm ang})/(C+\rho p_{\rm ang}+E_*)$ where $p_{\rm ang}=r^2/(3f)$. This uses the original support in the active region.

On compact subsets with smooth constitutive functions, spacelike independent labels and uniform positivity, this is a smooth symmetric hyperbolic reduction for a finite bank. The local Cauchy theorem applies to compatible initial data, for instance via Sobolev regularity $H^s$ of the reduced variables with $s>3$ in four spatial dimensions (T. Kato, *The Cauchy problem for quasi-linear symmetric hyperbolic systems*, 1975). The estimate is local, before loss of regularity or departure from this open set.

For a finite bank in a smooth interior the same principal calculation also applies conditionally to harmonic-reduced Einstein evolution. Introduce first metric derivatives as variables. The stress depends algebraically on $g,X,W,q,p$, and the Christoffel symbols in the material equations are algebraic in the reduced variables. Thus the coupled principal part is the direct sum of the metric wave block and the material block. This requires compatible initial data to describe an Einstein solution. It supplies neither a solution of the constraints nor a matching construction at the shell. The prescribed AdS target still uses the leading matter approximation.

## Countable frequencies at the prepared solution

Consider the linearized equations on an interior static patch during a finite time interval. Use a smooth spatial frame, static coordinate time $t=T$, $D=N^{-1}\partial_t$ on the background and frequencies $\omega_n=n\pi/(L N)$ for positive odd $n$. Include any finite additional smooth positive-frequency modes. Sufficient conditions on the patch follow.

- $N$ and $b$ are bounded away from zero and $M\ge m\,{\bf 1}>0$. The background geometry and constitutive coefficients are smooth and bounded there, with bounded derivatives as needed.
- The readout is linear in $q$ with smooth coefficients in $\ell^2$ including their first derivatives. For each fixed frame component a bounded smooth factor times $1/n$ works since $\sum_{n\ {\rm odd}>0} n^{-2}=\pi^2/8$.
- The prepared profiles have bounded $\ell^2$ norms of $\Omega^2\bar q,\ \Omega\bar p,\ \Omega\nabla_{\rm space}\bar q,\ \nabla_{\rm space}\bar p$. Smooth switching data with smooth periodic continuation and uniform bounds on all derivatives suffice. Repeated integration by parts gives decay faster than any power, even after division by $1/n$ and multiplication by fixed powers of $n$. Any energy padding must also be smooth.

Set $z=\Omega w$ on the background. The shift to $Q_i$ and its inverse are bounded in the norm of $e$. To see why an unbounded frequency does not invalidate the estimate, the bank variation obeys
$$
 D w=v-\delta u^\mu\partial_\mu\bar q,\qquad
 D v=-\Omega^2w-(\delta\Omega^2)\bar q
       -\delta u^\mu\partial_\mu\bar p+\delta F/b .
$$
Here $\delta u$ is algebraic in the variation of $W$, $\delta F$ is bounded in $\ell^2$ by the variations of $X,W$, and the variation of $\Omega^2$ brings at most a bounded factor times $\Omega^2$ times $|\xi|$. In $t$ the only unbounded internal block is the skew rotation $(z,v)\mapsto(N\Omega v,-N\Omega z)$. The derivative of the shift uses $D w$, which needs only $v$ and the prepared gradients. All other couplings, including derivatives of the shift coefficients and $\delta E$, are bounded in the energy norm.

The wave equations with variable symmetric coefficients give an $L^2$ evolution estimate by integration by parts. The rotation is unitary on $L^2_x(\ell^2\oplus\ell^2)$ and local in space. Iterating the integral equation about these uncoupled evolutions gives unique finite-time energy solutions with bounded couplings. Equivalently project **the reduced linear system** onto the first modes, retaining the prepared coefficients. Those projections commute with the rotations and converge strongly to the identity. The uniform bound and the integral equation give strong convergence for fixed finite-energy data on compact time intervals. The flux estimate on a cone passes to the limit. In a region with no incoming flux this gives $\int e(t)\le C_0 e^{C_1 t}\int e(0)$ with the spatial metric measure. The constants can depend on the preparation and the patch.

Cutting off the preparation itself can spoil the target stress. The convergence argument concerns perturbations about the specified smooth solution. It gives no nonlinear countable-bank theorem, no bound uniform at a vanishing material coefficient, and no guarantee against growth from lower-order terms.

[Reproduce the checks](check_principal.py) for the kinetic Hessian, mixed spatial term, symmetrizer and speed bounds. A direct variation in one spatial dimension also checks the transverse force sign with a varying label measure and frequency.
