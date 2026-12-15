# A signed test for timelike boundary data

The [local construction](../scalar/BULK.md) extends wall data a short distance into an analytic vacuum. To study what an incoming gravitational field can prepare, a different problem matters. One needs bulk initial data and time evolution consistent with a moving, gravitating boundary. A useful preliminary check is whether the induced boundary geometry satisfies the sign requirement in a recent vacuum evolution theorem.

## Normal convention and pressure threshold

[An and Anderson, version of 9 December 2026](https://arxiv.org/pdf/2505.07128v3), pp. 3–4, use the **outward** second fundamental form $A$ and its trace $H_C$. In their convexity assumption $(*)$ the Brown–York form $B=H_C q-A$ must give a Lorentz metric $\zeta=q B^{-1} q$ on the timelike boundary. Here $q$ is the induced metric with signature $(-,+,+,+)$. Time slices must be spacelike for both metrics, with their future $q$-unit normal timelike for $\zeta$. The sign of $B$ matters in their estimate.

Keep a single copy of the bulk at the reflection-symmetric receiver. Our $K$ points **into** that copy, so $A=-K$ and $H_C=-k$. From the [junction law](../scalar/BULK.md), with $T$ the matter stress excluding tension, $S_{ab}=-q_{ab}+T_{ab}$ and $S=q^{ab}S_{ab}$,
$$
 K_{ab}=-3 S_{ab}+S q_{ab},\quad k=S,\quad
 \boxed{B_{ab}=K_{ab}-k q_{ab}=3(q_{ab}-T_{ab}).}
$$
In particular a pure tension wall gives $+3q$. No reference subtraction or counterterm enters this definition of $B$.

In a $q$-orthonormal frame with time axis the slice normal write $T_{00}=e$, $T_{0i}=-j_i$ and $T_{ij}=P_{ij}$. Then
$$
 \frac{B}{3}=\begin{pmatrix}-m&j^t\\j&D\end{pmatrix},
 \qquad m=1+e,\qquad D=I-P.
$$
The pointwise part of $(*)$ on this slicing holds **if and only if** $m>0$ and $D$ is positive definite. For $m>0$ set $C=D+jj^t/m$. Completing the square gives Lorentz signature precisely when $C>0$. The spatial block of $3\zeta$ is then $C^{-1}$ and its time-time entry is $-1/m+j^t C^{-1}j/m^2$. That entry is negative exactly when $D=C-jj^t/m>0$, by congruence with $C^{-1/2}$. Conversely spacelikeness of the slice for $\zeta$ already requires $\zeta^{00}=-3m<0$. A nonzero energy flux is allowed.

For the [post-shoulder matter](../memory/NONLINEAR.md) on a slice initially at rest, let $u=\mathcal D\phi$, $w=|D_{\rm space}\phi|^2$, and $R>0$ denote the radiation-like density. The eigenvalues are
$$
 e=V+R+\tfrac12(u^2+w),\quad
 P_\perp=-V+R/3+\tfrac12(u^2-w),\quad P_\parallel=P_\perp+w .
$$
Here parallel refers to the field gradient. At zero gradient the pressures coincide. The test is $P_\parallel<1$ in tension units, since $V\ge0$. In particular $e<1$ suffices as $e-P_\parallel=2V+2R/3>0$. Strict inequalities on a compact initial sphere persist on nearby slices of any smooth local extension with a smoothly continued time coordinate. This checks a local condition. It does not construct a common global time function or initial bulk geometry.

## Cone of the auxiliary boundary equation

An and Anderson use $B^{ab}\nabla_a\nabla_b$ with both indices raised by $q$ as the principal part of an equation for a boundary metric variation (p. 23, Lemma 3.2). For wave covector $(-v,\hat n)$ with unit spatial part define $d=\hat n\cdot D_{\rm space}\phi$, $P_n=P_\perp+d^2$, $j_n=-u d$. The symbol divided by three is
$$
 Q(v)=-(1+e)v^2+2j_n v+1-P_n .
$$
With $P_\parallel<1$, $Q(0)>0$. At the metric light speeds
$$
 Q(\pm1)=-4R/3-(u\pm d)^2<0.
$$
Thus the two roots lie strictly between $-1$ and $1$, one on each side of zero. For $e<1$, $|j_n|\le e$, $P_n\le e$ give the stronger directional lower bound
$$
 Q(v)\ge(1+|v|)[1-e-(1+e)|v|],\qquad
 \frac{1-e}{1+e}\le|v_\pm|<1.
$$
For example if $e<0.016$ the magnitudes exceed $0.9685$, separated from the radiation sound speed $1/\sqrt3$. In the isotropic, zero-flux case $v_\pm^2=(1-p)/(1+e)$. A large positive radiation density alone can violate the signed test even with positive null energy. Taking $R=3$, $V=u=w=0$ gives zero spatial block and a singular form. The [checker](check_boundary.py) tests the signs, block factorization, principal symbol and bounds.

These roots describe an auxiliary equation in the **prescribed metric** formulation. They do not identify a propagating degree of freedom of the coupled shell. An and Anderson's Theorem 1.1 addresses nearby compatible vacuum Cauchy and Dirichlet data. The authors explicitly allow other dimensions and a cosmological constant, but leave matter coupling outside the theorem. Here the induced metric must itself be found and its normal derivative must obey the stress law. Passing $(*)$ leaves the dynamical boundary equations, corner data and any restriction on incoming radiation to be solved together.
