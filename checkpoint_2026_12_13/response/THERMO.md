# What does a finite response cost?

There are two choices even for a single exponential response. Relaxing the physical coefficient and relaxing its value relative to the material density agree at fixed volume. They differ under compression. **Only the second has the simple reversible fluid construction below.** In the first, assigning energy to the response changes the pressure and even the acoustic speed.

These are effective closures. The energy coefficient is free. The construction provides no microscopic lower bound on the cost of a material controller.

## Two filters

Use the [guarded volume model](../../checkpoint_2026_12_12/autonomous/MODEL.md), with no heat exchange between baths. Dots denote material proper-time derivatives. Let $\theta=3H$ in homogeneous flow, $\dot n=-\theta n$, $M=n^{2/3}$, $X=x/M$, $d=D/M^2$ and $r=\rho/M^2$. Write $b=M h(\phi,d)$ for the target, $B$ for the actual coefficient and $\Delta=B-b$. Take $\tau>0$ and
$$
\dot B=-\Delta/\tau-\sigma\,2\theta B/3 .
$$

- $\sigma=0$ filters the physical coefficient, $\tau\dot B=b-B$.
- $\sigma=1$ filters $y=B/M$, with $\tau\dot y=h-y$.

Both use $B$ in the pair $(-Bu,Bx)$ in the store and scalar equations. For $\kappa=0$ the pair cancels in the work balance and the controller has no assigned energy. This alone places no cost on rapid changes of $B$.

## A positive energy and its consequences

For $\kappa>0$ assign the controller a mismatch energy per unit volume $Q=\kappa\Delta^2/2$ and zero entropy. Put $R=x^2/2+D+\rho$, $u=\dot\phi$, $C=2fj-f^2x-\lambda x$ and
$$
J=1-\kappa(\Delta/M) h_d,\qquad
p_Q=-Q-\tfrac23\kappa\Delta(b-\sigma B).
$$
Here $h_d$ and $h_\phi$ denote partial derivatives. Use the following closure on $J>0$.
$$
\begin{aligned}
e&=R+Q+u^2/2+V,\\
p&=R/3+p_Q+u^2/2-V,\\
\dot x+\tfrac23\theta x&=C-Bu,\\
\dot u+(\theta+\gamma)u+V'&=Bx+\kappa\Delta M h_\phi,\\
\dot D+\tfrac43\theta D&=\lambda x^2/J,\\
\dot\rho+\tfrac43\theta\rho&=(j-fx)^2+\gamma u^2+\kappa\Delta^2/\tau .
\end{aligned}
$$

Indeed,
$$
\dot Q+\theta(Q+p_Q)
=-\kappa\Delta^2/\tau-\kappa\Delta M(h_\phi u+h_d\dot d).
$$
Thus the extra scalar force cancels the field term. The $D$ term changes the coefficient of $M^2\dot d$ to $J$. The damping of $B$ deposits nonnegative heat in $\rho$. The result is $\dot e+\theta(e+p)=j^2$. In the shell equations use the full $e$ in the junction condition and $3(e+p)$ in the enthalpy term of $\dot H$. For $\sigma=0$, $3(Q+p_Q)=-2\kappa\Delta b$. For $\sigma=1$, $p_Q=Q/3$.

With the [two radiation bath assumptions](../../checkpoint_2026_12_12/autonomous/THERMO.md), the entropy production at positive temperatures is
$$
\nabla_\mu[(s_D+s_\rho)U^\mu]
=\frac{\lambda x^2}{J T_D}
+\frac{(j-fx)^2+\gamma u^2+\kappa\Delta^2/\tau}{T_\rho}\ge0 .
$$
At empty bath boundaries the comoving densities $d,r$ are nondecreasing. If $J$ reaches zero the chosen closure can become singular.

For the physical filter there is a direct cost for an excursion. If $B(0)=0$ and $B$ reaches a positive maximum $B_*$ during $[0,T]$, Cauchy–Schwarz and total variation give
$$
\int_0^T\kappa\Delta^2/\tau\,dt
=\kappa\tau\int_0^T\dot B^2dt
\ge \frac{\kappa\tau}{T}(2B_*-B(T))^2 .
$$
This is integrated local heat input. To bound the increment of $r$ multiply the right side by $\min_{[0,T]}M^{-2}$. A changing target supplies work through the coupled equations.

## Which filter admits the old reversible construction?

Apply the [single-current algebraic fluid test](../../checkpoint_2026_12_12/autonomous/SOURCES.md) at frozen material labels. Turn off writing, storage decay, friction and relaxation. With $\sigma=0$, $B$ is frozen. Subtract $Q$ from the proposed fluid energy. Its algebraic pressure $nQ_n-Q$ at fixed $B,\phi,d$ equals $p_Q$ and $-Q_\phi=\kappa\Delta M h_\phi$. The remaining $R$ would have to obey $nR_n-R=R/3$, hence $R=M^2 F(\phi,\text{labels})$. On a branch with $x\ne0$, $X^2/2=F-d-r$ fixes $X$ independently of $n$. But the required force $-M^2 F_\phi=B M X$ is impossible on an open density interval with fixed nonzero $B,X$. The physical filter is a phenomenological work balance outside that class. Derivative interactions or other stresses could change this conclusion.

For $\sigma=1$, keep $y,d,r$ and $A=X+\phi y$ as frozen labels. Now
$$
R+Q=M^2\left[\tfrac12(A-\phi y)^2+d+r+\tfrac\kappa2(y-h)^2\right].
$$
At fixed labels its pressure is $(R+Q)/3$ and its negative field derivative is exactly $Bx+\kappa\Delta M h_\phi$. Restoring sources requires $\dot A=C/M+\phi\dot y$ to preserve the $x$ equation.

For either filter at fixed $n$, $j=0$, $\kappa>0$ and positive temperatures the dissipative part has a symmetric positive semidefinite representation. In coordinates $(X,d,u,r,B)$ define
$$
w_1=(-1,X/J,0,0,0)^T,\quad w_2=(0,0,-1,u/M^2,0)^T,\quad
w_3=(0,0,0,-\kappa\Delta/M^2,1)^T .
$$
Each is perpendicular to $\nabla e$. Applying
$$
\frac{\lambda T_D J}{M^2} w_1 w_1^T+
\gamma T_\rho w_2 w_2^T+
\frac{T_\rho}{\kappa\tau} w_3 w_3^T
$$
to $\nabla(s_D+s_\rho)$ gives the storage decay, scalar friction, filter relaxation and the three associated heating terms. This construction concerns local rates only.

## A sound-speed constraint

Assume one perfect material stress with energy $E=R+Q$, pressure $P=R/3+p_Q$, and the [prescribed metric and momentum transfer](../../checkpoint_2026_12_12/autonomous/SPATIAL.md) with scalar force $Bx+\kappa\Delta M h_\phi-\gamma u$. At principal order $X,d,r,B/M^\sigma$ are transported. Use first-order scalar variables, so derivatives of $\phi$ in the pressure gradient are lower order. The scalar retains unit speed. In the local rest frame the longitudinal principal equations for density and velocity are
$$
\partial_t\delta n+n\,\partial_i v^i=0,\qquad
(E+P)\partial_t v_i+\partial_i\delta P=0.
$$
For a nonzero acoustic speed the transported variables are fixed in this symbol. Then $c_s^2=nP_n/(E+P)$ at fixed $X,d,r,B/M^\sigma,\phi$. For $\sigma=1$ this is $1/3$ at $E>0$. For $\sigma=0$,
$$
c_s^2=\frac{4R+2\kappa\Delta b+4\kappa b^2}{12R-6\kappa\Delta b}
=\frac13+\frac{4\kappa B b}{12R-6\kappa\Delta b}.
$$
For $R>0$, $B,b\ge0$ the numerator is positive. The necessary and sufficient condition for positive enthalpy and $c_s^2\le1$ is
$$
R\ge\kappa(B b-b^2/2).
$$
On a smooth branch with $E+P>0$ and $\Pi=nP_n>0$, pressure can replace density locally. For $Y=(X,d,r,B/M^\sigma)$ the positive quadratic form
$$
(\delta P)^2/\Pi + (E+P)|v|^2+|\delta Y|^2
$$
symmetrizes the frozen material symbol. Indeed, $\partial_t\delta P=-\Pi\,\partial_i v^i$ at principal order. The zero-speed material variables therefore introduce no defective mode in this region.

For instance, take $M=1$, $d=2.4\times10^{-6}$, $x=\rho=0$, $\phi=0.52 W$ at the guarded profile maximum of the main term, and $B=b$. Then $Q=0$ and $J=1$ but $\kappa=10^{-13}$ gives $c_s^2>1.19$. This is a constitutive counterexample, with no claim that a particular run passes through the state.

**A sufficient region.** Use the nominal starter coefficient 50, rise width $2\times10^{-7}$ and threshold $z_0=2.4\times10^{-6}$. The profile obeys $0\le h<C_*=7912$ and $0\le h_d\le3.75\times10^8$. From $B=0$, both filters keep $0\le y=B/M\le C_*$ during contraction. Indeed $\dot y=(h-y)/\tau+(1-\sigma)2\theta y/3$ points inward or tangentially at both endpoints. For $0\le\kappa\le5\times10^{-14}$ it follows that $J\ge0.85165$. Before activation on the exact resting launch, $B=b=0$. From threshold onward $R\ge M^2 d\ge M^2 z_0$ by monotonicity. Hence $\kappa B^2/2<R$, which suffices since $B b-b^2/2\le B^2/2$. In this region the speed formula increases with $B$ and $b$ at fixed $R$ because $2R>\kappa b^2$. Thus
$$
1/3\le c_s^2\le 1/3+\kappa C_*^2/(3z_0)<0.77 .
$$
These are local characteristic bounds during contraction at positive material density. Vacuum at first light, gravitational perturbations and stability along a time-dependent solution still require separate analysis.

[Exact checks](check_thermo.py) cover the work and dissipation identities, the fluid derivatives, the acoustic polynomial and the numerical bounds.
