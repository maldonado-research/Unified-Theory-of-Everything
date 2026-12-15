# How much of the cubic signal can initial tides hide?

The first two proper derivatives of expansion in the [quiet construction](LOCAL.md) are independent of a freely chosen initial tidal tensor. At third order that statement fails. We give two exact tests. One can cancel a signal at one pole while changing the initial tidal tensor arbitrarily little in maximum norm. For sufficiently small, even, axially symmetric marker patterns one can cancel the **whole angular contrast** at cubic order. This latter cancellation necessarily lowers the mean, by an amount at most quadratic in the size of the pattern.

These are local comparisons of analytic gravitational data. The selected incoming vacuum field in a fully specified launch could remove this freedom. The conclusions concern time derivatives at the initial slice, with no uniform error bound at a later time.

## Where tidal freedom first enters

Use the unit lapse construction of [LOCAL.md](LOCAL.md) with initial $U=\partial_t$, zero initial shear $S$, initially quiet oscillators and uniform material energy $R$. The initial material acceleration vanishes. Fix the initial $h,H$ and all matter data. Allow the spatial shape metric to evolve as
$$
 \widehat h(t)=\widehat h(0)\exp(t^2 A),
$$
where $A^i{}_j(x)$ is an analytic self-adjoint traceless endomorphism with respect to $h(0)$. This preserves the specified volume form of $\widehat h$. Initially $\partial_t S=A$. By (3) of the local construction, the change from $A=0$ in the trace-free spatial part of the projected tensor $W$ is exactly $A$. The derivative in (4) and the second derivative in (6) stay fixed. An arbitrary analytic shape with the same initial values through $\partial_t S$ gives the same result through the following order.

Let $\delta_A$ mean the **finite** difference from $A=0$, $w=|D\phi|^2$, $\Pi=D\phi\otimes D\phi-hw/3$, $C=1+V+2u^2-R-2w$. All spatial derivatives, contractions and averages below refer to the initial physical metric. Then
$$
 \boxed{\delta_A(\mathcal D^3\Theta)
 =-2C\, A:\Pi-\tfrac13\left(D_iD_j A^{ij}-{}^{(3)}R_{ij} A^{ij}+|A|^2\right).}       \tag{1}
$$

To derive (1), take two time derivatives of $\partial_t H=\mathcal L-R_3/6-2H^2-\operatorname{tr}(S^2)/6$.

* The difference in $\partial_t^2h$ is $2h A$. The spatial scalar curvature variation gives $\delta_A\partial_t^2R_3=2(D_iD_j A^{ij}-{}^{(3)}R_{ij} A^{ij})$. The shear term costs $|A|^2/3$. The $H^2$ term does not change.
* In the material frame use $w=|\nabla\phi|_q^2+u^2$, which agrees initially with the spatial expression above. At fixed $\phi,u,R$ the [stress contractions](../memory/NONLINEAR.md) give $\partial_w\mathcal L=C$. The values of $\partial_t^2 R,\partial_t^2 u,\partial_t^2\phi$ are unchanged. This follows by differentiating the energy law once and the scalar equation once, using the common initial $H,\partial_t H,U,\partial_t U,\partial_t^2 U^i$ and $\partial_t F$. Thus the only change in $\partial_t^2\mathcal L$ comes from the inverse metric in $w$, with $\delta_A\partial_t^2 w=-2A:\Pi$.
* To transfer the result to the material clock, note that $U^i=O(t^2)$. In the spatial Euler equation differentiated twice, changes of the inverse spatial metric at second order multiply $3F D_i\phi-D_i R=0$. Changes of $\partial_t L$ multiply $\partial_t U^i=0$, and $\partial_t^2 F$ is fixed by the oscillator equations. Therefore $\partial_t^3 U^i$ remains fixed. In $3\Theta=\partial_t U^t+3H U^t+D_i U^i$, normalization fixes $\partial_t^4U^t$ from the common $\partial_t^2U^i$. The spatial volume connection in the last term is unchanged through its first time derivative. The material displacement through cubic order is common to both flows. This leaves just $\delta_A\partial_t^3 H$ in (1).

For a round initial metric the Ricci contraction drops out. Both synchronized volumes obey
$$
 \frac{\delta_A V_{\rm rest}^{(4)}}{V_0}
 =\frac{\delta_A V_{\rm slice}^{(4)}}{V_0}
 =9\langle C^2|\Pi|^2\rangle-\langle |A+3C\Pi|^2\rangle ,
$$
where the superscript denotes four proper-time derivatives. Indeed only $3\mathcal D^3\Theta$ changes in the fourth derivative of the rest-volume element. The divergence integrates to zero. The quartic difference between the two volumes is unchanged since the material shift begins at order two with the same coefficient $\partial_t^2U_i/2$ in comoving proper-time coordinates. The displayed upper bound is attained by $A=-3C\Pi$ with one index raised.

## The marker signal on a round sphere

Specialize to [the marker experiment](MARKER.md) on a sphere of radius $a$ with spatially uniform initial $\phi,u,R,H$ and variable $n$. Write $B=g^2 n^{4/3}\sum_j\lambda_j^2$, and $[f]=f-\langle f\rangle$ for the contrast. Let $c_3$ denote the coefficient of $\tau^3$ in the expansion of $[\Theta]$ at fixed material labels. The lower-order terms are zero. Then
$$
 \boxed{c_3(A)=\frac{u^2}{3}\left((1+e)[B]-\frac{\Delta B}{24R}\right)
 -\frac{D_iD_j A^{ij}+[|A|^2]}{18}.}                                          \tag{2}
$$
For a direct derivation at $A=0$, $\partial_t F=-Bu$ gives contrasts $[\partial_t^2u]=-u[B]$ and $[\partial_t^2R]=u^2[B]$. Consequently $[\partial_t^2e]=0$ and $[\partial_t^2p]=-2u^2[B]/3$. The trace equation gives $[\partial_t^3H]=2(1+e)u^2[B]$. The Euler equation gives $\partial_t^3 U^i=-u^2 D^i B/(4R)$ and the spatial divergence adds $-u^2\Delta B/(12R)$ to $[\mathcal D^3\Theta]$. Divide by six and use (1). The initial-volume average in (2) can also be replaced by a smoothly evolving normalized volume weight with the same initial value because all lower-order terms are spatially constant.

**One pole.** Let $Y_\ell=\sin((\ell+1)\chi)/[(\ell+1)\sin\chi]$, $\lambda=\ell(\ell+2)$, $\ell\ge2$, and choose $A=\alpha (D^2 Y_\ell)_{\rm TF}$, raising one index. Then
$$
 D_iD_j A^{ij}=\frac{2\lambda(\lambda-3)\alpha}{3a^4}Y_\ell,\qquad
 \langle|A|^2\rangle=\frac{2\lambda(\lambda-3)\alpha^2}{3a^4(\ell+1)^2}.
$$
The first identity follows from commuting derivatives with $\,{}^{(3)}R_{ij}=2h_{ij}/a^2$. Integrate twice against $\alpha Y_\ell$ and use $\langle Y_\ell^2\rangle=1/(\ell+1)^2$ to get the second. At $\chi=0$ rotational symmetry forces $A=0$. Even the initial projected Weyl tensors agree at that point. The change in (2) there is
$$
 -\frac{\lambda(\lambda-3)}{27a^4}\alpha\left(1-\frac{\alpha}{(\ell+1)^2}\right).
$$
For any prescribed finite signed change, a sufficiently high fixed degree admits a real small root $\alpha=O(\ell^{-4})$. Since $Y_\ell$ is the average of $\cos((\ell-2j)\chi)$ for $0\le j\le\ell$, both $|Y_\ell''|$ and $|\cot\chi\,Y_\ell'|$ are bounded by $\lambda/3$ using $|\sin(k\chi)|\le |k|\sin\chi$. Thus the maximum norm of $A$ is $O(\ell^{-2})$ and the change of the mean cubic coefficient is $O(\ell^{-6})$. Derivatives of $A$ need not be small. The analytic lifetime may also shrink.

## Hiding an entire angular pattern

Write $x=\cos\chi$, $w_0=1-x^2$ and $\langle f\rangle=(2/\pi)\int_{-1}^{1}\sqrt{w_0}f(x)\,dx$. Fix a desired correction $c(x)=c_3(0)-c_3(A)$, even in $x$, mean zero and real analytic on the closed interval. For example take $c=c_3(0)$ for cancellation or $c=-c_3(0)$ to double the contrast. We prove exact solvability for sufficiently small $c$ in an analytic norm. Set
$$
 A=(D^2\psi)_{\rm TF},\qquad y=\psi''(x).
$$
The Hessian of $x$ is pure trace, so $A$ is $y$ times the trace-free part of $dx\otimes dx$. Consequently
$$
 |A|^2=\frac{2}{3a^4}w_0^2 y^2,\qquad
 D_iD_j A^{ij}=\frac{2}{3a^4\sqrt{w_0}}\frac{d^2}{dx^2}\big(w_0^{5/2} y\big).
$$
For the latter identity integrate against a smooth test function of $x$, transferring both derivatives to it. The product of the two trace-free Hessians is $2w_0^2y\,f''/(3a^4)$, which gives the displayed expression by two integrations by parts. The endpoint terms vanish.

For even $f$ with zero mean define
$$
 (Tf)(x)=\frac{\int_{-1}^x(x-z)\sqrt{1-z^2}\,f(z)\,dz}{(1-x^2)^{5/2}}.
$$
The numerator also equals $\int_x^1(z-x)\sqrt{1-z^2}\,f(z)\,dz$ since the first two weighted moments vanish. The correction problem (2) is therefore solved by a fixed point
$$
 y=T\left(27a^4c-[w_0^2 y^2]\right).                                        \tag{3}
$$
Here square brackets still subtract the mean. Each application of $T$ preserves evenness. Integrate $y$ twice to obtain $\psi$. The two integration constants only change the constant and degree-one harmonics, both with zero trace-free Hessian.

For a bound, use the supremum norm on a sufficiently small bounded convex complex neighborhood of $[-1,1]$ symmetric under negation and conjugation, with $|x|\le\rho$ and $\rho>1$. Work with bounded holomorphic even functions real on the interval. Choose the neighborhood so $c$ belongs to this space. For $\operatorname{Re}x\ge0$ the second integral expression gives
$$
 (Tf)(x)=(1+x)^{-5/2}\int_0^1(1-s)\sqrt{s}\sqrt{2-(1-x)s}\,f(1-(1-x)s)\,ds .
$$
All arguments of $f$ stay in the neighborhood. The square roots use the positive branch on the real interval. This formula is holomorphic near the right half, including $x=1$. Its reflection agrees in the overlap by the moment identities. Thus $\|Tf\|\le M\|f\|$ with $M=4\sqrt{1+\rho}/15$. Let $C_0=(1+\rho^2)^2$ and $r=54Ma^4\|c\|$. On $\|y\|\le r$ the right side of (3) has norm at most $r/2+2MC_0r^2$ and Lipschitz constant at most $4MC_0r$. If $4MC_0r<1$, iteration converges in this closed ball. This supplies analytic tensor data including at both poles. The mean cubic coefficient changes by $-\langle |A|^2\rangle/18$, bounded in magnitude by $r^2/(27a^4)$.

**Example.** For the degree-two pattern of [the marker calculation](MARKER.md) take $\epsilon=10^{-4}$, $4.4<a<4.5$ and $K_0<101$. Then $\bar B\le8(101)/(1-\epsilon)<810$. On $|x|<1.1$ we have $\|Y_2\|<2$, $M<0.39$ and $C_0<5$. For cancellation, use $1+e<1.02$ and
$$
 \|c\|\le\frac{10^{-6}}3(810)\epsilon(2)\left(1.02+\frac8{24(0.00037)(4.4)^2}\right).
$$
These give $r<0.024$, $4MC_0r<0.19$ and a loss in the mean coefficient below $6\times10^{-8}$. The bound is deliberately loose. This masks the cubic contrast. Terms of fourth and higher order may still distinguish the preparations.

The restriction on the target has content. For an arbitrary tensor $A$ and a real degree-one harmonic $Y$ with $\max|Y|=1$, its trace-free Hessian vanishes. Thus a prescribed correction $c$ requires
$$
 |\langle Yc\rangle|=|\langle Y|A|^2\rangle|/18\le\langle |A|^2\rangle/18 .
$$
A nonzero dipole costs at least this much in the mean, even if the tensor has no axial symmetry. In particular one cannot use an $O(\epsilon)$ tensor to hide an $O(\epsilon)$ dipole with nonzero linear coefficient. Our even construction does not characterize all attainable general signals.

The [checker](check_tides.py) tests the matter coefficients, radial differential identities, harmonics, inverse and an explicit small-pattern iteration bound. The estimates give no equality of the complete histories. A measurement of the mean with appropriate accuracy or a constraint on the incoming gravitational field can break this degeneracy.
