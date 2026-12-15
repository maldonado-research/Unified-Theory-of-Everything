# How the local clock enters oscillator memory

A material element's oscillator clock changes both because of the lapse and because the marker density changes. The linear force can be computed by convolution with the **original kernel**, even when the oscillator frequencies are very high. For the quiet launch a twice-integrated discrepancy between kernels suffices to control the change in the turn observables. This page treats given histories. [The feedback argument](CONTINUITY.md) accounts for the change in the histories themselves.

## Exact tangent

Use the [receiver variables](../pulse/TRANSFER.md) and the [oscillator action](../../checkpoint_2026_12_13/bath/ACTION.md). Suppress the angular harmonic. With background wall time $t$ and local conformal time $\eta$ starting at cutoff, put
$$
 d\eta=dt/c,\quad c=n^{-1/3},\quad f=cgu,\quad
 g=\sqrt{\gamma(\phi)},\quad u=\mathcal D\phi .
$$
A prime on a time-dependent quantity means differentiation with respect to background $\eta$. Write $\chi=\delta\phi$, $s=\delta u$, $N=\delta\log n$, and $A$ for the lapse perturbation. The perturbed clock at a given coordinate reading has variation $\zeta$. Along each material worldline to first order,
$$
 b=A+N/3,\qquad \zeta'=b,\quad \zeta(0)=0,\qquad
 v=\delta f=c(gs+g_\phi u\chi)-fN/3,\qquad (g\chi)'=v+bf .
$$
Here $\zeta$ denotes a clock change, unrelated to the displacement of the dust surface. The background is spatially uniform, so the perturbed spatial velocity gives no additional transport term on a background scalar. The last equality uses $\dot\chi=s+Au$.

For initially unexcited oscillators let $K(z)=\sum_i\lambda_i^2\cos(\Omega_i z)$, with the same frequencies and couplings for all material elements. Convolutions start at zero. For $f(0)=0$ the force sum $Z$ and its tangent are
$$
\begin{aligned}
 Z&=K*f,\qquad Z'=K*f',\\
 \boxed{\delta Z(\eta)}&=\boxed{(K*(v-\zeta f'))(\eta)+\zeta(\eta)(K*f')(\eta)} .
\end{aligned}                                                     \tag{1}
$$
For a direct derivation, vary the integrand $K(\eta-x)f(x)\,dx$. The change in drive times measure contributes $K(v+bf)$ and the change in phase contributes $K'(\eta-x)(\zeta(\eta)-\zeta(x))f(x)$. Integrate the latter by parts in $x$. The upper boundary vanishes by equal clocks, the lower by $f(0)=0$, and the term $-Kbf$ cancels the variation of the measure. The formula includes the rise of $g$ on the shoulder. Use one-sided derivatives on each smooth piece. Continuity of $f$ suffices to cancel interior boundary terms. If $f(0)\ne0$ one must add $K(\eta)\zeta(\eta)f(0)$ to the displayed tangent. Independent initial oscillator motion would require its own free solution and clock variation.

An equivalent derivation uses one oscillator pair $W_i=(Y_i,\pi_i)$, $I(Y,\pi)=(-\pi,Y)$ and $e_1=(1,0)$. Differentiating $W_i'=\Omega_i IW_i+\lambda_i f e_1$ with the perturbed clock gives
$$
 \delta W_i'=\Omega_i I(\delta W_i+bW_i)+\lambda_i(v+bf)e_1,\qquad
 (\delta W_i-\zeta W_i')'=\Omega_i I(\delta W_i-\zeta W_i')+\lambda_i(v-\zeta f')e_1 .
$$
The last source is the variation at fixed oscillator time. For a wall slicing change by $T(t)$ with $T(0)=0$, the [time shift rules](../scalar/MATERIAL.md) give $\zeta\mapsto\zeta-T/c$, $v\mapsto v-f'T/c$. Hence $v-\zeta f'$ is invariant and $\delta Z\mapsto\delta Z-Z'T/c$. This is one way to detect either missing clock term.

The stored energy $E=\sum_i|W_i|^2/2$ and the oscillator part $F_b$ of the scalar force obey
$$
 E'=f Z,\qquad \delta E'=f\delta Z+(v+bf)Z,\qquad
 F_b=-g Z/c^4,\qquad \delta F_b=\frac43 NF_b-c^{-4}(g_\phi\chi Z+g\delta Z).
$$
For $K_0(z)=100e^{-100z}$ on $z\ge0$, (1) yields $(\delta Z)'=100[v+bf-\delta Z-bZ]$. This agrees with the earlier exponential wall equations. The finite bath generally has no single relaxation equation of this type.

## Three levels of comparison

For two kernels let $D_0=K-K_*$, $D_1(z)=\int_0^zD_0(r)\,dr$, $D_2(z)=\int_0^zD_1(r)\,dr$. Use supremum and variation on $[0,L]$. Write $B(h)=|h(0+)|+\operatorname{Var} h$ for functions of bounded variation, counting jumps. Use right-continuous representatives in Stieltjes integrals. For the **same** histories put $G_\eta(x)=v(x)+(\zeta(\eta)-\zeta(x))f'(x)$. Then
$$
 |(D_0*G_\eta)(\eta)|\le
 \min\left(\|D_0\|_1\|G_\eta\|_\infty,\ \|D_1\|_\infty B(G_\eta)\right).
$$
For example $\|G_\eta\|_\infty\le\|v\|_\infty+L\|b\|_\infty\|f'\|_\infty$ on $[0,\eta]$. The second bound follows by integration by parts. A sharper estimate uses the fact that $\delta Z$ enters the **rates** of wall variables. For any $h$ of bounded variation,
$$
 \int_0^\eta(D_0*h)(x)\,dx
 =(D_1*h)(\eta)=D_2(\eta)h(0+)+\int_{(0,\eta]}D_2(\eta-r)\,dh(r).
$$
Consequently with $\epsilon=\|D_2\|_\infty$ and $C(a)=\|a\|_\infty+\operatorname{Var}a$,
$$
\begin{aligned}
 \|D_0*f\|_\infty &\le \epsilon B(f'),\\
 \left|\int_0^\eta a(x)(D_0*G_x)(x)\,dx\right|
 &\le\epsilon\left[C(a)B(v-\zeta f')+C(a\zeta)B(f')\right].              \tag{2}
\end{aligned}
$$
The first inequality uses $f(0)=0$ and $D_0*f=D_1*f'$. The second uses (1) followed by integration by parts against $a$ and $a\zeta$. The estimate does not require smooth derivatives across joins. It gives no such pointwise estimate of the tangent force itself.

## Size for the specified spectra

The [first-turn bounds](../return_wave/GEOMETRY.md) give $t_b<4.05$, $c>4.542/4.7$, hence $\eta_b<4.2$. Use $L=4.2$. For the [finite mixtures](../../checkpoint_2026_12_14/net/SPECTRA.md) with $N_i\ge16384$ compare with $K_0$.

1. In the unperturbed infinite group the alternating images centered at nonzero multiples of $T_i$ cost at most $4(100)e^{-179}$ pointwise, since $T_i\ge5.994$. Thus their contribution to $\epsilon$ is below $10^{-72}$ after multiplying by $L^2/2$. The image train for fixed $T_i$ differs from a single exponential even as $N_i\to\infty$.
2. Each omitted tone contributes $w_{in}(1-\cos(\Omega_{in} z))/\Omega_{in}^2$ to its second primitive. Using $w_{in}\le4\alpha_i100^2/(T_i\Omega_{in}^2)$ and midpoint convexity for $x^{-4}$ gives
$$
 2\sum_i\sum_{n\ge N_i}\frac{w_{in}}{\Omega_{in}^2}
 \le \frac{100^2}{6\pi^4}\sum_i\frac{\alpha_i T_i^3}{N_i^3}<8.45\times10^{-10}.
$$
The bound **including** images remains below $8.45\times10^{-10}$. See also [the signed tail calculation](TAIL.md).
3. Allow the specified independent errors of at most $10^{-8}$ relative in each weight and $10^{-8}$ absolute in each frequency. The function $P(\omega)=(1-\cos(\omega z))/\omega^2$ has $|P|\le2/\omega^2$ and $|P_\omega|\le(L+8)/\omega^2$ for $\omega>1/2$. Throughout each shift the frequency exceeds both $1/2$ and $(1-2\times10^{-8})\Omega_{in}$. Since $\sum_{n\ge0}(n+1/2)^{-2}=\pi^2/2$, the nominal $\sum w_{in}/\Omega_{in}^2$ is at most $\sum_i\alpha_i T_i/2\le3.003$. Splitting each perturbation into the new weight difference times the shifted $P$ and the old weight times the frequency difference in $P$ adds at most $10^{-8}(10+L)3.003/(1-2\times10^{-8})^2$. Thus $\epsilon<4.3\times10^{-7}$ including truncation and images.

These dimensionless numbers apply to the twice-integrated kernel. The [response estimate](CONTINUITY.md) has additional sensitivity factors. The [checker](check_kernel.py) tests the clock terms, identities, piecewise comparisons and arithmetic bounds.
