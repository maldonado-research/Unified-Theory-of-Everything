# What the internal oscillators remember

The [local example](../scalar/BULK.md) changes marker density while holding the scalar velocity and **every oscillator pair** at their reference values. Can a pulse starting with quiet oscillators prepare this exact state? We derive a necessary condition on its history. This test applies to the finite spectra. The [separate numerical study](TRANSFER.md) uses exponential response and allows all the internal variables to change.

Compare the negative pole and homogeneous reference with the same [finite oscillator mixture](../../checkpoint_2026_12_14/net/SPECTRA.md), including permitted independent frequency and weight shifts. Suppose both histories start from quiet oscillators within 5.5 local conformal time units of the event. This holds for the [reference](../../checkpoint_2026_12_13/bath/TURN.md) and is an extra assumption for a perturbed history. Use conformal lag $x$ measured **backward** separately along each worldline, $dx=-d\tau/c$, $c=n^{-1/3}$, $u=\mathcal D\phi$. Define
$$
 h=(cgu)_{\rm pole}-(cgu)_b,\quad I=\int_{0.01}^{5.5}|h(x)|\,dx,\quad
 M=\sup_{0<x\le0.01}\frac{2|h(x)-h(0)-xh'(0)|}{x^2}.
$$
Zero extend before the quiet start. Require integrable drives with a one-sided derivative at the event. For the [single harmonic family](../scalar/THRESHOLD.md) with $0<\varepsilon\le1$ and either count convention, an exact match requires
$$
 \boxed{M>8.5\times10^8\varepsilon-90I.}
$$
If $I\le1$, every degree 20 reversal requires $M>10^6$ since $\varepsilon>0.55/440$. At $1/220$ it requires $M>3.8\times10^6$. For a twice continuously differentiable history $\sup|h''|\ge M$ on the last interval. A sharp change is necessary under these conditions. No dynamical upper bound is presumed.

## Event and moment data

At the pole $r=c/c_b=\exp[(\varepsilon+C)/4]$ with $0\le C\le\varepsilon$. The [material bounds](../scalar/MATERIAL.md) and [momentum comparison](../scalar/RELATED.md) give $0.966<c_b\le1$, $u_b>0.00065$, $g=\sqrt8$, $F_s=-V'$ with $|F_s|<0.008$ and $|F_b|<0.01631$ for the reference oscillator force. The local expansions vanish, so $\mathcal Dc=0$. Spatial scalar gradients vanish on this normal slice. Fixed terminal pairs imply $\mathcal D u=F_s+r^{-4}F_b$ there. Therefore
$$
 h(0)=g c_b u_b(r-1)>0.000443\varepsilon,\quad
 h'(0)=-g c_b^2[(r^2-1)F_s+(r^{-2}-1)F_b],\quad |h'(0)|<0.14\varepsilon.
$$
Use $r^2-1\le e^\varepsilon-1<2\varepsilon$ and $\sqrt8<2.83$.

The [oscillator action](../../checkpoint_2026_12_13/bath/ACTION.md) gives the terminal $Y_j+i p_j$ as the integral of $cgu$ against $\lambda_j e^{i\widetilde\Omega_j x}$. Equality of both components and nonzero couplings yield
$$
 \int_0^{5.5} h(x)e^{i\widetilde\Omega_j x}\,dx=0 .
$$
Use only the first $N=16384$ pairs in one positive group. With $p=\pi/T$, $5.994\le T\le6.006$, take $\Omega_j=(2j+1)p$, $0\le j<N$ and $|\widetilde\Omega_j-\Omega_j|\le10^{-8}$.

On the unshifted grid any continuous such $h$ must change sign at least 32,768 times. Otherwise place a zero $x_j$ at each sign change and if necessary one additional zero in $(5.5,T)$ to give an odd number. Up to overall sign the product of $\sin[p(x-x_j)]$ has the sign of $h$ wherever nonzero on the support. This product belongs to the tested span and its integral against $h$ cannot vanish since $h(0)>0$. The quantitative bound next allows shifted frequencies.

## A filter concentrated near zero lag

Put $a=0.01$, $d=5.6$, $K=4096$, $q=10/K^2$ and
$$
 w=1-2\sin(px)\sin(p(d-x)),\quad D_K(w)=\frac{1-T_K(w)}{K^2(1-w)},\quad
 P(x)=\cos(px)D_K(w)^4,
$$
where $T_K(\cos y)=\cos(Ky)$ and $D_K(1)=1$. For $0\le x\le d$ we have $-1\le w\le1$. Since $w=1+\cos(pd)-\cos(2px-pd)$ only odd frequencies through $[8(K-1)+1]p$ occur. On $[0,a]$ we have $0.2x\le1-w\le0.23x$ using $0.522<p<0.525$, reflection of the second sine and $y-y^3/6\le\sin y\le y$ at small arguments. Symmetry and monotonicity give $1-w\ge0.2a$ on $[a,5.5]$.
$$
 D_K(\cos y)=K^{-2}\left|\sum_{j=0}^{K-1}e^{ijy}\right|^2
 \quad\Longrightarrow\quad |P|\le A=\min(1,q/\min(x,a))^4.
$$
Interpret $A(0)=1$. Expanding the square and using $1-\cos(jy)\le j^2(1-\cos y)$ gives $D_K(w)\ge1-(K^2-1)(1-w)/6$. Thus $\int_0^a P\,dx\ge0.99q\int_0^1(1-2.3s/6)^4ds>0.47q$, since $P\ge0$ here.

## Moving frequencies

Replace one frequency at a time via
$$
 P_1(x)=P_0(x)+(\Omega_j^2-\widetilde\Omega_j^2)
 \int_x^{5.5}\frac{\sin(\widetilde\Omega_j(y-x))}{\widetilde\Omega_j}P_0(y)\,dy .
$$
Acting with $\partial_x^2+\widetilde\Omega_j^2$ gives $(\partial_x^2+\Omega_j^2)P_0$. This removes the old pair, and solving the equation adds only the new pair to the remaining span. The new frequency is distinct from all others. In the norm $\sup|P_0|/A$ each increment has norm at most $5.5(2.001\times10^{-8})$ times the previous norm by monotonicity of $A$. After $N$ replacements, $|\widetilde P-P|<0.002 A$.

The integrals of $A,xA,x^2A$ through $a$ have upper bounds $4q/3,q^2,4q^3/3$ respectively. Hence $\int_0^a\widetilde P\,dx>0.46q$. Insert the event expansion in $\int h\widetilde P=0$. For finite $M$,
$$
 0.000443\varepsilon(0.46q)<1.002[0.14\varepsilon q^2+(2/3)M q^3+I(q/a)^4].
$$
Rearranging proves the claimed necessary condition. The [rate calculation](RATE.md) translates it into a local dynamical requirement.

## Why approximate agreement needs another test

For signed frequencies write $\widetilde P=\sum b_\omega e^{i\omega x}$. Independent errors of modulus at most $\delta$ in each complex moment after division by the coupling can give an error $\delta\sum|b_\omega|$ by phasing and conjugation. In fact $\sum|b_\omega|>10^{1380}$. To see this, evaluate the unshifted polynomial at $x_*=(d+T)/2$ outside the history. There $w_*=2-\cos(p(T-d))>1.02$ and $|\cos(px_*)|>1/2$. Thus $z=w_*+\sqrt{w_*^2-1}>1.22$ and $T_K(w_*)=(z^K+z^{-K})/2$. The denominator of $D_K$ has magnitude below $K^2$. On $[0,T]$ the same frequency replacements differ from the identity in sup operator norm by less than 0.002, now bounding integration length by $6.006$ including reversed integration. Hence $\sum|b_\omega|\ge\|\widetilde P\|_\infty\ge0.998\|P\|_\infty>10^{1380}$.

For any $0<D\le5.6$, the Gram matrix of the $2N$ signed exponentials on $[0,D]$ has $\lambda_{\min}/\lambda_{\max}<10^{-2755}$. Indeed $|\widetilde P|\le1.002$ on $[0,5.6]$ by the same unweighted estimate there, and $\|b\|_2\ge\|b\|_1/\sqrt{2N}$. Use the Rayleigh quotient and the common diagonal entry for the lower bound on the largest eigenvalue. This warning applies to independent errors and this inversion. A [different, less sensitive filter](ROBUST.md) tests approximate matching under stronger assumptions.
