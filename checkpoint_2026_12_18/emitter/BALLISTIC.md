# Can a hidden particle distribution switch on angular stress?

**For a closed, freely falling cloud in pure AdS, an open interval of exactly spherical stress forces spherical stress throughout the free evolution.** This rules out a way around the [earlier kinetic obstruction](../../checkpoint_2026_12_15/incident/KINETIC.md). The initial distribution may have anisotropic higher moments and need never be stationary. The hypothesis covers the entire stress tensor field, including energy and flux, across the whole cloud. A finite number of exact slices gives a weaker but sharp result for specific moments.

## Why the time dependence is constrained

Use unit curvature radius, core static time $T$, $f=1+r^2$, $x=r n/\sqrt f$ with $n\in S^3$. The metric reads

$$
ds^2=f\left(-dT^2+dx\cdot dx+f(x\cdot dx)^2\right),\qquad f=(1-|x|^2)^{-1}.
$$

In the ambient space of signature $(-,-,+,+,+,+)$ a unit timelike geodesic on the hyperboloid has acceleration normal to it. Differentiating the norm constraint twice gives $d^2 X/d\tau^2=-X$ for $X=(\sqrt f\cos T,\sqrt f\sin T,r n)$. The first two components are independent oscillator solutions with Wronskian $E=f\,dT/d\tau>0$. Expressing each spatial component in that pair gives

$$
x=A\cos T+B\sin T,\qquad v=dx/dT=-A\sin T+B\cos T.
$$

This is the known geodesic formula in [Cotăescu, Eq. (27)](https://arxiv.org/pdf/1802.01959v4). Use the unwrapped time. $A,B$ label orbits including their phases. Take a finite particle number measure weighted by each particle's conserved Killing energy, $d\mu=E\,dN$, with finite total $E_0=\int d\mu$. Write $w=(1,v)$ and let $S^{ab}$ be the contravariant matter stress in $(T,x)$. For every spatial test $P$,

$$
 M^{ab}[P](T)=\int P(x) f\sqrt{|\det g|}\,S^{ab}(T,x)\,d^4x
             =\int P(x)w^a w^b\,d\mu(A,B).
$$

Indeed each particle contributes $p^ap^b/p^T$ to the coordinate density $\sqrt{|\det g|}S^{ab}$ on its trajectory, and $p^T=E/f$. This fixed weighting matters because local redshift varies along the orbit.

For a homogeneous polynomial $P$ of degree $p$ and $j$ spatial indices among $a,b$, the moment is homogeneous of degree $d=p+j$ in $\cos T,\sin T$. Equivalently it is $e^{-idT}$ times a polynomial of degree at most $d$ in $e^{2iT}$. A nonzero such function has at most $d$ zeros modulo $\pi$, counted with multiplicity. Subtract the simultaneous $SO(4)$ rotation average of the cloud. Its stress difference vanishes on the stipulated interval, hence every polynomial moment of the difference vanishes identically. Polynomials are dense in continuous tests on the compact closed ball, so each component measure vanishes. The weight is positive and radial. This proves the assertion even for weak particle measures.

The [switched metric](../../checkpoint_2026_12_15/incident/KINETIC.md) requires nonspherical radial pressure at some time, with spherical stress before the switch. Thus hidden motion cannot supply that source in the first-order vacuum expansion. At this order the metric response multiplying the dilute distribution contributes only at second order. The same obstruction applies to the regular fixed-rate dilute binary gas there. It assumes an unchanged population on free core geodesics over the entire interval compared. It does not address entry through a wall, an interacting medium at leading order, a different background, initial gravitational radiation, or nonlinear evolution.

## Sharp counts for exact snapshots

Use $H_\ell(x)=\operatorname{Re}[(x_1+i x_2)^\ell]$, $\ell\ge2$. Consider two **global** signals

$$
 D_\ell=\int H_\ell(x)\,d\mu,\qquad
 P_\ell=\int H_\ell(x)(x\cdot v)^2\,d\mu .
$$

The second measures a weighted radial pressure since $x\cdot v=(r/f)(dr/d\tau)/E$. For arbitrary clouds, exact full stress snapshots at $N$ distinct times modulo $\pi$ determine these signals at all times under the following sharp conditions.

| Signal | Necessary and sufficient for universal determination | At $\ell=20$ |
| --- | --- | --- |
| $D_\ell$ | $3N>\ell$ | 7 slices |
| $P_\ell$ | $N>\ell$ | 21 slices |

For $D_\ell$ a snapshot also fixes its first two derivatives. Their integrands are $\nabla H_\ell\cdot v$ and $v^t(\nabla^2 H_\ell)v-\ell H_\ell$. Apply the zero count to the difference of two clouds.

For pressure set $d=\ell+4$. Fix arbitrary real vectors $u,z$ and write $X=u\cdot x$, $Y=z\cdot x$, $U=u\cdot v$, $V=z\cdot v$. The minor $L=XV-YU$ is conserved. With brackets denoting integration against $\mu$, form

$$
 F=\langle Y^2 X^{d-2}\rangle,\quad
 G=\langle L Y X^{d-3}\rangle,\quad
 K=\langle L^2 X^{d-4}\rangle .
$$

Their temporal degrees are $d,d-2,d-4$ respectively. Each snapshot fixes derivatives through orders $2,1,0$ respectively because no more than two velocity factors are needed. Thus $3N>d$, $2N>d-2$, $N>d-4$ suffice, all true for $N\ge\ell+1$. Now

$$
 \begin{pmatrix} F''+dF\\ G'\\ K\end{pmatrix}
 =
 \begin{pmatrix}2&4(d-2)&(d-2)(d-3)\\1&d-4&3-d\\1&-2&1\end{pmatrix}
 \begin{pmatrix}
 \langle X^{d-2}V^2\rangle\\
 \langle YX^{d-3}UV\rangle\\
 \langle Y^2X^{d-4}U^2\rangle
 \end{pmatrix}.
$$

The determinant is $-d(d-1)(d-2)$. Taking coefficients in $u,z$ of the recovered first entry gives every degree $d-2$ position moment with two velocity factors, including the combination in $P_\ell$.

### Why fewer slices can miss a positive cloud's signal

Start with a smooth stationary spherical cloud positive on an open orbit set, for instance the turning-radius bump in the earlier kinetic calculation. Choose a smooth unit-integral bump $\phi(A,B)$ compactly inside this set. Orbit labels are regular phase coordinates there, since at $T=0$ one has $x=A,v=B$ and $E^{-2}=(1-|A|^2)(1-|B|^2)-(A\cdot B)^2$ for unit mass. Use commuting operators

$$
 D_j^*=-\sin T_j\,\partial_{A_1}+\cos T_j\,\partial_{B_1}
      =\sin(T-T_j)\partial_{x_1}+\cos(T-T_j)\partial_{v_1},\qquad
 W=\partial_{A_1}\partial_{B_2}-\partial_{A_2}\partial_{B_1}
  =\partial_{x_1}\partial_{v_2}-\partial_{x_2}\partial_{v_1}.
$$

Perturb the **energy measure density** in $d^4A\,d^4B$ by a signed function $g$. For $1\le N$ choose integers $m_j$ summing to $\ell$.

* If $3N\le\ell$, choose all $m_j\ge3$ and $g=\prod_j(D_j^*)^{m_j}\phi$. At $T_j$ at least three velocity derivatives act by integration by parts on any test times $w^aw^b$, so the entire stress perturbation vanishes. At general $T$ its $D_\ell$ is $(-1)^\ell\ell!\prod_j\sin^{m_j}(T-T_j)$.
* If $N\le\ell$, choose all $m_j\ge1$ and $g=W^2\prod_j(D_j^*)^{m_j}\phi$. Again there are at least three velocity derivatives at every sample. The change in $P_\ell$ is the same product including factorial and sign, multiplied by $-2(\ell^2+\ell+2)$. Indeed $W^2[H_\ell(x)(x\cdot v)^2]$ is velocity independent and its $x_1^\ell$ coefficient is exactly this multiplier.

Subtract from $g$ its rotation through $\pi/\ell$ in the first plane. The snapshot zeros persist, the harmonic signal doubles and the perturbation preserves total particle number and energy by rotation invariance. Multiply by a sufficiently small nonzero constant and add to the stationary background to obtain a smooth positive population on the perturbed support. The reference and perturbed populations have identical complete stress at every sampled time. The example gives no lower bound on the detectable amplitude at fixed energy.

The same sharp counts hold with $\ell$ replaced by $m\ge2$ for any nonzero real homogeneous position polynomial $H$ of degree $m$ and zero angular mean. This includes extra even radial powers. For the lower bound, orient the first axis at a positive angular maximum and normalize $H(e_1)=1$. The second derivative along the great circle towards $e_2$ gives $\partial_{22}H(e_1)\le m$. The coefficient of $x_1^m$ after $W^2$ is $2\partial_{22}H(e_1)-4(m+1)<0$. Subtract the full rotation average of the perturbation to preserve number and energy while keeping the signal unchanged.

In fact $g=W^3\phi$ is invisible to the full stress for **all** times by the same velocity derivative count. A nonzero compact smooth bump cannot be killed by $W^3$ since its Fourier transform would vanish wherever the polynomial symbol is nonzero, hence everywhere by continuity. One can localize the bump away from its rotated copy before subtracting to preserve particle number. Thus uniqueness of the stress history does not imply uniqueness of the distribution.

## What a finite, noisy observation can bound

For the earlier example take turning radii between $4.65$ and $4.692$. Let $s_-,s_+$ be these endpoints mapped by $r/\sqrt{1+r^2}$, and $R=(s_+^2-s_-^2)/2$. By shifting phase to the axes of the orbit ellipse one finds $|x|,|v|\le s_+$, $|x\cdot v|\le R$ and $|(x\cdot v)'|\le 2R$. The product rule gives

$$
 |D_\ell^{(k)}|\le E_0 s_+^\ell\ell^k,\qquad
 |P_\ell'|\le E_0 s_+^\ell R^2(\ell+4).
$$

From one snapshot, let $h$ denote elapsed absolute time. Taylor's bound gives

$$
 |D_\ell(T)|\le |D_\ell|_0+h|D_\ell'|_0+\tfrac12h^2|D_\ell''|_0+
 E_0 s_+^\ell(\ell h)^3/6 .
$$

Add measurement errors to each initial modulus as needed. For $N$ distinct exactly spherical snapshots the Hermite interpolation remainder replaces the whole right side by $E_0s_+^\ell\ell^{3N}\prod_j|T-T_j|^3/(3N)!$. From one exact spherical snapshot, for $h\le 0.00003$ and $\ell=20$,

$$
 |D_{20}|/E_0 < 2.31\times10^{-11},\qquad
 |P_{20}|/E_0 < 6.56\times10^{-11}.
$$

These bounds apply to the specified global moments. Spatial cancellations can hide local pressure. Neither bound alone excludes an arbitrarily weak target.

For a second error test let any moment $M$ of temporal degree $d\ge1$ above obey $|M|\le\epsilon$ on $[-w,w]$, $0<w<\pi/2$. Then for $w\le T\le\pi-w$,

$$
 |M(T)|\le\epsilon\,\mathcal T_d(\sin T/\sin w)
$$

with $\mathcal T_d$ the Chebyshev polynomial of the first kind. Interpolate at $t_j=\arcsin[-\sin w\cos(j\pi/d)]$, $0\le j\le d$, using the cardinal functions $\prod_{k\ne j}\sin(T-t_k)/\sin(t_j-t_k)$. The zero count proves uniqueness. Their signs away from endpoints are $(-1)^{d-j}$, precisely the values of $\mathcal T_d(\sin t_j/\sin w)$. This polynomial in $\sin T$ belongs to the same temporal space by parity, hence its value is the sum of absolute interpolation weights. Equality is possible in this function class. At $T=3w$ as $w\to0$ the amplification for $d=20$ tends to $1{,}023{,}286{,}908{,}188{,}737$. Exact continuation by itself gives poor noise control.

## Can a free cloud approximate the prescribed switch?

There is a pressure test for which even approximate matching has a cost. Use the [short switch](../../checkpoint_2026_12_15/incident/SWITCH.md) with fixed nonzero compact master displacement and angular pressure $[A(T,r)q''+B(T,r)q']\mathbb S_\ell(n)$. Absorb any angular normalization into $A,B$ so that $\|\mathbb S_\ell\|_\infty=1$. Let $s=r/\sqrt f$ and replace $H_\ell$ in the pressure signal by the polynomial $s^{\ell+2k}\mathbb S_\ell(n)$ for a nonnegative integer $k$. In static coordinates $v_r=(dr/d\tau)/E$ and $p_{\hat r}=E v_r/\sqrt f$, so $S_{\hat r\hat r}r^3dr\,d\Omega=\int v_r^2\,d\mu$ as a spatial pushforward. Thus the target moment is

$$
 Q(T)=\alpha(T) q''(T)+\beta(T)q'(T),\qquad
 \alpha(T)=\int \mathbb S_\ell^2\,d\Omega
 \int s^{\ell+2k}(r/f)^2 r^3 A(T,r)\,dr
$$

and likewise for $\beta$ with $B$. All spherical contributions drop out. Some **fixed finite** $k$ has $\alpha(0)\ne0$. Otherwise density of polynomials in the strictly increasing coordinate $s^2$ on the compact source collar implies $A(0,r)=0$ throughout, contrary to the displacement hypothesis. No numerical value of this $k$ is assumed. For short enough duration $b$ fix $|\alpha|\ge a_0>0$, $|\beta/\alpha|\le C$. Integrating the first-order equation for $q'$ from both zero endpoints as in the switch calculation gives

$$
 Q_* = \max_{[-b,0]} |Q| \ge 4a_0 e^{-Cb}/b^2 .
$$

Write $M$ for the free cloud's corresponding signal and $d=\ell+2k+4$. Two consequences follow for first-order coefficients.

1. Suppose $|M-Q|\le\eta Q_*$ throughout $[-b,0]$, $\eta<1/2$. At both endpoints $Q=0$. At the peak, $M$ therefore differs from its linear interpolant by at least $(1-2\eta)Q_*$. The interpolation error is at most $b^2\sup|M''|/8$. On the example orbit strip each of its Fourier coefficients has modulus at most $E_0 s_+^{\ell+2k} R^2$, using the mathematical free extension of the same orbits over a full period. Summing the squared frequencies gives $J_d=d(d+1)(d+2)/3$. Hence

$$
 E_0\ge \frac{32(1-2\eta)a_0e^{-Cb}}{J_d s_+^{\ell+2k} R^2 b^4}.
$$

2. Require the same accuracy also over a quiet window $[-b-2w,-b]$, where $Q=0$ and $0<w<w+b\le\pi/2$. The preceding Chebyshev estimate centered at $-b-w$ bounds $M$ at the peak and forces

$$
 \eta\ \ge\ \frac{1}{1+\mathcal T_d(\sin(w+b)/\sin w)} .
$$

At fixed $w$ the right side tends to $1/2$ as $b$ tends to zero, independently of $E_0$. This assumes free evolution throughout the compared windows. The first bound is a necessary cost for approximating a pressure moment even without a prior quiet window. It does not establish that a cloud achieving this accuracy exists. These estimates concern this fixed metric switch and do not constrain every possible emitter.

Run `python check_ballistic.py` with SymPy to check the moment identities, interpolation ranks, invisible perturbation coefficients and finite-window constants. The arguments for all degrees and measures are analytic.
