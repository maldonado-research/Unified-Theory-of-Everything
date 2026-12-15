# Why a smooth finite bath initially responds more weakly

Consider the [uniform marker experiment](UNIFORM.md) and differentiate with respect to its multiplier $m$ at one, **holding the field reading $\phi$ fixed**. In this comparison a time translation of the entire release drops out. The first surviving reservoir sensitivity detects the shape of the kernel near zero lag. The finite and exponential responses have different powers there. A joint limit gives an explicit, monotone transition between them.

## The clock measured from each launch's own activation

Use $c=a/(4.7m^{1/3})$, $X=c^2 x$, $d=c^4 D$, $P=c^3 u$, and time $\tau=\int_{t_i(m)}^t dt/c$. Write $\lambda=0.01$, $S=50$, $d_*=2.4\times10^{-6}$, $w=2\times10^{-7}$. Up to activation $d+X^2/2$ is constant along each solution. Its initial value scales as $m^{-4/3}$ because the physical stores at cutoff are fixed. Consequently at $d=d_*$,
$$
 X_i(m)^2=(X_i(1)^2+2d_*)m^{-4/3}-2d_*.
$$
Here $X_i(m)>0$. The [starter](../../checkpoint_2026_12_12/autonomous/MODEL.md) begins quadratically. Write $B=c^2 b$ for the transfer coefficient. Since $d'=\lambda c X^2$, primes denoting $d/d\tau$, one has
$$
 B=3S(\lambda c_i X_i(m)^2/w)^2\tau^2+O(\tau^3),\qquad
 P'=BX-Z-c^4 V_\phi,\qquad \phi'=P/c^2.
$$
The coupling is $g=1$ on this interval. Starting at rest, $Z$ and $V_\phi$ are $O(\tau^4)$. Integrating gives
$$
 \phi=\frac{S\lambda^2X_i(m)^5}{4w^2}\tau^4+O(\tau^5),\qquad
 \tau_m(\phi)=C_m\phi^{1/4}+O(\phi^{1/2}),\qquad
 C_m=\left(\frac{4w^2}{S\lambda^2 X_i(m)^5}\right)^{1/4}.
$$
In particular, with $C=C_1$ and $\delta=\partial_m|_1$,
$$
 L=\delta\log C_m=\frac56\left(1+\frac{2d_*}{X_i(1)^2}\right)>0,\qquad
 \delta\tau_m(\phi)=CL\phi^{1/4}+O(\phi^{1/2}).
$$

The error bounds here can be taken uniform in mode count. To see this, use the Volterra form $Z=K*\phi'$ at fixed elapsed $\tau$. The [finite kernels and exponential](../../checkpoint_2026_12_13/bath/TURN.md) satisfy $|K|\le100$ and are independent of $m$ at fixed lag. The remaining finite set of equations has locally bounded smooth coefficients on the starter piece for $c>0$. On a common short right interval, the integral equations and their first variations in $m$ therefore have bounded solutions by the usual local contraction estimate, with the convolution bounded by $100\tau\sup|\phi'|$. Initial data at activation are smooth by the [passive trigger](../pulse/MARKER.md). In the norm including one $m$ derivative, $d-d_*=O(\tau)$ and $B=O(\tau^2)$. Both $\phi$ and $Z$ are bounded by a constant times $\int_0^\tau \|P\|\,ds$. The equation for $P$ and $V_\phi(0)=0$ then give $P=O(\tau^3)$ by Gronwall. Substituting back yields the stated leading coefficients with differentiated remainders. For the inverse, use $\delta\tau=-\delta\phi/\phi'$ with the numerator at fixed elapsed time and the positive leading cubic for $\phi'$.

## Fixed spectrum

Change variables in the causal response using the increasing field. The drive is initially zero and $g=1$, so for either realization
$$
 Z_m(\phi)=\int_0^\phi K(\tau_m(\phi)-\tau_m(s))\,ds,\qquad
 E_{b,m}(\phi)=\int_0^\phi Z_m(s)\,ds.
$$
Use each realization's own clock. The finite kernel has $K_N'(v)=-J_2 v+O_N(v^3)$ with $J_2=\sum_j w_j\Omega_j^2$, while the exponential has $K_D'(0+)=-\Lambda^2$, $\Lambda=100$. For $s=\phi v$, the moments of $1-v^{1/4}$ on $[0,1]$ are $1/5$ and $1/15$ at orders one and two. Differentiation therefore gives
$$
\begin{aligned}
 \delta Z_N&=-J_2 C^2 L\,\phi^{3/2}/15+O_N(\phi^{7/4}),&
 \delta Z_D&=-\Lambda^2 C L\,\phi^{5/4}/5+O(\phi^{3/2}),\\
 \delta E_{b,N}&\sim-2J_2 C^2 L\,\phi^{5/2}/75,&
 \delta E_{b,D}&\sim-4\Lambda^2 C L\,\phi^{9/4}/45.
\end{aligned}
$$
The extra quarter power at fixed $N$ suppresses the sensitivity even if $K_N(0)$ is very close to $\Lambda$. The growing second moment precludes extrapolating this expansion uniformly in $N$.

## Resolving the first spectral timescale

Fix $T=6$ and $\Delta=2\pi/T$, with $\Omega_j=\Delta(j+1/2)$, $w_j=4\Lambda^2/[T(\Lambda^2+\Omega_j^2)]$, $0\le j<N$. Send $N\to\infty$ and $\phi\downarrow0$ keeping $z=N\Delta C\phi^{1/4}>0$ fixed. Write $r_j=(j+1/2)/N$. For bounded $b\ge0$,
$$
 -\frac{K_N'(b/(N\Delta))}{\Lambda^2}
 =\frac{2}{\pi N}\sum_j \frac{\sin(b r_j)}{r_j}
  \frac{\Omega_j^2}{\Omega_j^2+\Lambda^2}
 \longrightarrow \frac{2}{\pi}\operatorname{Si}(b),
 \qquad \operatorname{Si}(b)=\int_0^b\frac{\sin y}{y}\,dy .
$$
The absolute error is at most
$$
 \frac2\pi\left(\frac{b^3}{72N^2}+\frac{bT\Lambda}{4N}\right).
$$
Indeed $\sin(br)/r=\int_0^b\cos(yr)\,dy$ has second derivative bounded by $b^3/3$, giving the midpoint term. The other term follows from $\sum_j w_j\le\Lambda$.

The scaled lag is $z(1-v^{1/4})+o(1)$ uniformly on $0\le v\le1$, and its variation is $Lz(1-v^{1/4})+o(1)$. The uniform kernel estimate permits passage to the limit. Set $t=1-v^{1/4}$ to obtain
$$
 \boxed{\displaystyle\frac{\delta Z_N}{\delta Z_D}\to
 F(z)=\frac{40}{\pi}\int_0^1 t(1-t)^3\operatorname{Si}(zt)\,dt},\qquad
 \frac{\delta E_{b,N}}{\delta E_{b,D}}\to F_E(z)=9\int_0^1 y^8 F(zy)\,dy .
$$
The energy limit uses $s=\phi y^4$ and dominated convergence by the same uniform bounds. For the response using only the **leading** clock and leading exponential denominator, the discrete kernel estimate integrates to $z^3/(504\pi N^2)+zT\Lambda/(6\pi N)$. This excludes clock errors and later dynamics.

The transition has no overshoot. Differentiating and integrating the elementary sine moment gives
$$
 F'(z)=\frac{240}{\pi z^6}\left[z^2+z\sin z-4(1-\cos z)\right].
$$
The bracket and its first three derivatives vanish at zero. Its fourth derivative $z\sin z$ is positive up to $\pi$. Beyond $\pi$ its first derivative is at least $z-3>0$. Thus $F$ increases from zero with slope $2/(3\pi)$ and tends to one by the bounded sine integral and its limit $\pi/2$. Averaging gives $0<F_E(z)<F(z)<1$, with $F_E$ increasing to one as well.

| Fraction of exponential sensitivity in the joint limit | $z$ for $Z$ | $z$ for $E_b$ |
|---|---:|---:|
| 50% | 2.5391 | 2.8277 |
| 90% | 6.3590 | 7.1891 |
| 99% | 13.6353 | 15.5543 |

[check_crossover.py](check_crossover.py) checks the moments, derivative identity and numerical integrals, including the leading-clock estimate against finite sums. These results concern the immediate onset of a homogeneous variation. The table gives no error guarantee at transfer exit, at the turn or for a spatial mode.
