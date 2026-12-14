# The first return exceeds simultaneous absorption

**Result in the prescribed homogeneous model.** Let $E_b$ be the internal oscillator energy per comoving volume. Take the same two-mode launches, initially quiet oscillators, instantaneous guarded receiver, potential and isolation after cutoff as in the [first turn calculation](../../checkpoint_2026_12_13/bath/TURN.md). Use conformal time $\eta$ from cutoff. Then
$$
\boxed{\displaystyle E_b(5.9)-E_b(6.056)>
\begin{cases}
3.2\times10^{-6} & \text{original spectrum},\\
2.3\times10^{-6} & \text{allowed mixtures}.
\end{cases}}
$$
The [mixture conditions](SPECTRA.md) include spectra without any common period. The original spectrum has return time six and at least 16,384 frequencies. The shell expands throughout this window. The earlier [gross return estimate](../tensor/RETURN_WORK.md) counted only intervals of negative reservoir power. Here all power of either sign counts. This is a bound on **net** energy returned to the scalar in comoving model units. It says nothing about the sign over an entire cycle or about a gravitational wave source.

## A bound from the radius

Primes denote conformal derivatives and dots denote proper time derivatives. Set $c=a/4.7$, $d\eta=dt/c$, $H=\dot a/a$, and $Y=1-1/c$. From the [evolution equations](../../checkpoint_2026_12_13/bath/TURN.md), $Y'=H$. Put $r=4.7$, $m=9.391$ and use the lower bound $\mu>m$ on the exterior mass parameter. Then
$$
Y''=c\dot H\le\frac{1-Y}{r^2}-\frac{2m(1-Y)^3}{r^4}
\le a_0+b_0Y,\qquad a_0=r^{-2}-2m r^{-4},\quad b_0=6m r^{-4}-r^{-2}.
$$
The last inequality uses the tangent at zero of a concave cubic on $Y<1$. Both constants are positive. During contraction $\dot H\le a_0$ because $a^2<4\mu$. Since initially $H<-0.0134$ and $c\le1$, the conformal time of the first turn obeys $\eta_b>1.97$.

At that turn $Y\le0$, $Y'=0$. The positive Green function $\sinh(\sqrt{b_0}x)/\sqrt{b_0}$ for $x>0$ bounds $Y$ thereafter by
$$
\frac{a_0}{b_0}\left(\cosh[\sqrt{b_0}(\eta-\eta_b)]-1\right).
$$
Through $\eta=6.056$ this gives $c<1.07$. We also have $c>0.966$ from the [expansion proof](../tensor/ECHO.md). On $J=[5.9,6.056]$, $H\ge0$, $H\le0.01332(5.5)$ and $(\log c)'=cH$, so $c_{\rm end}/c_{\rm start}<1.015$.

## Bound the integrated momentum using its final value

After the field clears the shoulder, write $g=\sqrt8$, $P=c^3\dot\phi$, $f=gP/c^2$, $F_s=-V_\phi$. Use the full past drive $f$ including its earlier variable coupling. By [the kernel estimate](SPECTRA.md), put
$$
Z=K_0*f,\qquad Z_N=K*f=Z-Q*f+\epsilon,
\qquad |\epsilon|\le0.0025(0.162)
$$
where the products are causal convolutions from cutoff. Then
$$
P'=c^4F_s-g Z_N,\qquad Z'=100(f-Z),\qquad
L=P-gZ/100,\qquad L'=c^4F_s-8P/c^2+g(Q*f-\epsilon).
$$
Here $0.0025(3.13)<F_s<0.008$. The [cone bound](../tensor/RETURN_WORK.md) gives $D P\le L\le P$ for $\eta\ge0.41$ with $D=0.8868$. Indeed $0\le Z/P\le22$ and its derivative is below $-50$ between 4 and 22, since $c^4F_s+g(Q*f-\epsilon)>0$. This uses only $Q*f\ge0$.

Through $\eta=5.9$, the integrated mass of $Q$ on the available lags is below $\exp(-9.4)<0.0001$. Since $P\ge L$ and $L<0.028$ at shoulder exit before $\eta=0.046$, integrate
$$
L'\le B+2.829(0.162)(0.0025+0.0001)-8L/1.07^2,\qquad B=0.008(1.07)^4.
$$
The surviving fraction of the initial term is below $2^{-40}$. Thus $P(5.9)<0.00189$.

Now put $t=\eta-5.9$ only for the following integration, $T=0.156$, $p=P(6.056)$, $k=9.7$, $A=0.00566$. On $J$,
$$
L'+kL\ge A+g(Q*f)
$$
because $kD(0.966)^2>8$. Integrate **backward** from $L(T)\le p$ in the shifted coordinate. The positive forcing reduces the possible earlier momentum given the endpoint. Integrating that upper bound over $0\le t\le T$ gives
$$
D\int_J P\,d\eta\le C p-\frac{A(C-T)+g W}{k},\quad
C=\frac{e^{kT}-1}{k},\quad
W=\int_0^T(e^{kt}-1)(Q*f)(5.9+t)\,dt .
$$
All inputs to $W$ are nonnegative. By shoulder exit the drive area is at least $0.00123$, since $f\,d\eta=g\,d\phi$ and the early $g\ge1$.

## The weight of an early input

Each early input contributes a shifted exponential with center $y\in[0.094,0.152]$, or $[0.100,0.146]$ for the original spectrum. On a cell $u\le y\le v$, write $x=t-y$, restrict to $-u\le x\le d=T-v$ and use $t\ge u+x$. Thus the weighted integral per unit area is at least
$$
\int_{-u}^{d}(e^{k(u+x)}-1)100e^{-100|x|}\,dx
=\frac{100(e^{ku}-e^{-100u})}{100+k}
+\frac{100(e^{ku}-e^{ku-(100-k)d})}{100-k}
-2+e^{-100u}+e^{-100d}.
$$

| Spectrum | Cell endpoints | Common lower bound $M$ |
|---|---|---:|
| Mixtures | 0.094, 0.120, 0.137, 0.152 | 2.94 |
| Original | 0.100, 0.125, 0.146 | 3.18 |

In particular $W\ge M(0.00123)$ even for the mixtures, since the fractions sum to one.

## Count absorption and return together

The comoving work equation $E_b'=fZ_N$ now gives
$$
-E_b'=\left(\frac{P^2}{2c^2}\right)'+\frac{P^2 c'}{c^3}-c^2 F_sP .
$$
Expansion makes the middle term nonnegative. Multiply the integrated equation by $c_{\rm end}^2$, and use $c_{\rm end}^2c^2 F_s\le B$. With $\Delta=E_b(5.9)-E_b(6.056)$,
$$
c_{\rm end}^2\Delta\ge
\frac{p^2}2-\frac{(1.015\cdot0.00189)^2}2
-\frac{B}{D}\left[Cp-\frac{A(C-T)+2.828(0.00123) M}{k}\right].
$$
Complete the square by minimizing at $p=BC/D$. The resulting lower bound is positive. Dividing by $1.07^2$ yields the two claims. The [rational checker](check_net.py) encloses the exponentials by Taylor series with a geometric remainder. It uses a lower bound for $C$ in the constant term and an upper bound in the subtracted square. The calculation needs no fitted trajectory or estimated endpoint momentum.
