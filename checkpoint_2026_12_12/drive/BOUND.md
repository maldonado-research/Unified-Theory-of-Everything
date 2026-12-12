# A bound on the energy that can drive a bounce

**Result.** Use the [two-mode launch](GEOMETRY.md), the [driven shell](MODEL.md) starting in vacuum and its stated no-return continuation. For every donor mixing angle, the shell contracts throughout illumination and cannot subsequently bounce while those equations hold. The result holds for the chosen $\epsilon=1/32$, $\delta=10^{-3}$ and more generally for $0<\epsilon\le1/32$, $\Lambda=\epsilon/\delta\le64$. This is a sufficient range. We do not claim a critical value. For $\Lambda\le52$ the scalar cannot even reach the first barrier before the contracting shell reaches $a=\sqrt{2\mu}$.

The energy required for expansion can be present on the shell but unavailable to the scalar. We first bound the energy outside the part that only gains comoving energy. Then we use the gravity equation. The proof allows any fixed drive direction $v$ in the passive disk in [the model](MODEL.md), including the matched direction used in the simulations.

## Step 1. Bound the energy outside the bath

Time $t$ is measured on the shell from first light. $T$ is the end of illumination. Define

$$
\rho=r-|x|^2/2,\quad S=a^4\rho,\quad
W=e-\rho=V+u^2/2+|x|^2/2 .
$$

Here $V\ge0$, $r\ge0$, $\rho\ge0$, $|x|\le\sqrt{2W}$ and $P=p-r/3=-fh\cdot x$. The [launch enclosure](GEOMETRY.md) gives $H<0$, $|H|<0.017$, $T<0.01$, $e<0.016$. In particular $\dot e=j^2-3H(u^2+K)\ge j^2$ while contracting. The two estimates we need are

$$
|P|\le \epsilon\sqrt{2eW},\qquad
f|v\cdot x|\le \Lambda\sqrt{2eW}.
$$

Subtract the bath equation from the energy equation. With $R_s=\operatorname{diag}(1,1,0)$,

$$
\begin{aligned}
\dot W
&=-3H(u^2+2|x|^2/3+P)-2fj\,v\cdot x-f^2x^TR_s x\\
&\le 6|H| W+3\epsilon |H|\sqrt{2eW}
+2\Lambda |j|\sqrt{2eW}.
\end{aligned}
$$

The scalar force cancels from this balance. The estimate does not require weak scalar coupling. Set $c=3\epsilon/\sqrt2$. Taking the square root and using $H\le0$ gives

$$
\frac{d}{dt}(a^3\sqrt W)\le a^3\sqrt e\,(c |H|+\sqrt2\Lambda |j|).
$$

At zeros one can apply the inequality to $\sqrt{W+\xi}$ for $\xi>0$ and send $\xi$ to zero after integration. Cauchy–Schwarz and $\dot e\ge j^2$ give $\int_0^t\sqrt e\,|j|\,dt'\le\sqrt{t\int_0^t e\dot e\,dt'}=e(t)\sqrt{t/2}$. Thus, from $W(0)=0$ and $I=\int_0^t |H|\,dt'$,

$$
\boxed{\sqrt{W(t)}\le\sqrt{e(t)}\,\exp(3I)
  \left[c I+\Lambda\sqrt{t e(t)}\right].}
$$

This estimate includes every prefix of the signed pulse. The factor in front of $\sqrt{e(t)}$ on the right, including the bracket, is bounded above by

$$
B(\Lambda)=\frac{(2.122/32)(0.00017)+0.01265\,\Lambda}{1-3(0.00017)} .
$$

Here $\exp(z)\le1/(1-z)$ for $0\le z<1$. For the reference parameters $W/e<0.157$ whenever $e>0$ during illumination. Even this conservative bound forces most energy into the bath. The [numerical values](TESTS.md) are much smaller.

## Step 2. A sign that cannot reverse after the pulse

Let $k=4-3\sqrt2/32$. Since $3K\ge k r\ge k\rho$ and $e\ge0$,

$$
\mathcal M=2\mu+kS-a^2,\qquad a^4\dot H\le-\mathcal M-a^4 j^2 .
$$

During illumination, $\mu$ falls, so monotonicity of $S$ alone does not suffice. Substitute the junction constraint into the margin to obtain

$$
\frac{\mathcal M}{a^2}=1+2a^2H^2
 -a^2[(4-k)e+2e^2+kW] .
$$

Use $a\le4.7$, $4-k<0.133$, $k<3.868$ and the first step. For all angles, including the end of the pulse,

$$
\frac{\mathcal M}{a^2}\ge
1-4.7^2(0.016)\left[0.133+0.032+3.868 B(\Lambda)^2\right].
$$

The right hand side exceeds 0.72 at $\Lambda=31.25$ and 0.04 at 64. After illumination, $\mu$ stays fixed, $S$ never decreases and $a^2$ decreases as long as $H<0$. Thus the positive margin persists and $\dot H<0$ rules out any first return to $H=0$. This argument applies regardless of later redistribution between the scalar and response variables as long as the stated pressure, energy and bath bounds persist.

## Step 3. Compare to the scalar barrier

After illumination $\dot e\le6|H|e$ implies $a^3\sqrt e\le a(T)^3\sqrt{e(T)}$. Integrate the same square-root estimate with $j=0$ to get

$$
W(t)\le\left(\frac{a(T)}{a(t)}\right)^6 e(T)
\left[B(\Lambda)+c\log\frac{a(T)}{a(t)}\right]^2 .
$$

If the radius is still at least $a_\dagger=\sqrt{2\mu}$ then $a>4.28$ since $\mu>9.2$. The ratio of radii is at most $4.7/4.28$ and its logarithm is below 0.10. For the reference law this gives $W<0.00454$. At $\Lambda=52$ the upper bound is below 0.0124. Both bounds also hold during illumination by Step 1. The first barrier has $V(0.0012)=0.01272$. By continuity the field starting at zero cannot cross it in this range. This also covers the adjusted coupling since the field cannot reach its switch.

If $a(T)\le a_\dagger$, the post-pulse interval above the threshold is empty. Otherwise the threshold is reached in finite time in the formal model. Indeed $H\le H(T)<0$ puts an upper bound on the time to it. On this interval the radius is bounded away from zero and the energy estimate bounds $u,r,x$. The constraint bounds $H$ and integration bounds $\phi$ and the linear memories. Positive material energy cannot reach zero in finite time on a bounded regular interval. The equations therefore continue up to the threshold. At smaller radii the margin still excludes a bounce but the barrier estimate need not persist.

[Exact checks](check_bound.py) verify the identities and outward rounding. The argument does not address extra incident or reflected power, an alternative stress, a different initial energy, a different donor spectrum or a failure of the effective junction equations. A change to any of these premises requires a new calculation.
