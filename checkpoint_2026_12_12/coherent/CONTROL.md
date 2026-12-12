# How much of a finite pulse can a bounded receiver keep coherent?

During this launch the storage and bath both contribute radiation pressure, all incident energy stays on the shell and the trajectory is independent of the split. Use wall proper time $t$ and let $J=a^2j$ be the comoving input amplitude. Set $E(t)=\int_0^t J^2\,ds$. For each fixed real square-integrable input we can optimize the coherent part of this energy without solving for an alternative geometry.

**The best scalar controller already attains the upper bound for the entire class of real receivers below.** It works at the coupling limit when the signal is too strong for the stored amplitude. Otherwise it matches the input exactly. No finite coupling limit gives perfect capture from vacuum over a finite interval of positive incident energy.

This switching prescription has a precedent in [Chatterjee, Soh and Eichenfield](https://arxiv.org/pdf/2011.05667v1), Eqs. (21)–(26) and (32)–(40). For a nonnegative input identify their incident rate with $J^2$, their real resonator amplitude with $-X/\sqrt2$, their coupling rate with $2f^2$ and their intrinsic loss with zero. Here the intensity missed by the coherent coordinate becomes bath energy on the shell. No quantum state preparation is inferred.

## An attainable bound, including extra modes

Allow any finite real vector $X$, initially zero, with stored energy $|X|^2/2$. In the scalar case write $Y=J-f X$ and
$$
\dot X=2fJ-f^2 X,\qquad \dot S=Y^2,\qquad S(0)=0 .
$$
In the vector extension let $A$ be skew symmetric and $X\cdot d\ge0$. Take
$$
\dot X=A X+2fJ-f(f\cdot X)-d,\qquad
\dot S=(J-f\cdot X)^2+X\cdot d,\qquad |f|\le F .
$$
The limit $F$ bounds the norm of the coupling to the **single** incident channel. Adding an independent input, using an energy-bearing controller, recovering previously lost bath energy, or changing the pressure during reception requires a different comparison. Assume an absolutely continuous evolution with the stated equations almost everywhere.

The work identity is $|X|^2/2+S=E$. At $r=|X|>0$, only the component $h=f\cdot X/r$ contributes to coherent input. Therefore, with $b=|J|$,
$$
\dot r\le g(t,r)=\max_{0\le q\le F}(2qb-q^2r)
=\begin{cases}
2Fb-F^2r,& Fr\le b,\\
b^2/r,& Fr>b .
\end{cases}
$$
At $r=0$ the first branch applies. The comparison holds almost everywhere also on the zero set of the absolutely continuous norm, where its derivative vanishes almost everywhere.

Solve $\dot u=g(t,u)$ with $u(0)=0$. The right side is nonnegative, measurable in time, bounded by $2F b$ and nonincreasing and $F^2$-Lipschitz in $u\ge0$ as a maximum of affine functions. There is a unique nonnegative absolutely continuous solution. On $r>u$, $(r-u)'\le0$, so the positive part stays zero. The solution is attained by the scalar receiver $X=u$ with
$$
f=\operatorname{sgn}(J)\min(F,b/u).
$$
At $u=0$ set $f=F\operatorname{sgn}(J)$, taking zero at $J=0$. No division by zero is needed to evolve $u$. The control uses the instantaneous signed input, permits arbitrarily fast switching and accounts for no cost of measurement or tuning. On the positive [original mixing interval](../drive/OVERLAP.md) it needs no sign reversal.

For $E(T)>0$ the optimal fraction and deposited bath energy are
$$
\boxed{\eta_F=\frac{u(T)^2}{2E(T)}=1-\frac{S_F(T)}{E(T)},\qquad
S_F(T)=\int_0^T (b-Fu)_+^2\,dt.}
$$
The subscript $+$ denotes the positive part. Integrating the square directly avoids a subtraction near perfect capture. A later increase in input amplitude can send the controller back to the capped branch.

The captured fraction increases strictly and continuously with $F\ge0$ for any nonzero pulse. Continuous dependence follows from the common local Lipschitz and integrable bounds for bounded $F$. For $F_2>F_1$, the optimal right sides are ordered. Their difference evaluated at $u_1$ is strictly positive on $b>F_1u_1$, which has positive measure. Otherwise $u_1'\le F_1^2u_1$ almost everywhere would force both $u_1$ and $b$ to vanish. The difference $u_2-u_1$ obeys a lower differential bound with this positive forcing and damping at most $F_2^2$. It is strictly positive at the end. This justifies bracketing a coupling threshold by bisection.

## A universal loss floor from any prefix

Along any realized scalar history, including the optimum,
$$
X(t)=2\int_0^t f(s)J(s)\exp\left(-\int_s^t f(v)^2\,dv\right)ds.
$$
Cauchy–Schwarz and integration of the squared kernel give $X(t)^2/2\le E(t)(1-\exp(-2F^2t))$. The constant for one fixed endpoint is sharp over input shapes, by taking $f=F$ and an exponentially rising $J(s)\propto \exp(F^2s)$. The radial comparison and monotonicity of $S$ now give, for every receiver above,
$$
\boxed{S(T)\ge\max_{0\le t\le T} E(t)\exp(-2F^2t).}
$$
Taking $t=T$ proves strict loss for a nonzero finite pulse. An early concentration of incident energy can make an earlier bound much stronger.

## A bound for every mixing angle of the two-mode launch

Use the decimal inputs and donor variables of the [launch enclosure](../drive/GEOMETRY.md). Its only material bound $0\le K\le2r$ holds for pure radiation, with $K=4r/3$. At donor time $s_*=0.00085$ set $y=1+z(s_*)$ where $z$ is the squared Euclidean norm of the donor mode state, initially one with zero velocities.

The [rational checker](check_control.py) gives $1.26<y<1.66$ for the full circle of initial angles. It evaluates the degree-96 Taylor polynomial of $\exp(s_*L)$ on the two initial position columns of the donor generator $L$. The maximum absolute row sum of $s_*L$ is below 16, so the omitted row sum is bounded by $16^{97}/[97!(1-16/98)]<10^{-34}$. The two-column polynomial Gram matrix has eigenvalues strictly between 0.2601 and 0.6599 by leading principal minors. The operator error is at most twice the omitted row sum, more than sufficient for the stated bounds.

For clarity, write $l=\exp\lambda$ for the donor rapidity factor and $D_R=\sqrt{1+R^2}$. Throughout the prefix $1+z(s)\ge y$, so
$$
B_s=(D_R l/2-E_0/R^2)(1+z(s))>4.233y,\qquad
t_*\le\frac{0.00085(4.7)(1.016)}{4.233 y}.
$$
At the prefix endpoint $1<ly/2\le0.912y$. Substituting into the donor mass formula with $m=E_0y/2$ and $\beta_R=D_R(ly/2+2/(ly))/2$ gives
$$
\mu_*=4m(\beta_R-m/R^2)<4.261 y^2+5.175 .
$$
Here $4.68<R<4.71$, $D_R<4.82$ and $1.79<l<1.824$. The mass loss equation $-\dot\mu=2(1+e+H)J^2$ relates the prefix energy to the total. Use $0.983<1+e+H<1.016$, $\mu(0)=22.09$ and $\mu(T)>9.2$. Then
$$
\frac{E(t_*)}{E(T)}\ge
\frac{0.983\,[22.09-4.261 y^2-5.175]}{1.016(12.89)} .
$$
At $F\le34$, multiply this last expression by the lower bound for $\exp(-2F^2t_*)$ using the upper time estimate and $F=34$. Its logarithm is concave in $y$, as the log of a positive concave quadratic plus a negative multiple of $1/y$. The product therefore has its minimum at an endpoint. Rational Taylor bounds at both endpoints give
$$
\boxed{S(T)/E(T)>0.102\quad\text{whenever}\quad F\le34.}
$$
The limit 34 uses the model normalization and is a sufficient obstruction, with no claim of sharpness. This calculation concerns the full two-mode family. It makes no extrapolation from sampled angles or assumption about the sign of the signal.

## How the initial rise controls loss at large coupling

Suppose $b(t)=c t^m+O(t^{m+1})$ near zero with $c>0$, integer $m\ge0$, the corresponding differentiated expansion, and bounded input on the rest of the pulse. For $m=0$ assume bounded derivative near zero. Use $z=F^2 t$ in this paragraph. At the cap,
$$
Fu(t)=2F^2\int_0^t e^{-F^2(t-s)}b(s)\,ds
=2cF^{-2m}G_m(z)+O(F^{-2m-2}),\qquad
G_m(z)=\int_0^z e^{s-z}s^m ds .
$$
Let $z_m$ solve $2G_m(z_m)=z_m^m$ for $z_m>0$. The ratio $2G_m(z)/z^m=2\int_0^z e^{-s}(1-s/z)^m ds$ rises strictly from zero to two with positive derivative. At the root the derivative of $2G_m(z)-z^m$ is $z_m^m(1-m/z_m)>0$. Hence $z_m>m$.

The cap is initially active. On bounded $z$ intervals the ratio $Fu/b$ of the capped solution has the displayed limiting ratio with uniform $O(F^{-2})$ error, by factoring the relative $O(t)$ error in the input. Its first crossing therefore occurs at $t_c=(z_m+O(F^{-2}))/F^2$. At any equality $Fu=b$ later in a sufficiently small fixed onset interval, $(Fu-b)'=F^2 b-b'>0$ for large $F$, because $b'/b=m/t+O(1)$ and $z_m>m$. There is no downward recrossing there. At the end of that interval $u$ is bounded below independently of large $F$, since after matching $(u^2/2)'=b^2$. Monotonicity of $u$ and boundedness of $b$ then ensure matching through the rest of the pulse.

All optimal loss for large $F$ has thus occurred by $t_c$, when $u=b/F$. Subtracting its stored energy from the incident integral gives
$$
S_F(T)=c^2 F^{-4m-2}\left[z_m^{2m}
\left(\frac{z_m}{2m+1}-\frac12\right)+O(F^{-2})\right].
$$
The leading constant is positive, equivalently the integral of $(z^m-2G_m(z))^2$ from zero to $z_m$. For a linear onset, $z_1\approx1.59362426$ and the coefficient is about 0.07925725. For a cubic onset, $z_3\approx3.53993735$ and the coefficient is about 11.226765. The checker uses $G_0=1-e^{-z}$ and $G_m=z^m-mG_{m-1}$ to enclose these numbers.

The [two-mode onset](../drive/VACUUM.md) gives $m=1$ on the original launch arc and $m=3$ at the exceptional angles where the linear coefficient vanishes. Multiplying the local amplitude by $a^2$ preserves this order. Thus the asymptotic powers of loss are $F^{-6}$ and $F^{-14}$ respectively for fixed angles. These are large-coupling limits. The estimates are not uniform near a vanishing linear coefficient and do not supply a numerical threshold at moderate coupling.

## A sharp loss ceiling from a bound on the rise of the signal

There is also a finite-coupling result, uniform even when the leading Taylor coefficient vanishes. Assume $F>0$, $b(0)=0$ and $b=|J|$ absolutely continuous with $b'\le L_b$ almost everywhere, $L_b>0$. The signal may fall arbitrarily fast. **The linear ramp $b=L_b t$ is worst for the optimal receiver** in the following sense.

Let $v$ be the optimal amplitude for this ramp, continued indefinitely. Up to its first match at $t_c=z_1/F^2$, $Fv=2L_b G_1(F^2 t)/F^2$. Thereafter the ramp stays matched since at equality $(Fv-L_bt)'=L_b(F^2t-1)>0$. The increasing $v$ maps $[0,\infty)$ onto itself. For any other admissible signal, the preceding input obeys $b(s)\ge[b(t)-L_b(t-s)]_+$ for $0\le s\le t$. Comparison with that delayed ramp, using monotonicity of the optimal rate in $b$, gives
$$
u(t)\ge v(b(t)/L_b),\qquad b(t)\le B(u(t)),\qquad B(u)=L_b v^{-1}(u).
$$
Above $u=v(t_c)$ this forces matching because $B(u)\le Fu$. At smaller amplitudes the bath energy gained per unit increase of $u$ on the capped branch is
$$
Q(b,u)=\frac{(b-Fu)^2}{F(2b-Fu)},\qquad
\partial_b Q=\frac{2b(b-Fu)}{F(2b-Fu)^2}\ge0\qquad (b>Fu).
$$
Extend $Q$ by zero when matched. Then $S_F'=Q(b,u)u'\le Q(B(u),u)u'$, also when both derivatives vanish. Integration in $u$ up to $v(t_c)$ bounds the total loss by exactly the loss of the ramp. Substituting its energy and amplitude at the match gives
$$
\boxed{S_F(T)\le \frac{L_b^2}{F^6}z_1^2\left(\frac{z_1}{3}-\frac12\right)
<0.079258\frac{L_b^2}{F^6}.}
$$
Equality in the first inequality holds for a linear ramp lasting at least $t_c$. The bound allows repeated switches and sign changes.

## Every donor angle clears both necessary tests at cap 160

We now bound the rise using only the [launch enclosure](../drive/GEOMETRY.md) and exact model constants. Write $q=-G^Tv$, with $v$ here the donor velocity vector, $W=1+e+H$, $\sigma=ds/dt$ and $J=Cq$. Then
$$
\sigma=\frac{B_s}{aW}<1.91,\qquad C=\sqrt{E_0/a}\,\frac{B_s}{W}<4.09,\qquad
\frac{dq}{ds}=G^T\Omega X_d-\tfrac12 |G|^2 q ,
$$
where $X_d$ is the donor position vector. In particular $|q|\le |G|<135$ and $d|q|/ds\le |\Omega G|<713000$ almost everywhere. Only an upper bound on the derivative of $|q|$ is needed.

In $B_s=(D_R l/2-E_0/R^2)(1+z)$ the factors $l$ and $1+z$ decrease or stay constant. With $dR/ds<3.2$ this gives $dB_s/ds\le 2(0.912+2E_0/4.68^3)3.2<6$. During radiation loading the wall equations and constraint give $\dot W=-a^{-2}-2(W-1)^2$. Consequently
$$
\dot C/C=-H/2+\sigma\,(dB_s/ds)/B_s-\dot W/W<2.8,\qquad
\frac{d|J|}{dt}\le4.09(2.8\cdot135+1.91\cdot713000)<5.6\times10^6 .
$$
The two-mode launch starts with zero signal, so the ramp bound applies.

To bound the final mass, let $M=\exp(s_*L)$ for the same prefix as before. The [checker](check_control.py) rounds all four columns of the Taylor polynomial down to ten decimal places, obtaining $U$ with operator error $\delta<10^{-9}$. Since $M$ is contractive, $\|M^3-U^3\|_2\le3\delta(1+\delta)^2<10^{-8}$. The Frobenius norm of $U^3$ is below $0.0699$, so after nine prefixes the squared state norm is below $0.07^6<10^{-6}$. Nine prefixes end before cutoff and $z$ is nonincreasing. Thus $0.895\le l(1+z)/2<1$ at cutoff. The donor mass formula gives
$$
\mu(T)\le2E_0(1.000001)
\left[4.82\frac{0.895+1/0.895}{2}-\frac{E_0}{2(4.71)^2}\right]<9.45,
\qquad E(T)>\frac{22.09-9.45}{2(1.016)}>6.2 .
$$

The resulting uniform guarantees for optimal capture are

| Coupling cap at least | Coherent fraction greater than |
|---:|---:|
| 160 | 97.6% |
| 200 | 99.37% |
| 400 | 99.99% |
| 800 | 99.99984% |

For $F\ge160$ the loss bound gives $S_F(T)<0.14815$. To check the [ideal and barrier tests](GATE.md), now use their notation $y=a(T)^{-2}$ and $z=a^{-2}$ for the post-pulse radius variable. Take $z=0.051$ and $d=z^2-y^2$. At this single witness both polynomials are strictly negative, using $|H_0|<0.017$, $e_0<0.016$, $4.699<a(T)\le4.7$, $\mu<9.45$, $S=S_F(T)$ and $V_b=0.01272$.
$$
\begin{aligned}
P_S(z)&=H_0^2+[\mu+2(1+e_0)S]d+S^2d^2-(z-y)<-0.00004,\\
(V_b+Sz^2)(2+V_b+Sz^2)+\mu z^2-z&<-0.000038 .
\end{aligned}
$$
Together with the [uniform requirement above 94.452%](MODEL.md), this brackets the ordinary ideal capture threshold in coupling units for **each** angle between 34 and 160. The ideal test permits a favorable pressure history at the upper end. Clearing the additional barrier test leaves the actual scalar transfer, its dissipation and the subsequent expansion to be determined.
