# A local trigger with enough time to climb

**Claim.** For either [material law](MODEL.md), all angles of the [two-mode launch](../coherent/ANGLES.md) with the [smooth writer](WRITE.md) at $F\ge220$ reach the far end of the shoulder within 0.044 wall time units of cutoff. At that point $a>4.69$, $0<-H<0.0149$, $0<u<0.028$ and $e-V<0.00037$. These are the inputs to the [turn and return proof](RETURN.md).

The proof allows a range of coefficients. Let $L=k[D-\zeta(D+\rho)]$ leave $D$ and enter $\rho$, with $0<\zeta<1$. Use $M=1$ for the unscaled rule or $M=(4.7/a)^2$ for the volume rule. Put $z=D/M^2$. Let $g$ be the fraction of the field interval reserved for the starter alone. The following intervals are simultaneous, in model units.

| Parameter | Allowed values |
|---|---|
| Bath exchange rate $k$ | 0 to 0.19 |
| Density threshold $z_0$ | $[2.40,2.75]\times10^{-6}$, extended down to $2.30\times10^{-6}$ if $k=0$ |
| Density rise width $\ell$ | $0<\ell\le 3\times10^{-7}$ |
| Initial force coefficient $P$ | 20 to 100 |
| Reserved fraction $g$ | 0 to 0.04 |

Here $P$ multiplies the stored amplitude. It supplies no independent energy. The proof uses no prescribed start time or measured donor angle. It assumes the coefficients of the local equations are known and instantaneous. The decay rate of the store is fixed at $\lambda=0.01$.

## The switch cannot fire during writing

Until the switch, $\phi=u=0$ is the unique scalar solution starting from zero. Indeed the field term of $b$ vanishes there, $V'(0)=0$ and the equations are locally Lipschitz. Consider the radiation-only solution provisionally. Bath exchange preserves the sum and keeps both densities nonnegative. At cutoff time $T$, the writer gives $x_0^2/2>0.9955e_0$ and the radiation enclosure gives $T<0.00882$, $0.01300<e_0<0.01303$ and $0.01340<-H_0<0.01348$. In particular $0.16088<x_0<0.16144$.

During loading, $a^4 e$ and $a^4(D+\rho)$ are nondecreasing and $a$ decreases. Integrating $(a^4D)'=a^4(\lambda x^2-L)$ yields
$$
z\le D\le (2\lambda+0.0045k)T e_0<z_0
$$
throughout the pulse, with the lower threshold permitted for $k=0$. This closes the provisional assumption for the actual receiver. A controller with $P=0$ would stay on the zero-field solution even after the pulse.

## A short interval around activation

Reset the time coordinate to zero at cutoff for analysis only. There is no subsequent incident power. With $R=x^2/2+D+\rho$, the evolution gives $\dot e=-H(3u^2+4R)$. On $0\le t\le0.044$ we have
$$
4.69<a\le4.7,\quad 0.005<-H<0.017,\quad e<E=0.013089,\quad |x|,|u|<0.162 .
$$
For a first exit, $a\ge4.699(1-0.017t)$, $e\le0.01303/(1-6\cdot0.017t)$ and $-6(1+E)E\le\dot H\le1/4.69^2$ since $a^2>2\mu$. These improve the assumed box. The volume scale satisfies $1\le M<1.0043$, $M^2<1.009$.

Both triggers obey $\dot z\ge\lambda x^2/M^2-kz$. Before activation $\dot x=(-2H-\lambda)x\ge0$, so
$$
\dot z\ge0.01(0.16088)^2/1.009-0.19(2.75\times10^{-6}) .
$$
Even from zero this reaches the largest threshold within 0.0108. Denote onset by $t_i$. Use $W=0.00004$, $q=\mathrm{clip}(\phi/W,0,1)$, $v=\max(0,(q-g)/(1-g))$, $s(q)=3q^2-2q^3$ and $\chi=s(\mathrm{clip}((z-z_0)/\ell,0,1))$. The force is $bx$ with
$$
b=M\left[\frac{0.161}{W(1-g)}30 v^2(1-v)^2+P\chi(1-s(q))\right].
$$
The first profile has area 0.161 in field position before multiplying by $M$. Write $C(t)=\int_0^t(-2H-\lambda)dt'$. Then
$$
x(t)=e^{C(t)}x_0-\int_0^t e^{C(t)-C(v)} b(v)u(v)\,dv .
$$
For $t\le0.0165$ the exponential is at least one, its product with $M(v)$ is below 1.006 and the free growth of $x_0$ is below 0.000091.

## Leaving the zero-field solution

Set $q_1=g+0.1(1-g)\in[0.1,0.136]$, so $v=0.1$ there. On an increasing path through $q_1$ we have $x>0.1589$. Indeed the first profile has used only 0.00856 of its area and the starter contributes at most $100 W(0.136)$. Thus $\dot z>0$ for $z\le z_0+\ell$ in this region. The gate reaches full strength within 0.00125 of onset unless $q=q_1$ comes first. It cannot cross this density boundary downward while in this region.

Here is a positivity check that avoids assuming an increasing path at onset. Work up to the first of $q=q_1$, $x=0.1589$ or 0.00125 elapsed since onset. From $|u|<0.162$, $|\phi|<0.0012$ in this interval even allowing negative motion. Hence $|V'|\le106000|\phi|$ by the inherited cubic on this range (also for its radial extension). With $\tau=t-t_i$, $U=\sup_{[t_i,t]}|u|$, and $B(t)=\int_{t_i}^t b x\,dv$, integration gives
$$
|u(t)-B(t)|\le(\tau+53000\tau^2)U .
$$
The factor is below $1/2$. While $x\ge0.1589$ the forcing integral is nondecreasing and strictly positive after onset since $\dot z>0$ at the threshold. Taking the supremum first gives $U\le B(t)/(1-\tau-53000\tau^2)$, hence $u(t)>0$. The area estimate now excludes $x=0.1589$. If $q=q_1$ has not yet been reached, the fully open force gives
$$
\dot u\ge20(0.949)(0.1589)-53000 W(0.136)-0.162>2.56 .
$$
Thus the field reaches $q=q_1$ within another 0.0021. The same area estimate keeps $x>0.1589$ until then.

## Ending the transfer by field position

Continue while $u>0$ and $q_1\le q\le1$. The integral for $x$ and $0\le\chi\le1$ give
$$
-0.0032<0.16088-1.006(0.161+100 W/2)\le x
\le x_0+0.000091-0.161(0.00856)<x_0-0.00127 .
$$
Consequently $|x|<x_0-0.00127$ even if $x$ changes sign. For $J_\phi=V+u^2/2+x^2/2$,
$$
\dot J_\phi=-H(3u^2+2x^2)-\gamma u^2-\lambda x^2 .
$$
Since $\gamma=1$ here and $\int u^2dt=\int u\,d\phi\le0.162W$, this gives
$$
u^2/2\ge0.16088(0.00127)-0.00127^2/2
-0.162 W-0.01(0.162)^2(0.0165)-3V_b(W/w)^2>0.016^2/2 ,
$$
where $V_b=0.01272$ and $w=0.0012$. No stall is possible. The duration in this region is at most $0.9 W/0.016$. Summing the four time bounds gives less than 0.0165, closing the time assumption. At $q=1$ the full area gives $|x|<0.0032$. Until the shoulder ends, $b=0$ and $|x|<0.004$ as long as the climb continues.

## Clearing the crest and handing off to gravity

Up to time 0.044 the integral of $x^2$ is bounded on the asserted increasing path by $I_x=0.162^2(0.0165)+0.004^2(0.044)$. From onset through the crest the dissipated scalar energy is at most
$$
\int_0^w\sqrt{2(E-V)}\,d\phi<0.000135 .
$$
Therefore after transfer and through the climb,
$$
V+u^2/2>0.9955(0.013)-0.000135-\lambda I_x-0.004^2/2>0.01277.
$$
This excludes a first stall and bounds remaining time by $\int_0^w [2(0.01277-V)]^{-1/2}d\phi<0.0231$. The [checker](check_trigger.py) uses 16 monotone upper rectangles for both integrals and rounds square roots upward with integer arithmetic. At the crest $u>0.01$. On the shoulder $\dot u\ge-8u$, so the traversal takes less than 0.004. The total is below 0.044.

The potential drops by at most $0.008(0.00003)$ across the shoulder, so $A=e-V<0.00037$ and $u<0.028$. Put $I=0.000135+8(0.028)(0.00003)$, bounding $\int\gamma u^2 dt$ to this point. Integrating the total bath equation gives
$$
D+\rho<\frac{0.0045(0.01303)+I+\lambda I_x}{1-4(0.017)(0.044)}<0.00022 .
$$
Finally, $-H<0.01348+(1+E)[3I+2I_x+4(0.00022)(0.044)]<0.0149$. This establishes the inputs to the first row of [RETURN.md](RETURN.md), including when the two baths exchange heat in the stated range.
