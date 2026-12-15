# Smooth incoming waves cannot hide the whole trigger

Take the [guarded launch](../pulse/MARKER.md) and one degree $2\le\ell\le48$, with the initial variation per unit fractional marker contrast. Start at homogeneous activation with the unperturbed material velocity, uniform physical stores and no field perturbation. Allow a freely chosen incoming linear scalar wave. Suppose the local material expansion at equal proper times is required to have zero first variation **through the rise and across its saturation**. Then the required master trace has a strictly positive jump in its second time derivative at saturation. A twice continuously differentiable incoming profile in the vacuum triangle cannot do this.

This restriction uses the given piecewise cubic trigger. It applies to the rate-100 exponential and the finite reservoirs with $\sum\lambda_j^2\le101$ satisfying the [first-turn bounds](../../checkpoint_2026_12_13/bath/TURN.md). Smoothing the trigger, asking only for approximate hiding, or observing finitely many times changes the question.

## Jump forced by zero contrast

Use the Gaussian variables of [the inverse calculation](inversion.py). A dot is proper time differentiation, $[\,]$ denotes right limit minus left limit at trigger saturation, $h_m=4R/3$, $h=u^2+h_m$, $\beta=-(1+e)$, $K=k^2/a^2$, $q=k^2-3+6\mu/a^2$ and $k^2=\ell(\ell+2)$. Write $\chi=\delta\phi$, $s=\delta u$, $r=\delta R$, $m=h_m v$, $J=m-u\chi$, $N=\delta\log n$. The hidden solution has $N=1$ throughout by number conservation. It obeys
$$
 C=\frac{3a^2}{q}(3\beta J+Kv/3),\qquad
 \dot C=-\frac{k^2(k^2-3)}{3a^3q^2}Y
 -6a^3 L [3h+(1/2-G)\beta]\,(\delta e-3HJ)
$$
with $Y=a^{3/2}q\Phi$ and [master coefficients](../scalar/MASTER.md) $L,G$. In this equation the square brackets around the coefficient only group terms. Denote the positive multiplier of $-Y$ by $P$.

The force is $F=(XB-Z)/c^4$, $c=a/4.7$, since the scalar coupling is one here. Before the main transfer starts, $B=50 p(\phi) S(y)$ with $S(y)=3y^2-2y^3$ clamped outside $[0,1]$, $p(\phi)=1-S(\phi/W)$, $W=0.00004$, $y=(d-d_0)/w$, $d_0=2.4\times10^{-6}$, $w=2\times10^{-7}$ and $\dot d=0.01 X^2$. The trigger saturates at $y=1$ before $\phi=0.04W$ as checked below. Since $S,S'$ are continuous there and $[S'']=6$,
$$
 [\ddot F]=300 c^{-4}Xp(\phi)(\dot d/w)^2>0,\qquad
 [\delta\dot F]=[\ddot F]\,\delta d/\dot d .
$$
The background states have continuous second derivatives. The variations have continuous first derivatives in the hidden matter subsystem. In particular $\delta e''$ is continuous by energy conservation. Thus $[s'']=[\delta\dot F]$, $[r'']=-u[\delta\dot F]$ and $[(\delta p)'']=2u[\delta\dot F]/3$. The background work equation $\dot R=-4HR-uF$ gives $[h_m''']=-4u[\ddot F]/3$. From $\dot m=-3Hm-r/3+F\chi$ and $\dot J=-3HJ-\delta p$ both $v''$ and $J''$ are continuous, with
$$
 [v''']=\frac{u}{3h_m}[\delta\dot F]+(\chi/h_m+uv/R)[\ddot F],\qquad
 [J''']=-2u[\delta\dot F]/3 .
$$
The background $a$ and $\beta$ have continuous third derivatives by the Friedmann and total work equations. Taking two derivatives of the inverse equation yields
$$
 \boxed{[Y'']=-\frac{3a^2}{qP}[\ddot F]\left\{
  u\left(-2\beta+\frac K{9h_m}\right)\frac{\delta d}{\dot d}
  +\frac{K}{3h_m}\left(\chi+\frac43uv\right)\right\}.}            \tag{1}
$$
The source other than $Y$ has continuous second derivatives. With the signs proved below, the braces are negative.

On a [characteristic triangle](../scalar/MASTER.md) free of other interfaces, the incoming derivative at the wall equals the initial derivative along the ray minus the integral of the smooth potential times the field. For a $C^1$ field the integral has a continuous first derivative in the wall clock. The normal trace $z$ is also $C^1$. Thus the jump in the second derivative of the initial master profile parametrized by wall ray label equals $[Y'']/(2a^{3/2}q)$ at this event. The [first-return lower bound](../return_wave/RECEPTION.md) exceeds the duration of the trigger rise. A piecewise solution of the integral equations may have this jump. It requires a separate regularity and matching argument before interpreting it as a classical gravitational perturbation.

## Bounds during the rise

Use the [launch bounds](../../checkpoint_2026_12_13/bath/TURN.md) through elapsed time 0.044 after cutoff. They give $0.9978<c\le1$, $|H|<0.017$, $e<0.013089$, $X<0.162$ and a positive $u$ after activation until the first crossing of $0.04W$. Until that crossing or saturation, over at most $T=0.000782$ after activation, $X>0.160$ by $\dot X=-0.01X-Bu$, the cutoff lower bound and $\int Bu\,dt\le50(0.04W)$. Hence $D=0.00075<dt/dy<T$ and $p>0.995$.

Bootstrap $u\le0.0035$. The kernel bound $|K_{\rm bath}|\le101$ gives $|Z|\le101 T(0.0035)$. The scalar equation is $\dot u=c^{-4}50XpS(y)+b$ with $|b|<0.086$ from $|V'|\le53000\phi$, Hubble friction and the bath force. Since $\int_0^1 S=1/2$ and $\int_0^1(1-y)S=3/20$,
$$
 u\le8.2T/2+0.086T<0.0035,\quad
 \phi\le (8.2\cdot3/20+0.086/2)T^2<8\times10^{-7}.
$$
This closes both bounds and guarantees saturation first. At saturation $u>0.160(50)(0.995)D/2-0.086T>0.0029$. We also have $|F|<8.2$, $|B_\phi|\le150000$ and $h_m>0.017$.

Bootstrap the following absolute bounds on the variations,
$$
 |s|\le0.15,\quad |\chi|\le0.00012,\quad |v|\le0.0001,\quad
 |\delta e|\le10^{-6},\quad |\delta X|\le0.121,\quad
 2.89\times10^{-6}\le-\delta d\le3.51\times10^{-6}.
$$
At activation $\delta X=-2X/3$, $\delta d=-4d_0/3$ and the other listed states vanish. The bath force needs a bound uniform in frequency. Let $l$ be backward conformal lag from the present reading, with $dl/dt'=-1/c(t')$ in the integration variable. Since $N=1$ and the lapse vanishes, variation of the lag is $l/3$. Thus
$$
 \delta Z=\int [K_{\rm bath}(l)s(t')+K_{\rm bath}'(l)l u(t')/3]\,dt'
$$
from activation to the reading. Integrate the derivative term by parts. Both endpoint terms vanish and $|(cu)^{\cdot}|<8.4$, giving $|\delta Z|\le101T[0.15+(0.0035+8.4T/0.9978)/3]<0.013$.

The following equations, integrated by the supremum bound times $T$, improve the assumed bounds for $\chi,\delta X,\delta d,\delta e,v$ strictly. Use $K<110$, $r=\delta e-us-V'\chi$, $\delta p=us-V'\chi+r/3$, $0\le B_d\le75/w$ and the momentum equation above for $v$.
$$
 \dot\chi=s,\quad \delta\dot X=-0.01\delta X-Bs-u(B_\phi\chi+B_d\delta d),
 \quad\delta\dot d=0.02X\delta X,\quad
 \delta\dot e=-3H(\delta e+\delta p)-Ku(\chi+uv).
$$
Finally $\dot s=-3Hs-(K+V'')\chi-Kuv+\delta F$ and $\delta F=4F/3+c^{-4}[B\delta X+X(B_\phi\chi+B_d\delta d)-\delta Z]$. The sum in $\dot s$ **excluding** $c^{-4} X B_d\delta d$ is bounded by 28. Integrate that negative term with $\int_0^1 S'=1$ to obtain $|s|\le8.2(3.51\times10^{-6})T/w+28T<0.15$. Using $\int_0^1(1-y)S'=1/2$, the second integral at saturation gives
$$
 \chi\le -0.160(50)(0.995)(2.89\times10^{-6})D^2/(2w)+14T^2<-0.00002 .
$$
Thus $\chi+4uv/3<0$. The [checker](check_joins.py) verifies the jump algebra and rational estimates. The sign argument is independent of numerical trajectory convergence.

The [one-sided numerical check](check_jump_trace.py) for the central exponential example at degree 20 gives a jump of about $7.798\times10^7$ in the second derivative of the rescaled master trace per unit marker contrast. Degree-six interpolation on each side matches (1) to about 26 and 2.3 parts per million on grids 1 and 2. The [approximation bound](SMOOTH.md) explains why this obstruction to exact cancellation can coexist with a small measured residual.

## A forced signal if the wave stays smooth

Suppose a $C^2$ incident profile has hidden the rate exactly **up to** saturation and continues with that regularity. Let $\tau$ be proper time measured from saturation. Per unit positive marker contrast the rate must reappear with a **positive cubic coefficient**,
$$
 \theta(\tau)=A_3\tau^3+o(\tau^3),\qquad
 A_3=-[\ddot F]\,\mathcal B/6>800
$$
in model units, where $\mathcal B$ denotes the braces in (1).

Indeed the forward characteristic equation gives a $C^2$ trace $Y$ and hence $[Y'']=0$. The matter system with $\dot N=-3\theta$ has continuous first derivatives. The equations for $C,J,m,\delta e$ then give continuous second derivatives, and $\theta=qC/(3a^2)-3\beta J-Kv/3$ is also $C^2$. None of the jump formulas for $v'''$ or $J'''$ needs vanishing $\theta$ **after** the event, since the lower derivatives of $\theta$ agree there. Now $[C''']=0$. Differentiate the rate three times on each side to get $[\theta''']=-[\ddot F]\mathcal B$, and use the vanishing left-hand rate. For the bound retain only the first term of $-\mathcal B$, use $-\beta\ge1$ and the estimates above. This derivative bound gives no common time interval for the sign across different incoming profiles. Because the power multiplies the cube of a short time, the coefficient alone gives no detectable amplitude.
