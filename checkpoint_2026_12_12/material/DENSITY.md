# How strongly can the interaction depend on material density?

In this note we retain the original friction prescription. The new heat-line trajectories are outside the theorem below.

There are two ways to test the freedom in the coefficient $g$ of the [wall interaction](../wave_capture/WALL.md). A symmetry of the incident wave restricts the field dependence. A bound on the response to compression restricts how much an unseen change at low density can alter the expansion history. Both tests require extra hypotheses.

The second test gives a sufficient condition for the adjusted wall to enter contraction even after an echo. It allows a varying pressure coefficient on the entire late trajectory. The numerical cutoff on the slope is illustrative. No experiment or microscopic theory supplied it.

## A shift of the incident wave

Let $A$ be the incident lead coordinate, $q=a^3$ the homogeneous material volume and $n=1/q$. Hold the other fields fixed. Suppose the lead and its boundary data admit the constant shift $A\mapsto A+c$, and require the interaction to change only by endpoint terms for arbitrary wall histories. Its change per unit comoving solid angle is

$$
\delta S_I=c\int g(\phi,1/q)\,dq .
$$

A closed loop in $(q,\phi)$ has zero integral for every loop precisely when $g_{,\phi}=0$ on the region tested. This also works with the [conserved current](CURRENT.md). For $g=g(n)$, $\theta g=\nabla_i(J^i F)$ with $F_{,n}=-g/n^2$. The shift alone leaves the density dependence free. Prescribing an absolute lead value or a coupling that detects it can break this symmetry.

A second requirement is that a uniform field at a chosen extremum $\phi_v$ be able to stay there without coherent wave emission during a change of volume. Test the local boundary law with $j=h=u=V'(\phi_v)=0$, $\theta=3H\ne0$, and $b(\phi_v)\ne0$. Under shift symmetry the scalar force is $-\theta b d$, so zero acceleration requires $d=0$. The outgoing bath amplitude is $-\theta C$. Setting it to zero gives $\beta=0$ because $2C=\beta+d$. Thus

$$
g(n)=B(\phi_v),\qquad Y=0 .
$$

Conversely these choices give a silent solution of the local matter equations at that extremum for any prescribed volume history. This test uses an externally specified geometry. The gravity equations need not allow a vacuum solution for every imposed volume.

Silence at the initial extremum selects $g=0$ and silence at the final minimum selects $g=B_*$. Since the two values differ, a shift-symmetric interaction in this family cannot satisfy both tests over the same density range. The original adjusted switch can keep both extrema silent by allowing $g_{,\phi}\ne0$ between them. Silence here concerns classical coherent radiation. It is an extra physical condition, independent of the choice of a quantum vacuum.

## A different test using a density slope

Now take the **adjusted** history through the late snapshot of the [return calculation](../first_echo/RETURN.md). No global lead shift symmetry is imposed in this test. Use the same dimensionless radius and time in units of the model length, and one material number per unit comoving solid angle, so $n=a^{-3}$. Changing the normalization of the material number rescales the numerical density slope.

The [late volume switch](../first_echo/VOLUME.md) changes $g$ by $10^{-27}$ while $a$ doubles from $10^{58}$. By the mean value theorem it needs

$$
\sup |g_{,n}|\ \ge\ \frac{10^{-27}}{(7/8)10^{-174}}=\frac87\,10^{147}
$$

at fixed field on the late plateau. Smoothness near $n=0$ alone allows this example, since the modification is constant there. An independently justified bound on the slope would have more content.

**Conditional result.** Use all the input bounds and continuation conditions of [RETURN.md](../first_echo/RETURN.md), with $R_0=r_0a_0^4<10^{130}$. Keep the same early history and mirror. In the well $|\phi-\phi_*|\le0.1$, for $0<n\le n_0=a_0^{-3}$, take

$$
g=B_*+\sigma(n),\qquad \sigma(n_0)=0,\qquad
|\sigma_{,n}|\le10^{60}.
$$

Assume a smooth continuation or piecewise smooth matching with continuous fields and coefficient. Only the history through the snapshot needs to coincide, and the specified modification must be compatible with it. No extra incident signals are allowed before the first echo. Thereafter admit the same incoming bulk histories with nonnegative bulk mass as in the return calculation.

Under these conditions the wall reaches the echo at $\eta=5$ and enters contraction in finite proper time. Its first subsequent zero of $H$ and the onset of negative $H$ are within $6\times10^{-8}$ of $\eta_0+\alpha_0$ in conformal time for exact inputs. The estimate does not preserve the much finer phase corrections calculated for $\sigma=0$.

The two slope bounds in this section leave a wide interval undecided. They are a sufficient condition and the cost of one particular counterexample, respectively.

## Equations and bounds used in the proof

Keep the notation of [RETURN.md](../first_echo/RETURN.md), including $e=E+r$, $E=(u^2+m^2 x^2)/2$, $x=\phi-\phi_*$, $u=\dot\phi$, $m=0.05$, $b_{\max}=10^{-8}$, $y=a^{-2}$ and $L=E+m^2(xu+x^2/2)$. Put

$$
\beta_0=\int_{\phi_*}^{\phi} b(s)\,ds,\qquad
\beta=\beta_0-\sigma,\qquad d=D-g,\qquad C=(\beta+d)/2 .
$$

The density derivatives cancel in the metric pressure, as in the [current variation](CURRENT.md). They remain in the evolution of the endpoint displacement because $\dot n=-3Hn$,

$$
P=-\beta bu-3HC^2+2Cj,\qquad
\dot d=j+h-3Hd+3Hn\sigma_{,n}.
$$

The scalar, radiation and gravity equations of the return calculation otherwise keep their form. In particular $|\sigma|\le10^{60}n_0\le10^{-42}$ during expansion. For the following estimates restrict provisionally to

$$
H\ge0,\quad a_0\le a\le10^{68},\quad e\le1.95\times10^{-8},\quad
|x|\le0.1,\quad \eta\le7 .
$$

After 5 also require $\alpha=\arctan(aH)\le1.2$. We verify these conditions by first considering the segment up to 5 and then the segment starting there.

**Radiation and fluxes.** Before 5, $a^4r\ge R_0$ and the mass $\mu$ is constant. After 5 the mirror gives $W_h=\int a^4 h^2 d\tau\le1$ through 7 because it samples only emission at $0\le\eta\le2$. Therefore $a^4r\ge R_0-1$. Integrating the unchanged mass law gives $W_j=\int a^4j^2d\tau<7$, $W_j+W_h<8$ and $0\le\mu<13$. The constraint implies $H<2\times10^{-4}$ and

$$
G=a^4(H^2+y)=a^4e(2+e)+\mu\ge2(R_0-1)>10^{128}.
$$

**Endpoint displacement.** Before 5, $(a^3d)^{\displaystyle\cdot}=3H\sigma_{,n}$. Thus, with $s=a/a_0\ge1$,

$$
a^4 d^2\le 2a_0^4d_0^2+
\frac{18\cdot10^{120}}{a_0^2}\frac{\log^2 s}{s^2}<3\times10^{52}.
$$

Here $\log s/s\le1/\exp(1)$. Once we show $a_5>5\times10^{63}$ below, this gives $|p_5|<10^{-5}$ for $p=a^{3/2}d$. Write $v=aH$, $\widehat j=a^{5/2}j$, $\widehat h=a^{5/2}h$. After 5, in conformal time,

$$
p'=\widehat h+\widehat j-\tfrac32vp+3v\sigma_{,n}/a^{3/2}.
$$

Over at most two conformal units $v<3$, and the integral of the absolute value of the last term is bounded by $18\cdot10^{60}/a_5^{3/2}<10^{-32}$. The integrated signals contribute at most $\sqrt2(\sqrt{W_h}+\sqrt{W_j})$. Dropping the damping in the absolute-value estimate gives $|p|<6$, for either mirror sign. Consequently on both segments

$$
a^4 d^2\le10^{70}.
$$

**Two scalar energy estimates.** The field equation uses $d$ itself, so the [bound on $\dot L$](../first_echo/RETURN.md) can be used with the new displacement. For $\ell=4,6$ it gives

$$
\frac{d}{d\tau}(a^\ell L)\le
-0.0008 a^\ell L+b_{\max}^2\left(79 H^2 a^\ell d^2+35a^\ell j^2\right).
$$

Use $a^4d^2\le10^{70}$, $a^6d^2\le10^{206}$ and $\int a^\ell j^2d\tau\le8(10^{68})^{\ell-4}$. Bound the first forcing term by its supremum divided by $0.0008$ in the exponential integral and the second by its time integral. Since $a_0^4L_0\le10^{-10} R_0$ and $a_0^6L_0<10^{190}$, this yields

$$
a^4 L\le10^{-10}R_0+4\times10^{51},\qquad
a^6 L<2\times10^{190},\qquad a^3 |u|<2.1\times10^{95}.
$$

The last inequality uses $0.95E\le L$. It controls a pressure contribution linear in the field speed.

## The conformal clock

Write $J=4V-u^2-3P$. The well bounds and $|\beta_0|\le b_{\max}|x|$ give

$$
|J|\le4.3L+7H(d^2+\sigma^2)+3b_{\max}|\sigma u|+6|Cj|.
$$

Indeed $9HC^2\le(27/4)H(\beta_0^2+\sigma^2+d^2)$ and the $\beta_0^2$ and $\beta_0bu$ terms fit inside $4.3L$ together with $|4V-u^2|$. Use

$$
\alpha'+1=\frac{(1+e)J-2e^2-j^2-h^2}{H^2+y}.
$$

Away from the explicit signal terms, $2e^2/(H^2+y)\le e$ and

$$
\begin{aligned}
\frac{4.3 L}{H^2+y}
&\le\frac{4.3(10^{-10}R_0+4\times10^{51})}{2(R_0-1)}<2.2\times10^{-10},\\
\frac{7H(d^2+\sigma^2)}{H^2+y}
&\le\tfrac72(a d^2+a\sigma^2)\le\tfrac72(10^{-32}+10^{-16}),\\
\frac{3b_{\max}|\sigma u|}{H^2+y}
&\le\frac{3b_{\max}|\sigma|\,a\,(a^3|u|)}{G}<7\times10^{-15}.
\end{aligned}
$$

The sum, including the factor $1+e$ on the pressure terms, is below $2.1\times10^{-8}$. The explicit signals contribute an additional absolute integral below $10^{-24}$ on the whole test interval. To see this use $C^2<10^{-18}$ in the well, $a\ge a_0>10^{34}$ and Cauchy–Schwarz,

$$
\int a^2|Cj|d\eta\le\sqrt{W_j\int C^2/a\,d\eta},\qquad
\int a^2(j^2+h^2)d\eta\le 8/a_0^3 .
$$

## Closing the estimates

Before 5 the bound on $a^4 L$ gives $L<2\times10^{-18}$. At the proposed upper boundary of $e$ one has $|J|<10^{-17}$ and $\dot e=-H(4e-J)<0$ for $H>0$. Also $|x|\le\sqrt{2e}/m<0.004$. The clock estimate implies $\alpha>0$ through 5. To exclude an earlier exit through the radius bound, integrate $(\log a)'=\tan\alpha$ with $\alpha'\le-1+\delta$, $\delta=3\times10^{-8}$,

$$
a\le a_0(\sec\alpha_0)^{1/(1-\delta)}<2\times10^{65}.
$$

Here $a_0^2\sec^2\alpha_0=G_0\le(2+s_0)(1+3\epsilon_0)R_0+\mu_5<3\times10^{130}$, and $\sec\alpha_0<2\times10^{31}$. Thus the pre-echo estimates hold to 5. They give $1.09<\alpha_5<1.16$ and $e_5\le3.38/a_5^2$. Since $a_5^4 r_5\ge R_0>10^{128}$, this implies the required $a_5>5\times10^{63}$.

After 5, $a\le a_5\exp(6)<10^{68}$ and $e\le5/a^2$ by the constraint and $v<3$. Neither the well nor the upper angle boundary can be reached while $H\ge0$, by the field and integrated clock bounds. On the combined interval up to 7, as long as $H\ge0$,

$$
|\alpha(\eta)-\alpha_0+\eta-\eta_0|
\le(7-4.5)\,2.1\times10^{-8}+10^{-24}<6\times10^{-8}.
$$

The assumed continuation condition applies on this bounded interval. If $H$ stayed nonnegative through $\eta_0+\alpha_0+6\times10^{-8}<7$, the last estimate would give $\alpha<0$ there. This proves entry into contraction, allowing a temporary contact with zero beforehand. The argument gives no conclusion about spatial perturbations or the subsequent contraction.

[Arithmetic check of the margins](check_density.py)
