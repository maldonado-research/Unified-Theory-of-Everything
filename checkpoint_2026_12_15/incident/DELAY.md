# When would the inner shell have to send the wave?

Trace the direct outgoing light ray from receiver activation into its past. It crosses the inner shell **after the last emission of the loading pulse**, while that shell is already falling as dust. Scattered signals could have crossed earlier. For the central cutoff data, a message sent by the receiver at cutoff cannot influence that crossing, or even the crossing for trigger saturation. Prearrangement matters. The marker pattern was specified before cutoff, so earlier correlation remains possible.

## Clocks and the last possible message

Use [the two-shell geometry](../return_wave/GEOMETRY.md) and the [guarded background](../../checkpoint_2026_12_13/bath/TURN.md). Measure receiver proper time $t$ and exterior static time $T$ from the receiver's cutoff event. Here interior static time $T_i=0$ is at the **last emission** on the donor. This differs by a constant from the interior time in the earlier geometry. Write $x'(r)=1/F_o$, $F_o=1+r^2-\mu/r^2$, $U=T-x$, $V=T+x$, and $\delta=x(a(0))-x(R_e)>0$ for last emission radius $R_e$. At that emission $T_e=-\delta$, $U_e=U_w(0)$ and $V_e=V_w(0)-2\delta$.

Let $D(t)$ be the event on the donor with $U_d=U_w(t)$. It is the latest event there that can affect a receiver reading at $t$, attained by an outward radial light ray. Write $b$ for the mean of $-dx_d/dT$ between emission and $D(t)$. Then
$$
 A(t)=U_w(t)-U_e=\int_0^t\frac{dt'}{a(1+e+H)},\qquad
 T_D=-\delta+\frac{A(t)}{1+b},\qquad
 V_D-V_w(0)=-2\delta+\frac{1-b}{1+b}A(t). \tag{1}
$$
Thus $t>0$ implies $T_D>T_e$. The last expression is strictly increasing since $dV_D/dA=(1+dx_d/dT)/(1-dx_d/dT)>0$. It controls communication in the other direction. A signal from cutoff can reach the donor in time to affect the reading only when this expression is nonnegative. The zero defines the earliest possible reply $t_*$. Actual emission or scattering may be later.

For the following short intervals, $4.698<a<4.7$, $0.013<e<0.014$, $-0.017<H<0$ suffice. These bounds persist for $0\le t\le0.011$ even with a changed gate preserving the same positive stores, nonnegative potential and total work law. In this box $0\le 3u^2+4R\le6e$ with $R$ the receiver radiation density. Integrate $|\dot e|\le0.017(6e)$, $|\dot H|\le a^{-2}+2\mu a^{-4}+(1+e)6e$ and $|\dot a|\le0.017(4.7)$ from the [cutoff ranges](../../checkpoint_2026_12_12/coherent/ANGLES.md) to close the bounds. Through $t\le0.0095+0.001032$, $A<0.002255$. Even through $t=0.011$ we have $T_D\le A<0.003$, so the [dust bounds](../return_wave/RECEPTION.md) apply, giving $4.68<R_d<4.6966$ and $0.08<b<0.16$.

## How far into the transfer does the delay last?

For the original gate write $t_a,t_s,t_g$ for [activation](../return_wave/RECEPTION.md) at $0<t_a<0.0095$, saturation and the first time $\phi=0.04W=1.6\times10^{-6}$. For the exponential model and the finite spectra of the [saturation proof](../causal/JOINS.md),
$$
 0.00018<t_g-t_s<0.00025,\qquad t_g-t_a<0.001032 .
$$
Consequently the [first possible round trip from activation](../return_wave/RECEPTION.md) **misses this entire interval** for every guarded launch under these assumptions. Here is a direct bound that also works for a smoothed gate preserving the short-time box and activation time. The receiver satisfies $dV_w/dU_w>0.983/1.017$ because $dx_w/dT=H/(1+e)>-0.017$. Along the donor, $dV_d/dU_d<0.92/1.08$. The advanced-coordinate deficit at a common retarded time therefore grows, starting at $2\delta$. For any receiver departure $t_q\ge0$ and reply $t_r\le0.011$,
$$
 t_r-t_q>2\delta\frac{1.08}{0.92}(4.698)(0.996)>0.00114
$$
since $V_D(t_r)\ge V_w(t_q)$ is necessary and $\delta>(4.699-4.6966)/(1+4.7^2)$. The bound also excludes a reply in a window of $0.00080$ after activation for the modified gate.

To verify the field times, use $D=0.00075<dt/dy<L=0.000782$ on the rise in gate variable $y$. Since $\int_0^1(1-y)S(y)\,dy=3/20$, the acceleration estimates on that rise give
$$
 6.45\times10^{-7}<0.160(50)(0.995)(3/20)D^2-0.086L^2/2
 \le \phi(t_s)\le(8.2(3/20)+0.086/2)L^2 < 8\times10^{-7}.
$$
At saturation $0.0029<u<0.0035$. Until $t_g$ or another $0.00025$, the comoving store $X$ stays above $0.160$ since loss to transfer is at most $50(0.04W)$ and free decay is at rate $0.01$. The starter stays saturated in $y$ and its field factor exceeds $0.995$. Assume provisionally $0<u<0.0058$. The bath, potential and expansion terms in $\dot u$ have combined magnitude at most
$$
 101(0.001032)(0.0058)/0.9978^4+53000(0.04W)+3(0.017)(0.0058)<0.086 .
$$
Thus $7.87<\dot u<8.286$, closing the provisional bounds. Integrating twice gives the stated times. This step uses the finite kernel amplitude bound $101$ or the exponential comparison.

## Central cutoff data

Take the additional box
$$
\begin{gathered}
4.69950<a(0)<4.69952,\quad 4.69512<R_e<4.69514,\\
9.3959<\mu<9.3961,\qquad 0.001370<t_a<0.001371 .
\end{gathered}
$$
The central numerical data lie inside. The following inequalities are conditional on this box, without an interval proof of the numerical loading calculation.

Bounding the integral of $1/F_o$ by its endpoint values gives $0.0001924<\delta<0.00019454$. Through $t\le0.002403$ the dust loses less than $0.16(23.1)A/1.08$ in radius, leaving $R_d>4.693$. Substitution into the [speed formula](../return_wave/RECEPTION.md) gives $0.101<b<0.107$. In particular $T_D(t_a)>0.000064$. From (1),
$$
 t_*>2(0.0001924)\frac{1.101}{0.899}(4.698)(0.996)>0.002205 .
$$
This lower bound covers **any** gate obeying the short-time box. It excludes a reply to cutoff through $t_a+0.00080$. With the original gate it excludes a reply through $t_s+0.000052$. Conversely through $t_g$ we have $R>0.012$ since $X>0.160$, so $\dot H<0$ by the background equation. Hence $1+e+H<1.001$ from the bound on $H(0)$ and $e<0.014$. Applying (1) up to $t_g$ forces a zero before that event, giving
$$
 t_*<2(0.00019454)\frac{1.107}{0.893}(4.7)(1.001)<0.00227<t_g .
$$
Here the last inequality follows from $t_g>0.001370+D+0.00018$. Thus a response to cutoff is causally possible late in this interval, even though a response to activation is still too late.

## Where can an initial wave have been?

Inside the donor let $\chi=\arctan r$, $\xi=T_i-\chi$. An outward ray through $D(t)$ originates on $T_i=0$ at radius
$$
 r_{\min}(t)=\tan(\arctan R_e-\Delta\xi),\qquad
 \Delta\xi=\int_{U_e}^{U_w(t)}\frac{\beta_o-k}{\beta_i-k}\,dU ,
$$
with $\beta_{i,o}=\mu/(4m)\pm m/R_d^2$ and $k=\sqrt{\beta_i^2-1-R_d^2}$. Here $m$ is the conserved donor mass parameter. The ratio lies in $(0,1)$ by [the clock map](../return_wave/GEOMETRY.md). Since $\Delta\xi<A<0.002255<\arctan(4.6931)-\arctan(4.64)$, **only initial interior data at $r>4.64$ can contribute** by $t_g$. Larger radii can contribute through earlier contacts or scattering. The radial front alone does not fix all the initial data.

The angular reach from this interior slice is also small. Along any such causal path inside, $\xi$ cannot decrease, so $r>4.64$ there. The bound $|d\Omega/dT_i|\le\sqrt{1+r^2}/r<1.024$ on angular speed holds in that region. The exterior speed obeys the same bound with $F_o$ in place of $1+r^2$. For each interior segment the elapsed interior static time is at most the corresponding exterior time between donor events, since $dT_i/dT<1$ on the donor. For the first segment use the last emission as the time origin. The total angular distance is therefore below $1.024(T_w+\delta)<0.00272$ radians, using $T_w\le A$ during contraction. This limits new communication. Earlier processes could already have prepared an extended angular pattern.

## Numerical clock check

The [checker](check_delay.py) evaluates the inequalities with rational numbers. It also integrates the central exponential background at two resolutions and compares its donor coordinates with radial quadratures. The interior initial slice is at last emission.

| Receiver event | $t$ | $T_D$ | $V_D-V_w(0)$ | $r_{\min}$ |
|---|---:|---:|---:|---:|
| Activation | 0.001370047 | 0.000070979 | −0.000149709 | 4.688487 |
| Saturation | 0.002139045 | 0.000219290 | −0.000016806 | 4.684766 |
| $\phi=0.04W$ | 0.002361261 | 0.000262132 | +0.000021565 | 4.683691 |

Interpolation gives $t_*\simeq0.0022363605$. These clocks bound what can influence the wave along causal paths on the spherical background. They supply no physical mechanism for creating or correlating the incident perturbations.
