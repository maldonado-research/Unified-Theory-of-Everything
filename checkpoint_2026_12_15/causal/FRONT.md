# Which way does the first returning wave push the local expansion?

For two particular preparations, the first **dust correction** to the local expansion opposes the initial response of the material. The comparison is between a quiet pressureless donor and continued vacuum. Both solutions include ordinary gravitational scattering in the vacuum. That scattering has a separate effect whose first sign changes between degrees three and four.

These are first variations for a fixed scalar harmonic on the sphere. Times are measured on the material, synchronized before each disturbance. A positive response means an increase of one third of the local logarithmic volume rate. The signs compare Taylor coefficients at two different times. They give no estimate of the direction of motion at a later turn.

| Preparation | First emitted master wave | First change to expansion from vacuum scattering | First change to expansion from the donor |
|---|---:|---:|---:|
| [Quiet material after the transfer stage](../reach/MARKER.md) | $t^5$ | $t^8$ | $(t-t_r)^7$ |
| [Original guarded launch](../pulse/MARKER.md) | $t^8$ | $t^{11}$ | $(t-t_r)^{10}$ |

Here $t$ starts at the initial slice in the first row and at homogeneous activation in the second. The first round trip takes $t_r>0$. The vacuum column compares with a diagnostic boundary law that suppresses the incoming characteristic derivative at the receiver. The donor column compares two solutions of the wave equations. A delayed term can start at a lower power of its own time variable without arriving any earlier.

## One formula for the two emissions

Use the [shifted master equations](../scalar/MASTER.md), [matter equations](../scalar/MATERIAL.md) and the corresponding homogeneous background in each case. Suppress a harmonic of degree $\ell\ge2$. Write $k^2=\ell(\ell+2)$, $K=k^2/a^2$, $q=k^2-3+6\mu/a^2$, $g=a^{3/2}q$, $L=1/(2aq)$, $\beta=-(1+e)$, $h_m=4R/3$ and $h=h_m+u^2$. The master field at the wall is $\Phi=Y/g$. Impose zero initial gravitational perturbations and no independent incident signal. The dust and its interior, if present, are quiet. Assume a smooth background on each side of the fronts, a static vacuum annulus outside the horizon and regular one-sided solutions. These comparisons use the same exterior mass on both sides of each comparison.

The inputs have a common structure in the pressure variation $\delta p$ and scalar perturbation $\chi=\delta\phi$,
$$
 \delta p=-C t^{j-3}+O(t^{j-2}),\qquad
 u\chi=-C t^{j-2}/2+O(t^{j-1}).
$$

* **Quiet branch.** Take a finite spectrum, initially uniform $u\ne0,\phi,R$, $n=1$ in the background, and vary $B=8\sum_i\lambda_i^2\,n^{4/3}$ by $b$ in the chosen harmonic. Adjust the labels to keep the initial stores fixed. The first force variation is $-bu\,t$. Hence $\delta u=-bu t^2/2+O(t^3)$, $\chi=-bu t^3/6+O(t^4)$, $\delta R=bu^2t^2/2+O(t^3)$ and $j=5,\ C=bu^2/3$. In the one-pattern family $b$ is **negative** at a pole per unit positive pattern amplitude. This is a new starting state. It need not be reachable by the earlier pulse.
* **Original launch.** Take the variation per unit fractional marker contrast. From the [activation calculation](../pulse/MARKER.md), $u=A_2 t^3/3+O(t^4)$ and $\chi=-A_2T_i t^3/3+O(t^4)$, so $j=8,\ C=2A_2^2T_i/9>0$.

Let $i$ denote the emission event. From momentum conservation $\dot J=-3HJ-\delta p-hA$, the normal junction $\dot z=\beta\dot Y-6aqJ$ and the characteristic equation $\dot Y=2g P_+-z+G(H+\beta)Y$ one obtains the leading terms
$$
 J\sim\frac C{j-2}t^{j-2},\quad
 z\sim-\frac{6a_i q_i C}{(j-2)(j-1)}t^{j-1},\qquad
 \Phi\sim I_j t^j,\quad I_j=\frac{6C}{j(j-1)(j-2)\sqrt{a_i}} .
$$
Indeed $P_+=O(t^{j+1})$ at the edge by the characteristic integration below. The lapse and shift start at order $j-1$, and $\Psi=-L(DY+\beta z)$ starts with $3\beta_i C t^{j-1}/[(j-2)(j-1)]$. This closes the order count by successive differentiation of the initially quiet equations. The new input to the geometry is the matter momentum, and the metric terms in the scalar and material equations enter too late to modify the stated pressure and momentum coefficients.

With material velocity potential $v=(J+u\chi)/h_m$ the rate variation is $-\dot\Psi-HA-K(v-B_4)/3$. Changing to equal material proper time subtracts $\dot H\int_0^t A\,dt'$ at this order in amplitude. Thus the first **direct** response is
$$
 \delta\Theta_{\rm proper}
 =\frac C{j-2}\left(-3\beta_i+\frac{(j-4)K_i}{6h_{m,i}}\right)t^{j-2}
 +O(t^{j-1}).                                                     \tag{1}
$$
For $j=5$ this recovers the linear part of the [cubic marker coefficient](../reach/MARKER.md), now with the specified quiet incoming wave.

## From a change in the returning wave to a local clock reading

Consider a change in incoming derivative with all local differences zero up to the front. Write $\tau$ for time since this front and suppose the induced difference in $Y$ begins as $y_N\tau^N$, $N\ge6$. Use the [comoving reduction](../return_wave/RECEPTION.md), whose leading-order argument only needs a positive integral power and bounded coefficients. Here all perturbation variables denote the difference. With $J_c=0$, $\Delta=\delta e-3HJ$ and $W=\dot\Delta+3H\Delta$ it gives
$$
 \Psi_c=\psi_N\tau^N+O(\tau^{N+1}),\qquad
 \psi_N=-LK y_N/3,\qquad
 \dot W=-2h(k^2-3)\psi_N\tau^N/a^2+O(\tau^{N+1}).
$$
All coefficients on the right use the front event. In detail the order-$N$ material response to the shifted lapse is a clock shift, so $p_c=O(\tau^{N+1})$. The density equation then gives $W=O(\tau^{N+1})$, $\Delta=O(\tau^{N+2})$. Integrating the comoving scalar and internal equations after subtracting $u\Delta/h$ from the velocity perturbation gives $p_c=O(\tau^{N+2})$, $\chi_c=O(\tau^{N+3})$.

Energy conservation gives $3\dot\Psi_c-KB_{4,c}=(W+3Hp_c)/h$. The comoving lapse $A_c=-p_c/h$ cancels the pressure term in the rate. Consequently
$$
 \delta\Theta_c=-\frac W{3h}-\frac{K u\chi_c}{3h_m},\qquad
 \boxed{\delta\Theta_{\rm proper}
 =-\frac{k^2(k^2-3)y_N}{9a^5 q(N+1)}\,\tau^{N+1}+O(\tau^{N+2}).}     \tag{2}
$$
The equal-clock correction involves the integral of $A_c$ and enters later. No expansion rate occurs in a denominator.

## Scattering close to the receiver

Label the null coordinates $U=U_w(s)$ and $V=V_w(t)$ by the wall clocks in the [characteristic triangle](../scalar/MASTER.md), $0\le t\le s$. With zero data along $t=0$, the leading field on this triangle is $I_j t^j+O(s^{j+1})$. Indeed integration of $\Phi_{st}=-\dot U_w(s)\dot V_w(t)\mathcal V\Phi/4$ contributes a double integral bounded by a constant times $s^2$ times the supremum of the field, which can be absorbed for small $s$. The edge derivative is therefore
$$
 P_+(t,t)=-\frac{\mathcal V_i}{4 f_i}\frac{I_j}{j+1}\,t^{j+1}+O(t^{j+2}),
$$
using $\dot U_w\dot V_w=1/f$. Compare to imposing $P_+=0$ at the receiver at all times while keeping its other equations fixed. Integration of $2gP_+$ gives $N=j+2$ and $y_N=-g_i(\mathcal V_i/f_i)I_j/[2(j+1)(j+2)]$. Other wall differences enter one order later because the shifted state obeys a bounded first-order system. By (2) the correction has the sign of $(\mathcal V_i/f_i)C$.

For $19\le a_i^2\le22.1$ and $0.42\le\mu/a_i^2\le0.50$ this sign is **opposite** to (1) at $\ell=2,3$, and **the same** for $\ell\ge4$. The [wave numerator](../scalar/BULK_TEST.md) is negative at $k^2-3=5,12$. As a polynomial in $k^2-3-21$ all four coefficients are positive on the box. The checker encloses each monomial separately. The box includes the [original activation range](../return_wave/RECEPTION.md) and the quiet example near $a_i=4.426$ with $\mu/a_i^2=1+a_i^2[H_i^2-e_i(2+e_i)]$. These signs concern a difference from an artificial boundary law. A negative potential here establishes no instability.

## First return from moving dust

Compare with continued vacuum across the donor trajectory. At contact radius $R_d$ let $\sigma=3m_d/(2R_d^3)>0$ for dust mass parameter $m_d$. Use
$$
 d=\frac{\dot U_{w,r}}{U'_d},\qquad
 \mathcal D=\frac{V'_d}{\dot V_{w,i}}d ,
$$
where primes denote donor proper rates and $r$ is the receiving event. Both factors are positive. The incoming derivative at the donor begins with $j I_j(V'_d/\dot V_{w,i})^j(s-s_d)^{j-1}$ by transport along the first ray. The [dust response](../return_wave/SYMBOL.md) integrates this term once with coefficient $\sigma$. Propagation in the smooth potential changes only higher powers on each leading ray. The wall integrates the returning derivative once more with factor $2g_r$, giving $N=j+1$ and $y_N=2g_r\sigma I_j\mathcal D^j d/(j+1)$. This extends the [eighth-order calculation](../return_wave/RECEPTION.md) to the lower-order emission. Thus
$$
 \boxed{\delta\Theta_{\rm dust-vacuum}
 =-\frac{2 k^2(k^2-3)\sigma I_j\mathcal D^j d}
 {9(j+1)(j+2)a_r^{7/2}}\,(t-t_r)^{j+2}
 +O((t-t_r)^{j+3}).}                                             \tag{3}
$$
The prefactor is independent of the explicit $q$ and $h$ at reception. On a common background the leading coefficients divided by $k^2(k^2-3)$ agree across degrees for the same initial amplitude. For the original central exponential example at degree 20 the coefficient is about $-1.1654\times10^8$ in model units, multiplying the **tenth power** of the short elapsed time. The coefficient is the right-hand tenth derivative divided by $10!$. Its size alone gives no estimate of the peak signal. The [checker](check_front.py) verifies the coefficient identities and sign ranges. Neither this expansion nor the direct launch formulas bound the complete returning waveform or demonstrate a nonlinear launch into the tuned state.

## Could dust affect the short interval of the quiet example?

Take the homogeneous background of the [short numerical example](../reach/SERIES.md), with $4.425<a_i<4.427$, $|H_i|<0.001$, $0.013<e_i<0.0131$ and $\phi_i=0.006$. Consider a quiet donor moving inward, initially separated from the receiver by at least $0.00025$ in areal radius at equal exterior static time. Require the vacuum gap to be in the static region and the interior to supply no independent incoming wave. **No donor contribution arrives by $t=0.000102$.** This covers the times of both extrema reported in that example. It leaves the scattering from the nearby vacuum in place.

To see this, the mass relation above gives $0<\mu<10$. Bootstrap $4.4<a<4.5$, $|H|<0.01$ and $e<0.014$. We have $0\le h\le2e$ for the positive stores, $|\dot e|=3|H|h$, $\dot a=aH$ and
$$
 |\dot H|\le 1/a^2+2\mu/a^4+3(1+e)h<0.20.
$$
The bounds close over the stated interval and $|u|\le\sqrt{2e}$ keeps the field above the shoulder. Thus $\dot U_w\le1/[4.4(1-0.01)]$. In tortoise distance the initial gap is at least $0.00025/21$ since $f\le1+a_i^2<21$ there. An inward light ray takes at least this much static time to reach the receding donor. With initial static time zero, contact time $T_d$ satisfies $V_d(T_d)=V_w(0)$ and hence $U_d(T_d)-U_w(0)=2T_d$. The earliest return must advance $U_w$ by at least twice the initial gap. Were it to arrive in the stated interval its time would have to exceed $2(0.00025)4.4(0.99)/21>0.0001037$, a contradiction.

This excludes a delayed **linear** contribution for that preparation and gap. It does not select the nonlinear exterior geometry, reproduce the original loading or show that the local solution with prescribed spatial shape has a quiet past.
