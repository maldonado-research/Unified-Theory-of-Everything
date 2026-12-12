# Does the adjusted wall still contract if the bulk sends energy back?

**Yes, under the flux and mass laws below.** The mirror can return a wave with either sign. The bulk can also send an arbitrary coherent signal back to the wall, subject to a nonnegative mass budget. We bound the change in the timing of the end of expansion without predicting either signal point by point.

The argument uses the angle $\alpha=\arctan(aH)$ and conformal time $d\eta=d\tau/a$. A subscript 5 means the first echo at $\eta=5$. Subscript 0 denotes the late, pre-echo snapshot used in the [conformal clock](../wave_capture/ECHO.md). All estimates below are conditional on exact data. The numerical runs help test the margins of the hypotheses.

## What can return

Use the [adjusted wall interaction](../wave_capture/WALL.md) on its constant plateau and the notation of the [finite-time calculation](../wave_capture/RECOLLAPSE.md). In particular $x=\phi-\phi_*$, $z=mx$, $m=0.05$, $u=\dot\phi$, $E=(u^2+z^2)/2$, $e=E+r$, $y=a^{-2}$, $L=u^2/2+z^2+mzu$ and $C=(\beta+d)/2$, where $\beta=B(\phi)-B_*$. Dots denote proper time derivatives and primes on time-dependent variables denote conformal derivatives.

After the first echo, take $h$ to be the incoming bath amplitude and $j$ the incoming bulk amplitude. For $Z=bu+3HC$ the wall sends $-h$ back to the bulk and $j-Z$ into the reservoir. The equations used here are

$$
\begin{aligned}
\dot d&=j+h-3Hd,\qquad \dot z=mu,\\
\dot u&=-(1+3H+b^2)u-mz-3Hbd+2bj,\\
P&=-\beta bu-3HC^2+2Cj,\qquad
\dot r=-4Hr+u^2+(j-Z)^2-h^2,\\
\dot e&=-H(3u^2+4r+3P)+j^2-h^2,\\
\dot\mu&=2a^4\big[(1+e-H)h^2-(1+e+H)j^2\big],\\
H^2&=e(2+e)+\mu y^2-y,\\
\dot H&=y-2\mu y^2-(1+e)(3u^2+4r+3P)-j^2-h^2 .
\end{aligned}
$$

The [local junction calculation](GRAVITY.md) derives the two flux terms in $\dot\mu$ and $\dot H$ for radial streams. Use the acceleration equation also at $H=0$. The bulk may spend its stored mass as well as energy received from the wall. No further source of bulk mass is included. The calculation does not derive a bulk metric with two interacting streams.

For a perfectly reflecting end at internal distance $2.5$, write $R(\eta)=a(\eta)^{5/2}(j-Z)(\eta)$ for the previously emitted wave in conformal units. Evaluate $Z$ at emission using the full switching function $g(\phi)$ from the [wall action](../wave_capture/WALL.md). On $5\le\eta\le7$,

$$
a^{5/2} h(\eta)=\pm R(\eta-5),\qquad
M=\int_0^2 R(s)^2\,ds\le1 .
$$

The upper bound on $M$ is an input about the early history. Nothing emitted after $\eta=2$ can reach the wall through the reservoir in this test interval. In particular the proof needs no assumption about the size or sign of any wave emitted after the first echo. The only bath bound needed on this interval is $\int a^4h^2\,d\tau\le M$.

Assume a continuous wall history solving these equations, with $\mu\ge0$ and finite continuous incoming amplitudes on the test interval. The estimates also work for prescribed square-integrable conformal flux amplitudes and absolutely continuous solutions with the equations holding almost everywhere. Any bulk response law must admit continuation while the wall variables remain bounded, $a$ stays positive and the integrated fluxes stay finite.

## Data needed before the echo

Require the pre-echo hypotheses of the [conformal clock](../wave_capture/ECHO.md) for the adjusted model, including $s_0\le1.9\times10^{-8}$ and $\epsilon_0=(L_0+d_0^2)/r_0\le10^{-10}$. Use the additional bounds

$$
R_0=r_0a_0^4>10^{128},\qquad 0\le\mu_5\le10,\qquad
4.5<\eta_0<4.6,\qquad 6.10<\eta_0+\alpha_0<6.15 .
$$

Also require $10^{34}<a_0<10^{35}$ and $|d_0|<10^{-100}$. Here $R_0$ denotes a radiation energy, distinct from the waveform $R(s)$. Between the snapshot and $\eta=5$ both incoming amplitudes vanish. The pre-echo clock has $|\alpha'+1|<3\times10^{-8}$, so expansion persists to 5 and

$$
|\alpha_5-(\eta_0+\alpha_0-5)|<1.5\times10^{-8},
\qquad 1.09<\alpha_5<1.16 .
$$

The constraint gives $e_5\le3.38/a_5^2$ since $\tan\alpha_5<2.4$. The earlier bounds $a_5^4 r_5\ge R_0$ and $L_5+d_5^2\le\epsilon_0 r_5$ imply

$$
A=a_5>5\times10^{63},\qquad a_5^2(L_5+d_5^2)\le5\times10^{-10}.
$$


## A finite energy budget for both signals

On an interval starting at 5 with $0\le\alpha\le1.2$ and $\eta\le7$, write $v=aH=\tan\alpha<3$ so $A\le a\le A\exp(6)$. Define $\widehat h=a^{5/2}h$, $\widehat j=a^{5/2}j$. Denote their squared integrals in conformal time by $W_h,W_j$ and set $W=W_h+W_j$. For example $W_j=\int a^4 j^2\,d\tau$. The radiation equation gives $a^4r\ge R_0-W_h>0$. The constraint gives $e\le5/a^2$ while $\mu\ge0$, so the field stays in $|x|<0.1$ by continuity. Integrating the mass law gives

$$
W_j\le\mu_5/2+(1+5/A^2)W_h,\qquad W<8,\qquad \mu<13 .
$$

The dark radiation term in the constraint accounts for bulk mass. Adding the same energy again to the surface radiation would change this budget.

## Control of the scalar field

In this section $p=a^{3/2}d$ is a scaled endpoint displacement. The wall pressure in the gravitational equations is written out separately. The exact endpoint equation is

$$
p'=\widehat h+\widehat j-\tfrac32 v p .
$$

Before the echo $p^2\le a_0^3d_0^2<10^{-95}$ and $|p_5|=|p_0|(a_0/A)^{3/2}<10^{-89}$. After the echo the damping is nonnegative. Cauchy–Schwarz gives $|p|\le |p_5|+\sqrt{2}(\sqrt{W_j}+\sqrt{W_h})<6$.

In the well $|b|\le b_{\max}=10^{-8}$, $|\beta|\le b_{\max}|x|$, $0.95E\le L\le2.05E$. The new term in the earlier [energy estimate](../wave_capture/RECOLLAPSE.md) obeys

$$
2bj(u+mz)\le 0.1u^2+0.0001z^2+35 b_{\max}^2 j^2 .
$$

The remaining quadratic terms satisfy $-0.797u^2-0.00228z^2\le-0.002L$. For $0\le H\le0.0002$ we therefore have

$$
\frac{d}{d\tau}(a^3L)\le-0.001a^3L+
b_{\max}^2\left(79 H^2 p^2+35a^3 j^2\right).
$$

Apply this first before the echo. Since the elapsed proper time is at least $0.4a_0$, $a_0^3 L_0<10^{98}$, $j=0$ and $p^2<10^{-95}$, exponential damping gives $A^3L_5<10^{-106}$. Now integrate from the echo, using $\int H^2p^2\,d\tau\le9\cdot72/A$ and $\int a^3 j^2\,d\tau\le W_j/A$. The resulting bound is

$$
U=\int_5^\eta a^4 L\,d\eta=\int_{\tau_5}^\tau a^3 L\,d\tau
\le1000\left[A^3L_5+(711\cdot72+35\cdot8)b_{\max}^2/A\right]<10^{-70}.
$$

For $q=a^{3/2}\beta$ it follows that $\int q^2\,d\eta\le10^{-13}U/A<2\times10^{-147}$.

## The cancellation in the gravitational clock

Define $J=4V-u^2-3P$ and the squared length $G=a^4(H^2+y)=a^2(1+v^2)$. The acceleration and constraint give **two exact identities**,

$$
\alpha'=-1+\Delta/G,\qquad G'=2v\Delta,\qquad
\Delta=a^4\left[(1+e)J-2e^2-j^2-h^2\right].
$$

In particular $G=a^4e(2+e)+\mu\ge2(R_0-1)>10^{128}$. The much larger exchange terms in surface energy and bulk mass have canceled. For the remaining pressure terms one obtains

$$
a^4J=a^4(4V-u^2+3\beta b u)+\tfrac94 v(p+q)^2-3(p+q)\widehat j .
$$

The first term has absolute integral below $4.3U$. Use $\int p^2d\eta\le72$, $\int\widehat j^2d\eta<8$ and the bound on $q$. The two other terms have absolute integrals at most $486$ and $72$ respectively, up to errors below $10^{-69}$. Also $\int 2a^4e^2d\eta\le100$ and $\int a^4(j^2+h^2)d\eta\le8/A$. Thus

$$
\int_5^\eta |\Delta|d\eta<800,\qquad
|G-G_5|<4800,\qquad
\left|\alpha(\eta)-\alpha_5+(\eta-5)\right|<8\times10^{-126}.
$$

These bounds compare exact solutions to a local clock starting at the actual first echo. They do not imply that a numerical time of arrival has 126 reliable decimal places.

## The wall enters contraction

The angle cannot reach the upper boundary $1.2$ because $\alpha_5<1.16$ and the integrated clock error is small. Under the stated continuation assumption the bounded variables and finite time interval exclude an earlier breakdown. If $H$ were nonnegative all the way to $\eta=5+\alpha_5+8\times10^{-126}$, the strict bound would give $\alpha<0$ there. Consequently negative $H$ occurs in finite proper time. Both the first zero and the onset of negative values lie within $8\times10^{-126}$ of $5+\alpha_5$. This allows for temporary contact with zero and does not require a pointwise upper bound on the incident intensity.

Combining both clock estimates confines the onset to within $2\times10^{-8}$ of $\eta_0+\alpha_0$ under the exact hypotheses. The numerical inputs have separate uncertainties. The theorem neither follows the later contraction nor excludes a subsequent bounce. The [response calculation](RESPONSE.md) resolves the much smaller effect of wave phase by integrating the surviving terms directly.
