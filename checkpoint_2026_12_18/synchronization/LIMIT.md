# What fixes the shape of the early wave?

A short transfer interval selects a simple profile. Write $S$ for the gate as a function of scaled time and $I$ for its integral from activation. **At fixed activation, the wave needed to hide the local expansion contrast approaches a constant times $IS$ after rescaling.** The quiet expansion approaches a constant times $I^2$. This follows from the two different ways the same gate enters the material equations. The homogeneous scalar velocity integrates the gate, while the perturbation in velocity integrates its derivative.

We give a second approximation that also works when the initial shift of the gate is comparable to its duration, and then the first correction from the evolving medium, geometry and dust. The estimates concern the linear equations of this particular five-dimensional model. They do not supply an emission or synchronization mechanism.

## Coordinates and scope

Use the [proper-time equations](../../checkpoint_2026_12_15/causal/INVERSE.md), [exponential memory and activation data](../../checkpoint_2026_12_15/incident/receiver.py) and [dust inverse](../../checkpoint_2026_12_15/incident/TRANSMISSION.md). We work at fixed scalar degree $\ell\ge2$. Set $k^2=\ell(\ell+2)$, $m=k^2-3$, $x=\mu/a^2$, $q=m+6x$, $K=k^2/a^2$, $G=3/2-12x/q$ and $h_m=4R/3$. Write $\beta=-1-R-V-u^2/2$ and $c=a/4.7$. In profile coefficients all background quantities are evaluated at activation. In the evolution equations they vary with proper time $t$.

Let $d_*$ be the trigger value, $w$ its width in $d$ and $X_0$ the initial rescaled material variable on the receiving shell. Define

$$
 \gamma=0.01,\quad r=\gamma X_0^2,\quad h=w/r,\quad z=t/h,\quad
 y=(d-d_*)/w,\quad l=\delta d(0)/r,\quad F_0=50 X_0/c_0^4 .
$$

Here $h$ denotes a duration. The enthalpy is $h_m+u^2$. On the early branch $B=50p(\phi)S(y)$ with $p(0)=1$, $p'(0)=0$, $V(0)=V'(0)=0$ and $F=(XB-Z)/c^4$. The initial $u,\phi,Z$ vanish. Use the [compensated variation](../../checkpoint_2026_12_15/pulse/TRANSFER.md) with unit fractional marker variation $N(0)=1$, $\delta X(0)/X_0=\delta=-2/3$, $\delta d(0)=-4d_*/3$ and compensated energy. The field, memory, momentum, metric and clock perturbations initially vanish. We take the amplitude derivative **before** narrowing the gate. At fixed $l$ the variation of the gate argument per unit amplitude is $l/h$ initially. This limit gives no uniform smallness result at fixed nonzero amplitude.

Work on $0\le z\le Z_*$ with $Z_*$ fixed. Assume a nondecreasing gate, zero before and at onset, with bounded Lipschitz first derivative. This includes the clamped cubic, its [rounded versions](../../checkpoint_2026_12_15/causal/GATE.md) and smooth flat switches.

All errors below are uniform **absolute** errors on this interval. Keep the activation state fixed or in a compact regular family with $X_0,h_m,a$ bounded away from zero, on the early branch and within the transmission window, with uniformly regular ray maps and kernels. The usual fixed activation meets these local conditions for sufficiently small $h$. The second scaling, $d_*/w$ fixed as $w$ shrinks, is conditional on such a family. It need not be attainable by varying the width alone on the archived launch. The formulas can also be tested by varying the compensated initial direction $l$ at fixed background and adjusting the passive radiation perturbation to keep $\delta e(0)=0$.

## Leading response

Put $I(z)=\int_0^z S(v)\,dv$, $A=q/(3a^2)$ and

$$
 \Lambda=2 A\,\frac{k^2 m}{3a^3q^2} a^{3/2} q
          =\frac{2 k^2 m}{9 a^{7/2}},\qquad
 B_*=\beta-\frac{2K}{9 h_m}.
$$

Let $\theta_q$ denote the proper expansion perturbation without an independent wave. Write $f_i$ for the **master field** on $V_i=V_i(0)$ required to enforce $\theta=0$, evaluated at $U_i(\tau(t))$ with $U_o(\tau(t))=U_w(t)$. Thus the argument below labels corresponding rays by receiver time. There is no time Jacobian multiplying the field. For fixed $l$,

$$
 \boxed{\theta_q(hz)=h^2 F_0^2 l B_* I^2+O(h^3),\qquad
 f_i(hz)=\frac{2h F_0^2 l B_*}{\Lambda}\, I S+O(h^2).} \tag{1}
$$

The first finite-width adjustment retains the motion of the perturbed trigger and the direct marker and $\delta X$ forcing. Use a prime for a $z$ derivative and $\int$ without limits for integration from $0$ to $z$. Set $e_h=|l|+h$, with $l$ bounded, and define

$$
\begin{aligned}
 \sigma &= l S+h(2I-4zS/3), & \psi &=\int\sigma,\\
 j&=-\tfrac23\int I\sigma, & M&=j+I\psi,\\
 T&=-3\beta j-\frac{K}{3h_m}M, &
 T'&=2\beta I\sigma-\frac K{3h_m}(S\psi+I\sigma/3).
\end{aligned}
$$

Then

$$
 \theta_q(hz)=h^2 F_0^2 T+O(h^3 e_h),\qquad
 f_i(hz)=\frac{h F_0^2}{\Lambda}T'+O(h^2 e_h).                         \tag{2}
$$

For $l=O(h)$ the natural orders thus become $h^3$ and $h^2$ respectively. For fixed nonzero $l$ the adjustment alone retains only part of the next coefficient. As a sign check, $I\le zS$ implies $\sigma\le(l+2hz/3)S$. If $d_*/w>Z_*/2$ then $T'>0$ wherever $I>0$, since $\beta<0$. The benchmark has $d_*/w=12$. Uniform absolute errors alone cannot certify a sign arbitrarily close to a flat onset.

## Derivation and error control

On the scaled interval $d/dz=h\,d/dt$. The background satisfies $\dot X=-\gamma X-Bu$, $\dot d=\gamma X^2$, $\dot u=F-V'-3Hu$, $\dot Z=100(u-Z/c)$ and $\dot a=aH$. Bounded coefficients give $u=O(h)$, $\phi,Z=O(h^2)$, $a/a_0=1+hHz+O(h^2)$ and $X/X_0=1-h\gamma z+O(h^2)$. Hence

$$
 y'=(X/X_0)^2,\quad y=z-h\gamma z^2+O(h^2),\qquad
 u=h F_0 I+O(h^2).
$$

The expansion uses the actual trigger coordinate even if the saturation time shifts. The nonnegative source and the integral estimate in the [gate argument](../../checkpoint_2026_12_15/causal/GATE.md) keep the solution on the small-field branch.

For the scalar perturbation $\dot\chi=s$ the only apparently singular term in $s'$ comes from $h X B_d\delta d/c^4$. Its factor $h/w=1/r$ is bounded. Here the scalar and [transfer equations](../../checkpoint_2026_12_15/pulse/TRANSFER.md) take the form

$$
 \dot s=-3Hs-(K+V'')\chi-3u(\theta+Kv/3)
        +4FN/3+c^{-4}[B\delta X+X(B_\phi\chi+B_d\delta d)-\delta Z],
 \qquad \delta\dot Z=100[s-(\delta Z+ZN/3)/c].
$$

The remaining material equations include

$$
\begin{aligned}
 \delta\dot X&=-\gamma\delta X-Bs-u(B_\phi\chi+B_d\delta d),&
 \delta\dot d&=2\gamma X\delta X,\\
 P&=\delta p=\delta e/3+2us/3-4V'\chi/3,&
 \dot J&=-3HJ-P,\qquad h_m v=J+u\chi,\\
 \delta\dot e&=-3H(\delta e+P)-3(h_m+u^2)(\theta+Kv/3)+KJ,&
 \dot N&=-3\theta.
\end{aligned}
$$

In the inverse $\theta=0$. In the quiet problem put $\Delta=\delta e-3HJ$, $g=a^{3/2}q$, $Y/g=D_w+2I_w$ where $I_w$ integrates the arriving characteristic derivative. The [clock and wave equations](../../checkpoint_2026_12_15/causal/inversion.py) read

$$
\begin{aligned}
 \theta&=AC+\Theta,\qquad \Theta=-3\beta J-Kv/3,\\
 A\dot C&=-\Lambda(I_w+D_w/2)-A B_c\Delta,\quad
 B_c=\frac{3a^2}{q}[3(h_m+u^2)+(1/2-G)\beta],\\
 \dot D_w&=(G-1)\beta(D_w+2I_w)+6a^3\Delta/g.
\end{aligned}                                                          \tag{3}
$$

On a receiver triangle of side $hZ_*$ its bounded potential and double integral give $\|f_w-I_w\|_\infty\le C_* h^2(\|I_w\|_\infty+\|D_w\|_\infty)$ by absorbing the iterated field term. Here $f_w$ is the initial exterior ray. In the quiet case $f_w=0$, so $I_w=O(h^2\|D_w\|_\infty)$.

For clarity, the scaled linear system first has bounded coefficients and bounded initial data, hence bounded states by Gronwall and the triangle estimate. Integrating $\delta d$ gives $\delta d/r=O(e_h)$ and then $s=O(e_h)$, $\chi,\delta Z=O(h e_h)$. Thus $P-\delta e/3=O(h e_h)$ and $u\chi=O(h^2 e_h)$. Integrating the momentum, energy and, for the quiet case, clock system from zero gives $J,\delta e,\theta=O(h^2 e_h)$. In $\dot\Delta$ the pressure cancels, leaving terms of order $h^2 e_h$. Consequently $\Delta=O(h^3 e_h)$, and (3) gives $D_w,C=O(h^4 e_h)$ in the quiet case. No incoming field of order $h e_h$ is generated by this quiet evolution.

With $b=4/3+\delta=2/3$ and $D=l+2\delta h z$, the scalar equation now gives
$s'/F_0=D S'+h b S+O(h e_h)$.
Its primitive is $\sigma+O(h e_h)$. The pressure equation gives $J=h^2 F_0^2 j+O(h^3 e_h)$ and $h_m v=h^2 F_0^2 M+O(h^3 e_h)$ with the same bounds on their scaled derivative errors. Thus $\Theta=h^2 F_0^2 T+O(h^3 e_h)$ through one scaled derivative. Dropping terms proportional to $h$ in $\sigma$ gives $j=-l I^2/3$, $M=2l I^2/3$ at leading order, explaining both coefficients in (1).

To hide the expansion set $C=-\Theta/A$. Then

$$
 \Lambda(I_w+D_w/2)=\dot\Theta-(\dot A/A)\Theta-A B_c\Delta.             \tag{4}
$$

The right side is $h F_0^2 T'+O(h^2 e_h)$, implying $D_w=O(h^2 e_h)$ and $f_w-I_w=O(h^3 e_h)$. On the selected ray the dust inverse is the identity plus an integral over a length $O(h)$ against a bounded kernel. This proves (2). The same bounds in the forward direction give, for an additional compatible interior trace $f=O(h e_h)$ in mapped time,

$$
 \theta(hz)=h^2 F_0^2 T(z)-\Lambda\int_0^{hz}f(t)\,dt+O(h^3 e_h).
$$

Indeed the inverse Volterra integral can be undone on this short interval by a convergent Neumann series. The driven $C$ is now $O(h^2 e_h)$, leaving the estimates for $J,\delta e,\Delta$ unchanged.

## First correction in both scalings

The following shape functions are zero initially. Write $\nu=\gamma+4H$ and
$D_1=(\gamma-4H)lz-8H\delta h z^2$. Define

$$
\begin{aligned}
 U_1'&=-3H I-\nu z S-\gamma z^2 S',\\
 \sigma_1&=D_1 S-\gamma z^2 D S'
 -\int\left[D_1' S+3H\sigma+h b\nu z S+2h\gamma z^2 S'\right],&
 \psi_1&=\int\sigma_1,\\
 j_1'&=-4Hj-\tfrac23(U_1\sigma+I\sigma_1),&
 M_1&=j_1+I\psi_1+U_1\psi,\\
 T_1&=-3\beta j_1-9H h_m z j-\frac K{3h_m}(M_1+2HzM).
\end{aligned}                                                          \tag{5}
$$

To justify the error at a moving saturation point, avoid Taylor expansion of $S'$ across the join. One more integration of the material equations gives

$$
 \delta X/X_0=\delta(1-h\gamma z)+O(h e_h),\qquad
 \delta d/r=D-2\delta\gamma h^2 z^2+O(h^2 e_h).
$$

The second error holds also for the $z$ derivative. Factor the entire $B_d$ term of $s'/F_0$ as

$$
 \frac{d}{dz}S(y)\,Q,\qquad
 Q=\frac{\delta d}{r}\frac{X_0}{X}\left(\frac{c_0}{c}\right)^4 p(\phi)
   =D+hD_1+O(h^2 e_h).
$$

The bound for $Q$ holds through one derivative by the background equations. Integration by parts leaves $Q S(y)-\int Q' S(y)$. Now use $S(y)=S-h\gamma z^2 S'+O(h^2)$ uniformly, which needs only a Lipschitz first derivative. The remaining terms of $s'/F_0$ equal
$h b[S-h(\nu z S+\gamma z^2 S')]-3hH\sigma+O(h^2 e_h)$.
Here the perturbed memory is $O(h e_h)$ and the mass term $(K+V'')\chi$ is $O(h e_h)$ before multiplication by $h$. This gives (5) and

$$
 u=h F_0[I+hU_1+O(h^2)],\qquad
 s=F_0[\sigma+h\sigma_1+O(h^2 e_h)] .
$$

In the momentum equation $\delta e=3HJ+O(h^3 e_h)$ gives the factor $-4Hj$. Also $V'\chi=O(h^3 e_h)$. At activation $\dot\beta=3Hh_m$ and $(K/h_m)^{\cdot}=2HK/h_m$. Consequently
$\Theta=h^2 F_0^2[T+hT_1+O(h^2 e_h)]$ through one scaled derivative. This also gives the quiet expansion to absolute error $O(h^4 e_h)$ since $C=O(h^4 e_h)$ there.

For the inverse define
$a_A=(\dot A/A)_0=-(2+12x/q)H$ and
$D_{\rm rec}=-(G-1)\beta-a_A$.
Equation (3) gives $D_w/2=h^2 F_0^2(G-1)\beta T/\Lambda+O(h^3 e_h)$.
Using $\dot\Lambda/\Lambda=-7H/2$ in (4), both $I_w$ and $f_w$ have the expansion

$$
 \frac{h F_0^2}{\Lambda}\left[
   T'+h\left(T_1'+\tfrac72 Hz T'+D_{\rm rec}T\right)\right]+O(h^3 e_h). \tag{6}
$$

## Which propagation terms remain on the initial slice?

The two vacuum triangles at the receiver and just inside the dust have area $O(h^2)$. Two other vacuum regions have fixed extent in one null coordinate, so each contributes at the order retained here. Let $R_d$ denote the dust radius at first contact, $H_o,\beta_o,\rho$ its exterior rate, signed extrinsic coefficient and density in [the dust notation](../../checkpoint_2026_12_15/incident/TRANSMISSION.md), and $\eta_d=12\mu/(mR_d^2+6\mu)$. Use the radial primitive $P_\mu$ in that note. In the next equations all dots denote differentiation with respect to receiver time, including along the matched ray. Evaluate at $t=0$ and put

$$
\begin{aligned}
 c_o&=\tfrac12\dot U_w[P_\mu(a)-P_\mu(R_d)],\\
 c_d&=\dot\tau[5(2\rho)/4+\eta_d(\beta_o-H_o)],\\
 c_i&=\tfrac12\dot U_i[P_0(R_d)-P_0(\tan(-U_i))].
\end{aligned}
$$

The first two terms are the diagonal of the dust inverse after changing clocks. Thus in (6) replacing $D_{\rm rec}$ by $D_{\rm rec}+c_o+c_d$ gives $f_i$ in mapped time. The last term comes from continuing this ray back to $T_i=0$. At fixed $U$, the integral of the core potential divided by four from $V=-U$ to $V_i(0)$ equals half the indicated radial primitive difference at the initial corner. Indeed $dr/dV=(1+r^2)/2$. Freezing each kernel at the corner incurs an error $O(h)$ in that kernel, multiplied by $O(h)$ integration length and $O(h e_h)$ input. The sign is positive in the backward vacuum integral. See [the angular analysis](ANGLES.md) for cancellations between these coefficients.

Finally write $x_i=-U_i$ on $T_i=0$, $z_i=(x_i(0)-x_i)/(h\dot U_i(0))$ and $\alpha=\ddot U_i(0)/(2\dot U_i(0))$. Then $z=z_i-h\alpha z_i^2+O(h^2)$. For clarity, $\dot U_i=\dot U_w(b_o-v_d)/(b_i-v_d)$ where $b_o,b_i$ are the two positive dust factors and $v_d=-dR_d/d\tau$ in [the trajectory code](../../checkpoint_2026_12_15/return_wave/coupled.py). Differentiating $\dot U_w=1/[a(H-\beta)]$ gives $\ddot U_w/\dot U_w=-H+4R-(1-2x)\dot U_w/a$ at activation. The displacement on the initial slice, with all shapes now evaluated at $z_i$, is

$$
 \boxed{p(z_i)=\frac{h F_0^2}{\Lambda}
 \left[T'+h\left(T_1'+\tfrac72 H z_i T'
 +(D_{\rm rec}+c_o+c_d+c_i)T-\alpha z_i^2 T''\right)\right]+O(h^3 e_h).} \tag{7}
$$

For fixed gates with a Lipschitz second derivative the error also holds through one scaled derivative. In the scalar source one can then expand $S'(y)$ to first order with quadratic remainder. Differentiating the momentum and energy equations once more in $z$ preserves the scaled orders since derivatives of $S(y)$ up to order two are bounded. Differentiating a Volterra integral in $z$ preserves its factor $h$, including its endpoint term. The same argument on the shrinking triangles preserves the two factors of $h$. This gives the differentiated expansion before retiming, and the extra gate derivative controls the Taylor remainder for $T''$ in the clock change. The unscaled physical time derivative on $T_i=0$ equals $p'(z_i)/(h\dot U_i(0))+O(h^2 e_h)$, because the difference from the negative spatial derivative is $2\partial_V\Phi_i$, a potential integral in $U$ over length $O(h)$ from a quiet front. The derivative estimate need not be uniform as a rounding scale goes to zero.

## Checks and limits

[The implementation](next_order.py) uses cumulative Simpson integration and differentiates only the smaller correction by a cubic spline with zero front slope. [The checker](check_limit.py) verifies identities in (5), the clock curvature and the expansion of the integrated arrival $I_w$ against the closed inverse ODE. At degree 20 and rounding parameter $0.025$ the maximum absolute error in (6), divided by peak absolute arrival, is as follows. Each row shrinks the width and observation time by the same factor. In the last column the passive radiation variation compensates the rescaled $\delta d(0)$ on the **same** background.

| Shrink factor | Fixed marker direction | $l=-16h$ |
| ---: | ---: | ---: |
| 32 | $1.712\times10^{-6}$ | $1.703\times10^{-6}$ |
| 64 | $4.277\times10^{-7}$ | $4.256\times10^{-7}$ |
| 128 | $1.069\times10^{-7}$ | $1.064\times10^{-7}$ |

These ratios test the expected quadratic decrease in relative error. They do not bound the error at the original width. In particular $V''(0)=53000$ multiplies an omitted term and $p(\phi)$ changes on a small field scale. At the original width the correction in (6) slightly increases the calculated relative error, from about $0.00312$ to $0.00323$. Narrowing the gate, increasing angular degree and removing the rounding are different limits. No estimate here is uniform in degree or extends to a fixed long observation time.
