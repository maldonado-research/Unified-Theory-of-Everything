# How a uniform pulse can reveal an existing difference

Keep the [original illumination](../../checkpoint_2026_12_12/coherent/ANGLES.md), [guarded receiver](../../checkpoint_2026_12_12/autonomous/MODEL.md) and [material law](../../checkpoint_2026_12_13/bath/ACTION.md). Give the material marker count density $n$ at first light the additional factor
$$
 m(\omega)=1+\epsilon Q(\omega),\qquad |\epsilon|\le0.01 .
$$
Here $Q$ is a real scalar harmonic of degree $\ell\ge2$ with peak absolute value one. Its zero mean preserves total count. Use the same normal flow on the round shell at zero initial energy above tension. The [zero-inertia equations](../../checkpoint_2026_12_12/autonomous/SPATIAL.md) alone do not select this velocity. Assume no independent angular disturbances. The marker has no assigned rest energy in this model. Its variation must be supplied as initial data.

## Activation time

While the starter is off, $\phi=u=0$, the oscillators are quiet and $n=m c_*^{-3}$ with $c_*=a/4.7$. The physical stores $x,D,\rho$ obey the uniform equations. In particular $M=n^{2/3}=m^{2/3}c_*^{-2}$. The trigger depends on $D/M^2$. The bound $c_*^4 D\le2\lambda T e_{\rm cut}<2.299\times10^{-6}$ throughout loading follows by integrating $\lambda c_*^4x^2$ and using the nondecreasing total comoving energy, $T<0.00882$, $e_{\rm cut}<0.01303$ and $\lambda=0.01$. This lies below $z_0(0.99)^{4/3}$ with $z_0=2.4\times10^{-6}$. No activation occurs during loading.

From cutoff set $t=0$, $X_0=c_*^2x|_0$, $d_0=c_*^4D|_0$. On the passive solution $c_*^2x=X_0e^{-\lambda t}$ and $c_*^4D=d_0+X_0^2(1-e^{-2\lambda t})/2$. Hence the threshold time and its derivative are
$$
 t_i(m)=-\frac1{2\lambda}\log\left(1-\frac{2(z_0m^{4/3}-d_0)}{X_0^2}\right),\qquad
 T_i=t'_i(1)=\frac{4z_0}{3\lambda X_i^2},
$$
where $X_i=X_0 e^{-\lambda t_i(1)}$. The central launch gives $t_i(1)=0.0013700474$, $T_i=0.0123030434$. The extrapolated passive times for factors 0.99 and 1.01 are 0.0012472226 and 0.0014932826. The first event on the shell follows directly. At first order later events also follow from differentiation at the common onset. Finite differences at different places require accounting for communication.

For the central launch and $\ell\le48$ even the entire passive trigger graph is spacelike under the assumed dormant geometry. Indeed $t_i'<0.01251$, and $dT_{\rm ext}/dt=a(1+e)/f(a)<0.22$ with $a>4.698$ through this short window. Use the [contraction bounds](../../checkpoint_2026_12_13/bath/TURN.md). The spread is below 0.000056 in static time. Reaching the receding donor at $r<4.6966$ requires tortoise distance above $(4.698-4.6966)/(1+4.7^2)>0.0000606$. Angular speed in the vacuum is at most $\sqrt f/r\le\sqrt{1+1/(4\mu)}<1.014$. The great-circle Bernstein inequality gives $|\nabla Q|\le\ell$. Thus between any two triggers a signal could traverse at most $1.014(0.22)(0.01251)(0.01)(48)<0.0014$ times their angular separation. This argument assumes causal domain of dependence and does not prove nonlinear well-posedness.

## First nonzero responses

Take the first variation at zero contrast, suppress $Q$, and then expand to the right in $\tau=t-t_i(1)$. Let
$$
 A_2=3P x_i M_i(\lambda X_i^2/w)^2,\quad C=2 A_2^2 T_i/9,\quad P=50,\quad w=2\times10^{-7}.
$$
The starter is $P M$ times the smoothstep of $(D/M^2-z_0)/w$ times a field factor initially one. Its force on the scalar begins as $A_2\tau^2$ and the force variation as $-2A_2 T_i\tau$. The potential slope, damping and initially quiet reservoir enter later. Thus
$$
 u\sim A_2\tau^3/3,\quad \delta u\sim-A_2T_i\tau^2,\quad
 \chi=\delta\phi\sim-A_2 T_i\tau^3/3 .
$$

Use [the shifted equations](../scalar/MASTER.md) and zero incoming gravitational data near onset. The material work term $-\delta(Fu)$ gives $\delta R\sim3C\tau^5/2$, canceling $u\delta u$ in total density at this order. Pressure retains the contrast. Conservation yields
$$
 \delta p\sim-C\tau^5,\qquad J\sim C\tau^6/6,\qquad
 \delta e\sim H_i C\tau^6/2 .
$$
The last term depends on slicing. The comoving pressure has the same leading term as $\delta p$. The comoving density $\Delta=\delta e-3HJ$ cancels through order six.

With $\beta=-(1+e)$, $h=e+p$, $q=\ell(\ell+2)-3+6\mu/a^2$, the master equations give
$$
 \dot\Delta+3H\Delta=qJ/a^2+hHY/(2a^3),\qquad
 \boxed{\Delta\sim q_i C\tau^7/(42a_i^2)} .
$$
In detail $\dot z_n=\beta\dot Y-6aqJ$ and $\dot Y=-z_n+G(H+\beta)Y+2\mathcal G P_+$. Integration of the initially quiet bulk wave puts $P_+$ one order higher than $Y$. Thus $z_n\sim-a_i q_i C\tau^7/7$ and $Y\sim a_i q_i C\tau^8/56$. The lapse, shift and spatial potential are of order seven and the potential derivative of order six, consistent with neglecting their feedback in the leading matter terms. These right-hand expansions at fixed degree apply to the quiet finite reservoir and exponential comparison. They need not be uniform through the time spread of a finite perturbation.

## A surviving record

In the chosen law the unmatched radiation label $r_0=\rho/M^2$ has zero material derivative after cutoff. At cutoff it equals the homogeneous label times $m^{-4/3}$. The homogeneous value is strictly positive because the [regularized writer](../../checkpoint_2026_12_12/autonomous/WRITE.md) gives $|fx|<|j|$ on every nonzero input interval, so the unmatched power is positive. A smooth invertible material flow preserves nonconstancy. This mechanism therefore cannot reproduce a target that requires **every individual label** to be homogeneous. After transfer the reduced stress depends on a combination of labels. This argument leaves open matching that combination, a density dip or a local contraction by a different history.
