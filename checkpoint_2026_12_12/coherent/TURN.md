# A finite first turn for every donor angle

**Result.** Start the [radiation receiver](MODEL.md) from vacuum with the specified two-mode donor at any angle. At donor cutoff let at least 99.36% of the comoving energy be accessible, with the rest in radiation. Immediately use the finite rotation of rate 5000 and the staged dissipation below. The scalar crosses the crest and the shell reaches $H=0$ with $\dot H>0.0019$ and $a>4.56$ within **4.449** wall time units of cutoff. This is a sufficient condition, with no optimization of the constants.

The [two-coordinate rule using the geometry](TWO.md) meets this hypothesis at cap 250. It needs the arriving donor clock, its rate and the radius. Isotropic release into a two-component scalar with a radial potential gives exactly the equations below without selecting the incident angle. Reading the direction at cutoff and coupling only that direction to a single scalar gives the same radial solution. The [optimal signed receiver](CONTROL.md) also meets the hypothesis at cap 200. The proof uses inequalities over the whole input circle. It makes no inference from a finite set of trajectories.

Here time starts at cutoff. Put $w=0.0012$, $d=0.00003$, $V_b=0.01272$. Use the same potential as [the earlier shell](../wave_capture/simulate.py) along the positive radial direction. Let
$$
\gamma(\phi)=1+7\min(1,\max(0,(\phi-w)/d)).
$$
This keeps damping modest up to the barrier and increases it as the field descends. The energy removed from the scalar goes into radiation. This chosen material law is a hypothesis. The proof says nothing about a permanent expansion or about physical realizability of the clocks, radiation stress, or conversion law.

## Initial box and rotation

Use the [radiation launch enclosures](ANGLES.md). At cutoff $9.391<\mu<9.402$, $4.699<a_0\le4.7$ and
$$
0.01300<e_0<0.01303,\qquad 0.01340<-H_0<0.01348 .
$$
Through $T=0.029$, a first exit argument gives $4.69<a\le4.7$, $-0.017<H<0$, $e<0.01308$. Indeed $\dot e\le6|H|e$, $a\ge a_0(1-0.017T)$ and $-6(1+e)e\le\dot H\le a^{-2}$ in that box since $a^2>2\mu$. Integrating improves all bounds (use $\exp(b)\le1/(1-b)$). Nonnegative radiation and the nonnegative potential give $|u|,|x|<0.162$ throughout.

Consider first $0\le t\le\tau=\pi/5000<0.000629$. The rotation angle $\theta(t)$ increases from zero to $\pi/2$. The field cannot yet reach $w$. For a rigorous positivity argument use the radial potential $V(|\phi|)$ along the line through the initial stored vector. On this short interval $|V'|\le53000|\phi|$. Write $x_i=\sqrt{2\eta e_0}$. Without the nonrotation forces the solution would be $(u,x)=x_i(\sin\theta,\cos\theta)$. The propagator is orthogonal, so the error in norm is at most
$$
\tau(53000\tau+1+0.034)\,0.162 .
$$
In particular $|x(\tau)|$ obeys this bound, and $\dot x=-2Hx$ afterward gives $|x|<0.004$ through $T$.

To see the sign even near zero, put $U(t)=\sup_{s\le t}|u(s)|$. In the variation of constants formula for $u$, the forcing $-2Hx$ is multiplied by $\sin(\theta(t)-\theta(s))$, bounded by $\sin\theta(t)$. Thus
$$
|u(t)-x_i\sin\theta(t)|
\le \tau(53000\tau+1)U(t)+0.034\tau\,0.162\sin\theta(t).
$$
For $0<t\le\tau$, taking suprema first yields $U(t)<1.03 x_i\sin\theta(t)$ since $x_i>0.16$. Substituting back gives $u(t)>0$ for $0<t\le\tau$. This also justifies the same calculation for the original scalar on the positive branch.

## Crossing the barrier before the shell turns

During an increasing climb, $\int u^2dt=\int u\,d\phi$. Up to the first crest or stall this loss is less than
$$
\int_0^w\sqrt{2(0.01308-V(\phi))}\,d\phi <0.000135 .
$$
The bound includes the rotation. The energy $V+(u^2+x^2)/2$ changes by $-H(3u^2+2x^2)-\gamma u^2$ per unit time. Hence after the rotation, until the crest,
$$
V+u^2/2>0.9936(0.01300)-0.000135-0.004^2/2>0.01277.
$$
Stalling is impossible. The time to the crest is at most
$$
\tau+\int_0^w\frac{d\phi}{\sqrt{2(0.01277-V(\phi))}}<0.025 .
$$
Both integrals use monotone upper sums over 16 equal bins of the increasing cubic. The [checker](check_turn.py) rounds every square root upward using integer arithmetic.

At the crest $u>0.01$. On the shoulder $0\le -V'<0.008$ and $\dot u\ge-8u$, so traversing $d$ takes less than 0.004. The potential drops by at most $0.008d$, giving $A=e-V<0.00037$ and $u<0.028$ on the shoulder. Heating up to its end is less than $I=0.000135+8(0.028)d$. Radiation obeys $\rho\le(0.0064\cdot0.01303+I)/(1-4\cdot0.017T)<0.00023$. Integrating the acceleration equation sharpens the contraction bound there to
$$
-H < 0.01348+1.01308\left[3I+2(0.162^2\cdot0.000629+0.004^2T)+4(0.00023)T\right]<0.0141 .
$$

## Proving a turn with a finite sequence of rational inequalities

Beyond the shoulder the quadratic potential has $0\le -V'<0.008$ until its minimum at $\phi>3$. For up to five time units or until the first zero of $H$, whichever comes first, $\phi<0.162T+5(0.028)<3$ and $u\ge0$ by the inward force at $u=0$. These estimates close together with the following bounds. Until the first zero of $H$, with $h=-H$,
$$
\dot u\le 0.008-7.95u,\qquad
\dot A\le h(4A+u^2)+0.008u,\qquad
\dot H=a^{-2}-2\mu a^{-4}-(1+e)(4A+u^2).
$$
The identity $3u^2+2x^2+4\rho=4A+u^2$ avoids counting stored energy twice.

Start with lower radius $b=4.69$ and upper bounds $l=0.0141$ for $h$, $U=0.028$ for $u$, $P=0.00037$ for $A$. For each cell of length $\Delta=0.02$, provisionally take $\dot H>0$ up to the first zero. The acceleration is strictly positive at the start by the bounds below. Form
$$
b_1=b-4.7 l\Delta,\qquad
P_1=\frac{P+\Delta(lU^2+0.008U)}{1-4l\Delta},\qquad
m=b_1^{-2}-18.9 b_1^{-4}-1.016(4P_1+U^2).
$$
The first two bounds hold throughout the cell by integration, using the supremum of $A$ on the right. The velocity upper bound $U\ge0.008/7.95$ holds throughout by scalar comparison. The geometric lower bound increases with $a$ in this radius range. The checker verifies $P_1+V_b<0.016$ and $m>0.0019$ at every step, ruling out a first failure of the acceleration inequality. Update $b,P$ to $b_1,P_1$ and
$$
l\gets l-\Delta m,\qquad U\gets (U+0.008\Delta)/(1+7.95\Delta).
$$
For the velocity update compare to the exact exponential decay toward $0.008/7.95$, using $\exp(-v)\le1/(1+v)$. Every bound is rounded outward to a multiple of $10^{-12}$.

After 221 cells the upper bound for $h$ is negative. Thus a first zero must already have occurred, with $a>4.56029$ even at the lowest allowed radius in these cells. The ODE is regular in the bounded region, radiation stays nonnegative and the strictly positive derivative gives an expanding interval immediately afterward. No interval beyond that first crossing is certified here.
