# Which material labels can a pulse leave behind?

## Correction to the two driven preparations

In the [previous translation experiment](../memory/TRANSLATION.md), the prescribed density at readout is $R_*=R_b+10^{-6}$, where $R_b$ includes the reference oscillator energy. Define
$$
 Q=X^2/2+d+r_0,\qquad c^4R=Q+E,\qquad E=\tfrac12\sum_j(Y_j^2+\pi_j^2).
$$
Subscript $b$ denotes the homogeneous reference turn. When keeping $X_b,d_b,c_b$ and replacing the original oscillator energy $E_b$ by the new common energy $E$, the radiation label must be
$$
 \boxed{r_{0,*}=r_{0,b}+E_b+c_b^4\,10^{-6}-E .}
$$
The earlier expression omitted $E_b$. Taken literally it yields $R_*-E_b/c_b^4$. Use the corrected label for both pulses. The pulse shapes, common pair energies, endpoint scalar equation, local sign calculations and volume bounds all use the intended $R_*$ and stay unchanged with this repair. For the [central numerical example](../memory/REFERENCE.json) $E_b\simeq0.00033928$. The adjustment matters.

This label is constant along each worldline after writing stops. It may be specified before the imposed drive because the drive fixes $E$ and does not depend on the split of $Q$. On the post-shoulder branch choose $X_{\rm initial}=X_b e^{0.01c_bL}$ and $d_{\rm initial}=d_b-(X_{\rm initial}^2-X_b^2)/2$ on the constant clock over conformal duration $L=1.004$. They evolve to the desired values. The bounds below give $|X_b|<0.00233$ and $d_b\ge2.4\times10^{-6}$, so $d_{\rm initial}>0$. As before, the earlier scalar and metric histories are supplied. The construction does not model a launch from first light.

## A restriction independent of oscillator frequencies and clock duration

For the [guarded loading and marker experiment](../pulse/MARKER.md), we find $r_0<0.0000595$ on every worldline after cutoff, whereas $r_{0,*}>0.000175$. Thus **neither corrected label assignment can follow from that writing stage**, even with arbitrary subsequent scalar excursions and communication, if the current and source equations hold along the flow. There is a second restriction even if the split of $Q$ can change. To achieve the specified $R_*,c_b$ with $E\le5.1\times10^{-7}$, any such trajectory must satisfy both of the following.

* If $\phi\ge0$ throughout, the last transfer exit must occur more than **0.65** proper time units after cutoff.
* If the last transfer exit is by **0.044**, the field must have fallen below **$-0.0003$** somewhere on its path.

These times use the material clock of the element. Last exit means a crossing of $W=0.00004$ after which $\phi$ stays at least $W$ until readout. The homogeneous reference exits by 0.0165 and stays above the threshold through its first turn. These bounds permit repeated transfer crossings, and do not assume a bound on the perturbed turn time. The [displacement estimate](DISPLACEMENT.md) gives a complementary restriction for quiet drives of limited conformal duration.

## Proof

Write $t$ for elapsed proper time along the chosen element, with $t=0$ at cutoff. The initial [loading bounds](../../checkpoint_2026_12_13/bath/TURN.md) give $4.699<a<4.7$, $e_0<0.01303$, $x_0>0.16088$ and $x_0^2/2>0.9955e_0$. The physical stores at cutoff are uniform, with $c_0=(a/4.7)m^{-1/3}$, $0.99\le m\le1.01$. Hence
$$
 0.1597<X_0=c_0^2x_0<0.1626,\qquad
 0\le d_0+r_0=c_0^4(e_0-x_0^2/2)<0.0000595 .
$$
Here $d_0$ means the trigger at cutoff, while $r_0$ denotes the advected radiation component throughout. The [material equations](../../checkpoint_2026_12_13/bath/ACTION.md) after cutoff give
$$
 \dot X=-0.01X-B(\phi,d)\dot\phi,\qquad \dot d=0.01 X^2,\qquad \dot r_0=0 .
$$
Thus $Q$ is constant for $\phi\ge W$, including when $X$ continues to decay. We next bound $Q$ at last exit without imposing monotonicity of $\phi$.

By the [field profile](../../checkpoint_2026_12_12/autonomous/MODEL.md), $B=b/M=H'(\phi)+\chi(d) S'(\phi)$ where $H$ and $S$ vanish at zero. The main primitive $H$ lies between zero and 0.161, and is 0.161 at exit. The starter primitive $S$ is $50\phi$ for $\phi\le0$ and reaches its maximum $50W/2=0.001$ at $W$. The gate $\chi$ increases weakly from zero and stays in $[0,1]$. Introduce the accumulated impulse
$$
 J(t)=\int_0^t B\dot\phi\,dt'=H(\phi(t))+\int_0^t [S(\phi(t))-S(\phi(t'))]\,d\chi(t').
$$
This integration by parts uses $\chi(d_0)=0$ as in the marker experiment. If $\phi\ge-b$ for $b\ge0$, put $z=0.001+50b$. At any earlier time $-z\le J\le0.161+z$, and at exit $0.161\le J_{\rm exit}\le0.161+z$ since $S$ is then maximal. No factor counts the number of excursions.

The sum $Y=X+J$ satisfies $\dot Y=0.01(J-Y)$. Its value lies between the extreme values of $J$ and $X_0$ since it is an exponentially weighted average. Therefore $|X|\le C=0.1626+2z$. At exit time $t$ the integrated equation gives
$$
 |X_{\rm exit}|\le A=0.0023+50b+0.01tC,\qquad
 Q_{\rm exit}<0.0000595+0.01tC^2+A^2/2 .
$$
On the homogeneous trajectory $b=0$ and $t\le0.0165$, so $|X_b|\le|X_{\rm exit}|<0.00233$ and $Q_b<0.000067$. At its first turn the total density $e_b$ exceeds 0.013 by the nonnegative work of contraction after cutoff. The [turn bounds](../memory/NONLINEAR.md) and [velocity bound](../scalar/MATERIAL.md) give $c_b>0.966$, $u_b^2/2<10^{-6}$ and $V(\phi_b)\le0.01272$. Consequently
$$
 c_b^4 R_b>0.966^4(0.013-0.01272-10^{-6})>0.0002429,\qquad E_b>0.0001759 .
$$
This proves the lower bound on the corrected label using $E\le5.1\times10^{-7}$. Independently, the required $Q_*=c_b^4(R_b+10^{-6})-E$ exceeds 0.000243. The exit bound is below 0.000242 at $(b,t)=(0,0.65)$ and below 0.000228 at $(0.0003,0.044)$. It is increasing in $b,t$, which proves both restrictions. The [checker](check_labels.py) verifies the algebra and constants.

A large oscillator energy, different final clock or different launch law changes the comparison. In particular these inequalities give no prohibition on a local reversal with different material data.
