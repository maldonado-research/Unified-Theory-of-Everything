# A wave reservoir that stays on the shell

The [reversible example](ACTION.md) puts both waves in the bulk. Here we make a different choice. One lead models the arriving wave locally. The other is a continuum of degrees of freedom attached to each material element of the wall. Its coordinate $\xi\ge0$ is internal. No bulk radius is assigned to it. This construction retains the directional coupling of [HDblast #227](https://github.com/maldonado-research/HDblast/blob/6efc381d7fadd3948c82d4624c35d205d5ddd8bc/research/HDBLAST_RESONANT_CAPTURE_20261212/mechanics.md). It does not inherit time-reversal symmetry from the two-mode example.

## What redshifts as radiation?

Work per unit comoving solid angle with proper time $\tau$, radius $a$, $q=a^3$, $Q=\sqrt q$, $\theta=3H=\dot q/q$ and $d\eta=d\tau/a$. Use a canonical internal field $w$ with action

$$
S_w=\tfrac12\int d\tau\,d\xi\,[a\dot w^2-a^{-1}w_\xi^2]
=\tfrac12\int d\eta\,d\xi\,[(\partial_\eta w)^2-w_\xi^2].
$$

The wave equation in conformal time is exact. Varying the lapse and volume at fixed $w$ gives density $r_w=\int[(\partial_\eta w)^2+w_\xi^2]d\xi/(2a^4)$ and pressure $p_w=r_w/3$. This is a mechanical equation of state. No thermal distribution has been assumed. For example, a wall with a conserved material current of rest density $n=a^{-3}$ and unit velocity $U$ can use the induced volume density times $[n^{2/3}(U\cdot\partial w)^2-n^{4/3}w_\xi^2]/2$. We use the homogeneous sector with fixed comoving material content. Additional material energy, gradients and fluctuations would need their own model.

At $\xi=0$ define $Y=w/Q$ and the incoming and outgoing amplitudes

$$
h=\frac{\dot w+w_\xi/a}{2Q},\qquad r_Y=\frac{\dot w-w_\xi/a}{2Q}.
$$

Integrating the wave equation gives $\dot r_w+4Hr_w=r_Y^2-h^2$ with no flux at infinity at finite time. On an initially empty half-line $h=0$. The outgoing waves then contribute to the surface stress even when they have left the endpoint. A finite line can echo.

## Two interactions with the same fixed-volume experiment

The driving line has endpoint $A$, inward-to-domain normal derivative $A_x$ and amplitudes $j=(\dot A+A_x)/2$, $r_A=(\dot A-A_x)/2$. Its boundary variation is $qA_x\delta A$. The wall scalar has action $\int q(u^2/2-V)d\tau$, $u=\dot\phi$. Define $B(0)=0$, $B'=b$ and choose

$$
S_{\rm int}=\int d\tau\left\{q[(B+Y)\dot A+(B+Y/2)\dot Y]+\dot q\,g(\phi)(A+Y)\right\}.
$$

At fixed $q$ the first part differs from the unit gyrator in HDblast by a total derivative $q\,d(AY/2+Y^2/4)/d\tau$. The $g$ term vanishes at fixed volume. In a moving volume it is a genuine interaction. In material variables its integrand is the wall volume times $\nabla_i U^i\, g(A+Y)$. Nonzero $g'$ makes the reference value of $A$ physical. We set $A=0$ at first light. The two choices are

* **Base** uses $g=0$.
* **Adjusted** uses $g=B_* f((\phi-0.08)/0.08)$ with $B_*=B(\phi_*)$ at the potential minimum. Use $f=0$ below 0, $3s^2-2s^3$ on $0\le s\le1$, and $f=1$ above 1.

The thresholds are illustrative. We chose them to make the actions agree through both reference turns and to complete the change before the late calculation. No measurement fixes this choice. It is a counterexample to extrapolating the early response uniquely. The actions have the same fixed-volume **wave and scalar equations**. Their pressures can differ even at an instant when $\dot q=0$.

## Variation, power and pressure

Set $D=B+Y$, $d=D-g$, $\beta=B-g$, $C=(\beta+d)/2$, $Z=bu+\theta C$. Vary at fixed independent coordinates $A,w,\phi,q$ **before** solving for the waves. In particular $\delta Y=-Y\,\delta q/(2q)$ in the volume variation. The internal line gives $a^{-1}w_\xi\,\delta w$. The two endpoint equations are

$$
A_x=\dot w/Q+Z,\qquad w_\xi/(aQ)=-\dot A+Z .
$$

Consequently

$$
r_A=-h,\qquad r_Y=j-Z,\qquad \dot A=j-h,\qquad \dot D=j+h-\theta d .
$$

The interaction has zero lapse energy because its time derivatives appear linearly, including $\dot q$. Its scalar force and volume pressure follow by the Euler variations with respect to $\phi$ (divided by $q$) and $q$,

$$
F=b(2j-bu-\theta d)+\theta g'(A+Y),\qquad
P=C(2j-Z)+Ybu/2-g'u(A+Y).
$$

The full power check works even with incoming bath waves,

$$
j^2+h^2-r_A^2-r_Y^2=u F+\theta P .
$$

Leaving out the last term changes the energy balance. The negative pressure is consequential. In the base model, once $u,j,D$ vanish at the minimum, $P=-3HB_*^2/4$ while the bath receives $9H^2 B_*^2/4$. This is work during expansion. For constant $g=B_*$ the two terms instead vanish at $u=j=d=0,\ \phi=\phi_*$. See [the symbolic variation](check_wall.py).

## Coupling to the HDblast trajectory

For $h=0$ use a separate phenomenological friction $\gamma=1$ and retain its heat as ordinary radiation. Write $r=r_w+r_{\rm heat}$, $e=V+u^2/2+r$, $p=u^2/2-V+r/3+P$. In the inherited dimensionless normalization the equations are

$$
\begin{aligned}
\dot u&=F-V'-(3H+\gamma)u,\qquad
\dot r=(j-Z)^2+\gamma u^2-4Hr,\\
\dot e+3H(e+p)&=j^2,\qquad
H^2=e(2+e)+\mu/a^4-1/a^2,\\
\dot H&=a^{-2}-2\mu/a^4-3(1+e)(e+p)-j^2 .
\end{aligned}
$$

The inherited incident null flux gives $\dot\mu=-2a^4(1+e+H)j^2$, consistent with differentiation of the constraint. After the pulse $\mu$ is constant. We evolve the acceleration equation through $H=0$. The two late regimes follow from the [positive-rate proof](BASIN.md) and [finite-time proof](RECOLLAPSE.md). On the adjusted plateau, $d=D-B_*$ indeed satisfies $\dot d=-3Hd$ and $P=-\beta bu-3HC^2$. The initial conditions for that plateau come from evolving through the switch.

This is an effective junction model. The incoming lead gives a local impedance and sign convention for a prescribed coherent input. The [bulk transport calculation](https://github.com/maldonado-research/HDblast/blob/6efc381d7fadd3948c82d4624c35d205d5ddd8bc/research/HDBLAST_RESONANT_CAPTURE_20261212/bulk.md) explains why a canonical free scalar in the gap cannot supply the exact Vaidya stress. We have not derived the conversion of that stress to a signed wave, the material current, the tuned gyrator, or the separate friction from a common microscopic action. No conclusion about inhomogeneous stability, energy conditions for general perturbations, or measured cosmic acceleration follows.
