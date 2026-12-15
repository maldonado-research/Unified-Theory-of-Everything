# The force sign at every candidate turn

Use only conditions 1 and 2 of [the worldline comparison](POLE.md). At **every** zero of the material expansion through proper time 5, the signed oscillator force $F$ and comoving-frame material energy density $R$ satisfy
$$
 -0.029<F<-0.00228,\qquad 0.000226<R<0.00065 .
$$
This strengthens the earlier [history criterion](../memory/NONLINEAR.md) in one respect. No lower bound on the final drive is assumed. The force margin obtained here is smaller. There is no restriction to an exactly prescribed set of terminal oscillator energies.

## Proof

Retain the notation of the comparison. After exit $s=t-t_s$, $P=c^3u$, $l=P-gZ/100$, $g=\sqrt8$, where $Z$ is the rate-100 filter of the actual trajectory and $|Z_N-Z|<0.000163$. In conformal time the ratio $z=Z/P$ satisfies
$$
 z'=100(g/c^2-z)+gz^2-z[c^4(G-V_\phi)-g\delta]/P .
$$
The last term is nonpositive. On $4\le z\le22$ the remaining expression is less than $-40$ by convexity and the endpoint tests with $c\ge0.95$. Since $z\le22$ at entry and $0.5/1.07>18/40$, we have $z\le4$ by $s=0.5$ and thereafter. Thus $l>0.8868P>0.76u$. In proper time,
$$
 \dot l=c^3(G-V_\phi)-g\delta/c-8u
 >0.0054-10.6l .
$$
It follows that $l>0.0005$ for $s\ge1.5$. Every zero has $s>2.05$, so the last 0.5 conformal units have $s>2.05-0.5(1.07)>1.5$. Over this interval $f=gP/c^2>2.82(0.0005)/1.07^2$. Nonnegativity of the earlier drive gives
$$
 Z_N>2.82(0.0005)(1-e^{-50})/1.07^2-0.000163>0.00106 .
$$
In the other direction $l\le0.029e^{-6.5s}+0.0116/6.5<0.00179$ there at the zero, hence $Z_N<4(0.00179)/0.8868+0.000163$. These bounds imply the stated force range via $F=-g Z_N/c^4$.

Every zero occurs at or before the first zero of the upper comparison $j$. Thus $h\ge-0.0012$ on its post-shoulder history and $h>0$ earlier. Since $3u^2+4R\le6A$ and $u\ge0$, the energy identity gives
$$
 R>0.013-0.001(0.01223)-0.0012(6)(0.00065)(5)-0.01272-0.006^2/2>0.000226 .
$$
The upper bound follows from $R\le A$. See [the exact arithmetic](check_force.py).

## A necessary condition at an isotropic pole

Write $\mathcal K=G^{(4)}_{UU}/3-\Theta^2-a^{-2}$. A zero with $\dot\Theta\le0$ requires
$$
 \mathcal K+\frac{D^2 R-3FG}{12R}>0.002 .
$$
For example, if $G\le0$ and $\mathcal K\le0.001$ at that zero, then **$D^2 R>2.712\times10^{-6}$**. This follows from $FG\ge0$ and the lower bound on $R$. The inequality concerns the physical projected spatial Laplacian. It tests a possible maximum or a degenerate turn, and does not apply to a point that is still contracting with nonzero rate during a global turn.
