# How large a disturbance can the launch tolerate?

This is a **conditional nonlinear result for a material trajectory**, including a pole. Start with the [guarded loading](../pulse/MARKER.md), the actual radiation and store bounds at cutoff, the finite [oscillator mixtures](../../checkpoint_2026_12_14/net/SPECTRA.md) and no later writing or bath exchange. The marker factor on the trajectory is $0.99\le m\le1.01$. Assume a smooth solution through time 5 after cutoff, in material proper time. Spatial influences enter through two scalar quantities specified below.

* Under the stated bounds, **every such trajectory is contracting through time 2.1 and expanding at time 5**, with $\Theta(5)>0.00015$, where $3\Theta=\nabla_a U^a$. This allows an oscillatory curvature and pressure contribution with no pointwise limit on its size after the shoulder, provided its signed integral stays bounded.
* With one additional condition at zeros, there is exactly one zero in that interval, a strict local volume minimum. If all trajectories satisfy the integral test, the sum of their rest volumes must also go from contraction to expansion, with the same initial synchronization. The individual minima need not be simultaneous.

These are criteria on the fields along one path. The first test uses a signed integral after exit, so very brief large changes can be allowed there. It does not rule out a brief interval when one region still shrinks while the total grows. Both residuals vanish on the homogeneous launch. We have not bounded them for a nonuniform launch with returning gravitational waves.

## What must be controlled

Use the material equations and junction trace in [the local analysis](../memory/NONLINEAR.md), including the [earlier exchange terms](../../checkpoint_2026_12_12/autonomous/MODEL.md) where active. Write $D$ for spatial projection in the material frame, $w=|D\phi|^2$, $u=\dot\phi$, $c=n^{-1/3}$ and
$$
 a=4.7\,m^{1/3}c,\quad h=-\Theta,\quad e=V+u^2/2+R,\quad A=e-V .
$$
Here $a$ tracks the cube root of relative material volume along the trajectory. It agrees with the geometric radius on the dormant slice and need not do so later. The physical energy including scalar gradients is $e+w/2$. Put
$$
 G=\nabla_a(D^a\phi),\qquad
 B=\frac{G^{(4)}_{UU}}3-\Theta^2-a^{-2}
 +\frac{\sigma_{ij}\sigma^{ij}-\omega_{ij}\omega^{ij}-\nabla_a\mathfrak a^a}{3}
 -(1+V+2u^2-R)w+w^2 .
$$
$G^{(4)}$ is the wall Einstein tensor, $\sigma,\omega$ are the shear and vorticity tensors and $\mathfrak a$ is the material acceleration. These are quantities from the full solution. For instance, at an isotropic pole on the post-shoulder branch, the gradient, shear and vorticity vanish. The acceleration divergence there is $(3FG-D^2R)/(4R)$ with $F$ the signed oscillator force. This follows by differentiating the projected Euler equation. A point with vanishing gradients can still have substantial second derivatives.

Require the following, in model units.

1. $|G|\le0.001$. Assume dormant evolution to the trajectory's own trigger, with $G=0$ up to it. In the first 0.00082 units after activation or until $\phi=0.136 W$, whichever comes first, require $|\int G\,dt|\le\tfrac14\int bx\,dt$ from activation on each prefix. Here $W=0.00004$, $b$ is the guarded transfer coefficient and $x$ the store. This extra onset condition prevents an opposing spatial force from overwhelming a starter that begins at zero.
2. Until first shoulder exit at $t_s$, require $\int_0^t|B|\,dt'\le0.0002$. If exit has not occurred this is needed only to 0.044. After exit require $|\int_{t_s}^t B\,dt'|\le0.0006$ on every prefix through 5.
3. Only for uniqueness and strictness, require $B\le0.002$ at events with $\Theta=0$.

The estimates below use conservative margins. The dormant assumption uses no propagation from earlier triggers before this trajectory activates. See the [causal comparison](../pulse/MARKER.md) for its scope.

## The two residuals in the worldline equations

The traced Gauss polynomial equals
$$
 {}^{(4)}\!R/6=4V+2V^2-2A^2-(1+e)u^2+(1+V+2u^2-R)w-w^2 .
$$
Indeed the energy flux square is $u^2 w$, the anisotropic stress square is $2w^2/3$ and $3p=e-4V+u^2-w/2$. Raychaudhuri's equation uses $R^{(4)}_{UU}=G^{(4)}_{UU}-{}^{(4)}\!R/2$. The [material laws](../../checkpoint_2026_12_13/bath/ACTION.md) therefore give
$$
\begin{aligned}
 \dot a&=-ha, &\dot h&=a^{-2}+2h^2-4V-2V^2+2A^2+(1+e)u^2+B,\\
 \dot u&=bx-V_\phi+3hu-g Z_N/c^4+G, &\dot e&=h(3u^2+4R)+uG .
\end{aligned}
$$
$Z_N=K*f$ in conformal time $d\eta=dt/c$ with $f=cgu$, $g=\sqrt\gamma$. The gradient work in $\dot e$ comes directly from the scalar equation. No homogeneous mass constraint was imposed. The useful auxiliary quantity $M=a^4(h^2+a^{-2}-e(2+e))$ instead obeys
$$
 \dot M=2a^4(hB-(1+e)uG),\qquad
 \dot h=-a^{-2}+2M/a^4+(1+e)(3u^2+4R)+B .
$$

## Through the shoulder

We give details of the changes to [the homogeneous proof](../../checkpoint_2026_12_13/bath/TURN.md). The initial bounds are $4.699<a<4.7$, $0.01340<h<0.01348$, $0.013<e<0.01303$, $M<9.402$, $0.16088<x<0.16144$ and $x^2/2>0.9955e$. Up to exit or 0.044 use the box
$$
 4.69<a\le4.7,\quad 0.005<h<0.017,\quad e<0.0131,\quad |u|,|x|<0.162 ,
 \qquad 0.994<c<1.0035 .
$$
For a first exit, integrate $\dot h$ using $0\le V\le0.01272$, $A\le e$ and the integral budget. The non-residual part lies above $-0.006$. The energy bound improves since $e\le0.01303+0.044(6(0.017)(0.0131)+0.001(0.162))$. The other inequalities follow from positivity and the count relation. The bounds on the potential apply through the positive transfer. During the brief onset check permitting either sign, use $|\phi|<0.162(0.00082)$ on the same extension as in the trigger proof. In particular $|\dot M|$ integrates to less than 0.018, so $-a^{-2}+2M/a^4<-0.006$.

Here are explicit margins for the transfer. The kernel integral is at most 1.001 in absolute norm. On any prefix the absolute work $\int|g u Z_N|c^{-4}dt$ and the current oscillator density are bounded by $1.03\int g^2u^2 dt$ by Cauchy–Schwarz and Young's inequality. The force has modulus at most $1.03g\sup |gu|$.

* The trigger variable grows at $0.01 c^4x^2$. It reaches $2.4\,10^{-6}$ by 0.0096, then traverses its width $2\,10^{-7}$ in at most 0.00082 while $x\ge0.1589$. Stop also at $\phi=0.136W$ or a first $x=0.1589$. With $U=\sup |u|$ from activation, time $\tau$ from that event and $J=\int(bx+G)dt$, we have $|u-J|\le[(3(0.017)+1.03)\tau+53000\tau^2]U$. We used $|V_\phi|\le106000|\phi|$ on the short starter interval as in [the original proof](../../checkpoint_2026_12_12/autonomous/TRIGGER.md). The bracket is below $1/4$. The two-sided onset condition gives $0.75\int bx\le J\le1.25\int bx$ where the integral of $bx$ is positive and increasing. Taking suprema gives $U\le(5/3)\int bx$, hence $u>0$. The area used up to this displacement gives $x>0.1589$ as below. With the gate full, $\dot u>7$, giving this displacement within another 0.00135.
* In the integrating factor formula for $\dot x=(2h-0.01)x-bu$ through 0.0141, the free growth is below 0.00006. The multiplier of the field profile including $c^{-2}$ lies between 0.993 and 1.013. The main impulse uses $0.161(0.00856)$ through $0.136W$ and 0.161 through $W$. The starter contributes at most $50\phi$ and at most 0.001 in total. These bounds keep $x>0.1589$ to the first displacement and $|x|<x_0-0.00126$ from there to $W$. Integration of $d[V+(u^2+x^2)/2]/dt$ loses at most $(1.03(0.162)+0.001)W$ by that position. Thus $u>0.016$ on this second segment and transfer ends by 0.0141. Thereafter $|x|<0.004$ during the climb.
* Sixteen monotone rectangles as in the cited proof give $\int u^2dt<0.000135$ to the crest. Thus $V+u^2/2>0.9955(0.013)-1.03(0.000135)-0.004^2/2-0.001(0.0012)>0.01277$ after transfer. This rules out a stall, bounds the extra time by 0.0231 and gives $u>0.01$ at the crest. On the shoulder $|u|<0.028$ and $\dot u>-0.5$ while moving forward. Exit follows within another 0.004, with $A_s<0.0004$.
* Put $I=0.000135+8(0.028)(0.00003)$ and $I_x=0.162^2(0.0141)+0.004^2(0.044)$. The non-store part of $R$ is below $0.00022$ by integrating leakage with factor at most $1/(1-4(0.017)(0.044))$ and adding $1.03 I$ for the oscillators. From the second $\dot h$ formula,
$$
 h_s<0.01348+0.0002+1.014[3I+2I_x+4(0.00022)(0.044)]-0.006(0.0141)<0.0149 .
$$
If $t_s<0.0141$, bound $2x^2-0.006$ by $2(0.162)^2-0.006>0$ and extend this upper integral to 0.0141.

## A comparison insensitive to rapid changes of sign

After exit set $s=t-t_s$ and
$$
 j=h+0.0006-\int_{t_s}^t B\,dt' .
$$
Then $j-0.0012\le h\le j$ and $\dot j=\dot h-B$. Work provisionally to time 5 in
$$
 4.53<a<5,\quad h<0.016,\quad 0<u<0.038,\quad A<0.00065,\quad
 0\le\phi-\phi_s<0.011 .
$$
The earlier lower bound $\dot h-B>-0.006$ holds whenever $a\le4.7$, so $h>0$ through 2.1 since $0.0134-0.0002-0.0006-0.006(2.1)=0$. Even allowing expansion, $\dot j>-0.01121$ for $a<5$. From time 2.1 one has $h\ge-0.0012-0.01121(t-2.1)$. Thus $a\le4.7\exp(0.0012(3)+0.01121(9/2))<5$.

On this box $0.95<c<1.07$, $\eta<5.5$, $|f|<0.163$, $V>0.01263$ and $0.007925<-V_\phi<0.008$. Retain the entire history and let $Z$ be the exponential filter $100e^{-100\eta}*f$. Then $|\delta|=|Z_N-Z|<0.000163$. Put $P=c^3u$, $g=\sqrt8$ and $l=P-gZ/100$. In conformal time
$$
 P'=c^4(G-V_\phi)-g(Z+\delta),\qquad Z'=100(gP/c^2-Z).
$$
The cone $0\le Z\le22P$ holds at entry since $0\le Z_s\le0.163<22P_s$. At the vertex $P'>0$, and on the upper face $Z'-22P'<0$ by $100(g/0.95^2-22)+g(22)^2<0$. This preserves forward motion. We have
$$
 0.32u<l\le c^3 u,\quad l_s<0.029,\quad
 \dot l=c^3(G-V_\phi)-g\delta/c-8u\le 0.0116-8u\le0.0116-6.5l .
$$
In particular $\phi-\phi_s\le(0.029+0.0116s)/8<0.011$. Direct differentiation yields
$$
 \frac{d(a^4 A)}{dt}=a^4 u(G-V_\phi+h u).
$$
To bound the right hand side use $a\le4.73$ while $j\ge0$ up to its first zero. Indeed $h\ge-0.0012$ then. Once $j<0$, $a$ increases, so on any prefix before a return of $j$ to zero the largest previous length is at most $\max(4.73,a(t))$. Consequently
$$
 A\le(4.73/4.53)^4[0.0004+(0.009+0.016(0.038))0.011]<0.00065 .
$$
This improves the speed bound by $u^2\le2A$.

We now prove the length floor and control $j$. Before its first zero, $c<1.011$, so $\dot l\le0.0099-8u\le0.0099-7.7l$. Use steps $d=0.01$. Start lower length $b=4.69$, upper $j$ bound $J=0.0155$ and upper $l$ bound $L=0.029$. For a cell ending at $s_i$, take
$$
\begin{aligned}
 b_1&=b(1-dJ),\\
 V_1&=0.0127196-0.008(0.029+0.0099s_i)/8,\\
 D_1&=4V_1+2V_1^2-b_1^{-2}-2\max(J,0.0012)^2
       -2(0.00065)^2-1.014\min(0.038,L/0.32)^2 .
\end{aligned}
$$
The bounds hold also on partial cells as long as $j\le J$. In fact $\dot j\le-D_1< -0.0023$ in each cell, closing that assumption by continuity. Replace $b,J,L$ by $b_1,J-dD_1,(L+0.0099d)/(1+7.7d)$. The last expression bounds exponential relaxation from above since $L\ge0.0099/7.7$. The [rational checker](check_pole.py) gives $b_1>4.537$ and a negative upper bound after 487 steps. Thus $j$ reaches zero by $t=4.914$ and $h<0.016$ throughout this phase.

After that first zero, $h\le0$ until any return of $j$, preserving the length floor. For $t\ge2.1$, $s>2.05$ and $l\le 0.029\exp(-6.5s)+0.0116/6.5$ gives $u<0.006$. Whenever $-0.00015\le j\le0$, $|h|\le0.00135$, so
$$
 -\dot j\ge 4(0.01263)+2(0.01263)^2-4.53^{-2}-2(0.00135)^2
             -2(0.00065)^2-1.014(0.006)^2>0.002 .
$$
No return is possible. This closes the provisional bounds by first exit. Within 0.075 more time units $j$ falls below $-0.00015$ and cannot cross back. Hence $\Theta(5)>0.00015$.

At any zero of $h$, the same last inequality applies directly with $h=0$, giving $\dot\Theta+B>0.002$. The additional pointwise condition forces every zero to cross strictly upward in $\Theta$, so there is only one. Without that condition the integral result retains both endpoint signs. This comparison requires neither exact oscillator phase matching nor independently chosen gravitational data at the turn. The unresolved problem is whether a given input and its returning waves meet the two history budgets.
