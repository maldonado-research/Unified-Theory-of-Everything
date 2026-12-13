# A finite reversible reservoir suffices through the first turn

**Conditional result.** Take any angle of the [two-mode pulse](../../checkpoint_2026_12_12/coherent/ANGLES.md) with zero initial mode velocities. Use the [smooth writer](../../checkpoint_2026_12_12/autonomous/WRITE.md) with cap $F_{\rm cap}\ge220$ and the instantaneous guarded volume rule. Replace scalar friction and its heating by the [internal oscillators](ACTION.md), initially at rest at equilibrium. For the frequencies and weights below **every such launch reaches a first minimum of the radius** within 4.824 proper time units after cutoff, with $a>4.542$ and $\dot H>0.00226$. The scalar has passed the barrier before this turn.

Only the scalar damping sector is made reversible. The writer, storage leakage, potential, current and junction law remain inputs. There is no sensor delay, bath exchange or subsequent exterior flux. The result leaves late echoes, long expansion, quantum noise and spatial stability open.

## Equations and kernel condition

Use the [material law and potential](../../checkpoint_2026_12_12/autonomous/MODEL.md) with density threshold $2.4\times10^{-6}$, rise width $2\times10^{-7}$, starter 50, gap fraction 0.04 and store loss 0.01. Write $c=a/4.7$, $u=\dot\phi$, $d\eta=dt/c$, $g=\sqrt\gamma$ and $f=gcu$ (the oscillator drive here). Reset time coordinates to zero at cutoff. With $Z_N=K*f$ the causal convolution in $\eta$, take
$$
R=x^2/2+D+\rho+E_b/c^4,\quad e=V+u^2/2+R,\quad
E_b'=fZ_N,\quad E_b(0)=0 .
$$
Primes denote conformal derivatives. After cutoff $\mu$ is constant and
$$
\begin{aligned}
\dot u&=bx-V_\phi-3Hu-gZ_N/c^4,\qquad \dot x=-bu-(2H+0.01)x,\\
\dot D&=0.01x^2-4HD,\qquad \dot\rho=-4H\rho,\qquad \dot e=-H(3u^2+4R),\\
\dot a&=Ha,\qquad \dot H=a^{-2}-2\mu a^{-4}-(1+e)(3u^2+4R).
\end{aligned}
$$
These equations preserve $H^2+a^{-2}=\mu/a^4+e(2+e)$. The proof applies whenever this evolution has local existence and continuation for bounded states away from $a=0$, $E_b\ge0$ on every prefix, and
$$
\int_0^{5.5}|K(s)-100e^{-100s}|\,ds < 0.001 . \tag{1}
$$
These hypotheses hold for the finite construction below. Its energy bounds every mode and the equations are locally Lipschitz. The exact exponential also qualifies via [ACTION.md](ACTION.md).

### Finite construction

Choose $T=6$, $\Lambda=100$, $N\ge16384$ and take $n=0,\ldots,N-1$ with
$$
\Omega_n=(n+1/2)\frac{2\pi}T,\qquad
\lambda_n^2=\frac{4\Lambda^2}{T(\Omega_n^2+\Lambda^2)},\qquad
K(s)=\sum_n\lambda_n^2\cos(\Omega_n s).
$$
The infinite sum equals $\sum_{m\in\mathbb Z}(-1)^m\Lambda e^{-\Lambda|s-mT|}$. This is antiperiodic under translation by $T$. Integrating its complex Fourier coefficients unfolds the transform $2\Lambda^2/(\Omega^2+\Lambda^2)$ divided by $T$ at odd harmonics of $\pi/T$. Pairing opposite frequencies gives the stated weights. Absolute convergence gives equality pointwise. Noncentral images cost at most $5.5\cdot4\Lambda\,2^{-50}$ in the integral by geometric summation.

For omitted modes $\lambda_n^2<C/n^2$ with $C=T\Lambda^2/\pi^2$. The tail is bounded by $C/(N-1/2)<0.372$ by midpoint convexity of $1/x^2$. Consecutive complex phases have partial sums bounded by $1/|\sin(\pi s/6)|$. Summation by parts with decreasing coefficients gives a second bound $2.27\times10^{-5}/|\sin(\pi s/6)|$. Use the first bound to 0.0001, then the second with $\sin(\pi s/6)\ge\min(s,6-s)/3$. Splitting at 3, the two logarithms sum to $\log(30000\cdot6)<13$. Truncation costs less than $0.372(0.0001)+3(2.27\times10^{-5})13$. Adding the images proves (1). The mode count is sufficient. Its optimality is unknown.

## Getting through the barrier with signed memory forces

The [trigger proof](../../checkpoint_2026_12_12/autonomous/TRIGGER.md) applies unchanged until activation. While the field is at rest, the drive and free reservoir forcing vanish. At cutoff,
$$
4.699<a<4.7,\quad 9.391<\mu<9.402,\quad
0.0134<h=-H<0.01348,\quad 0.013<e_0<0.01303,\quad
x_0^2/2>0.9955 e_0,\quad x_0>0.16088 .
$$
On the first 0.044 units the same first-exit estimates give $4.69<a\le4.7$, $0.005<h<0.017$, $e<E=0.013089$, $|x|,|u|<0.162$ and $M=c^{-2}<1.0043$. They use only the total energy equation, nonnegative constituents and the geometry.

Equation (1) gives $\|Z_N\|_\infty\le1.001\|f\|_\infty$ on every prefix. On the same prefix, by Cauchy–Schwarz and Young's convolution inequality with zero extension,
$$
\int |f Z_N|\,d\eta\le1.001\int f^2\,d\eta\le1.001\int\gamma u^2\,dt .
$$
Both the reservoir density and the integral of the absolute scalar work rate $|gu Z_N|/c^4$ are bounded by $1.011\int\gamma u^2dt$ in the short box. Instantaneous work need not be positive.

* **Starter.** The [same store and density estimates](../../checkpoint_2026_12_12/autonomous/TRIGGER.md) give onset by 0.0108. Write $W=0.00004$, $q_1=0.136$. Until $\phi=Wq_1$ on an increasing path, $x>0.1589$, and the gate becomes full within 0.00125 of onset unless that position comes first. To check the sign at onset, stop also at a first $x=0.1589$. Since $g=1$, the old estimate of $|u-\int bx\,dt|$ over elapsed time $\tau$ now has factor $(3(0.017)+1.011)\tau+53000\tau^2<1/2$ multiplying $\sup |u|$. The positive nondecreasing integral forces $u>0$ by taking the supremum first. With the gate full, $\dot u\ge50(0.949)(0.1589)-53000Wq_1-1.011(0.162)>2.56$ on this positive interval. This precludes a stall and takes at most 0.0021 more.
* **Transfer.** For $Wq_1\le\phi\le W$, the store area gives $|x|<x_0-0.00127$ up to time 0.0165 on the increasing path. The derivative of $V+(u^2+x^2)/2$ is $3hu^2+(2h-0.01)x^2-gu Z_N/c^4$. Since $2h>0.01$, loss is bounded by $1.011(0.162)W$. Using $V\le3V_b(W/w)^2$, $w=0.0012$, $V_b=0.01272$, gives $u>0.016$. This closes the time estimate with at most $0.9W/0.016$ extra. The full profile leaves $|x|<0.004$ through the climb.
* **Climb.** Up to the crest $\int u^2dt\le\int_0^w\sqrt{2(E-V)}\,d\phi<0.000135$. Hence after transfer $V+u^2/2>0.9955(0.013)-1.011(0.000135)-0.004^2/2>0.01277$. No first stall is possible. The remaining time is at most $\int_0^w[2(0.01277-V)]^{-1/2}d\phi<0.0231$. Both integrals use 16 upper rectangles.
* **Shoulder.** At the crest $u>0.01$. On the shoulder $e-V<0.00037$ from the potential drop of at most $0.008(0.00003)$, so $|u|<0.028$ and the drive stays below 0.162 even with $g\le\sqrt8$. Thus $\dot u\ge-0.47$ while moving forward since $V_\phi\le0$. The width 0.00003 is cleared within 0.004. At exit $t_s<0.044$ and $P=c^3u>0.008$.

Set $I=0.000135+8(0.028)(0.00003)$ and $I_x=0.162^2(0.0165)+0.004^2(0.044)$. Throughout this interval
$$
D+\rho+E_b/c^4\le\frac{0.0045(0.01303)+0.01I_x}{1-4(0.017)(0.044)}+1.011 I<0.00022 .
$$
Integration gives $h_s<0.01348+(1+E)(3I+2I_x+4(0.00022)(0.044))<0.0149$.

## After the shoulder

Measure $t$ now from shoulder exit, **retaining the entire force history from cutoff**. Before the first $H=0$ work provisionally to 4.8 with $a>4.54$, $h\le0.0149$, $e<0.016$, $0<u<0.035$ and $q=\phi_*-\phi>3.17$ on the quadratic branch. Here $c>0.95$, $g=\sqrt8$, $F=-V_\phi=0.0025q\in(0.007925,0.008)$. Total conformal time stays below $4.844/0.95<5.5$. Form $Z=K_{100}*f$ with $K_{100}=100e^{-100s}$ on the **actual** trajectory. Then $\delta=Z_N-Z$ satisfies $|\delta|\le0.000162$ by (1) since the drive has always had modulus at most 0.162.

In conformal time
$$
P'=c^4F-g(Z+\delta),\qquad Z'=100(gP/c^2-Z).
$$
The cone $0\le Z\le22P$ holds at entry since $0\le Z_s\le0.162$. The lower face points inward. On $Z=22P$,
$$
Z'-22P'\le P[100(g/0.95^2-22)+g\,22^2]-22(c^4F-g\delta)<0 .
$$
At the vertex $P'>0$. This preserves forward motion. For $L=P-gZ/100$ one has $0.32u<L\le u$ and in proper time
$$
\dot L=c^3F-g\delta/c-8u\le0.0086-8u .
$$
Displacement is bounded by $D_*(t)=(0.028+0.0086t)/8<0.009$, keeping $q>3.17$ by the location of the potential minimum. With $A=e-V$,
$$
\dot A=h(4A+u^2)+Fu\le 4hA+(0.008+0.016(0.035))u .
$$

At each cell start let $b,l,L_m$ bound $a$ below, $h,L$ above and let $C$ bound the previous integral of $hA$. Initialize with $(4.69,0.0149,0.028,0)$. At step $\Delta=0.02$ with end time $t_i$, use
$$
\begin{aligned}
b_1&=b-4.7l\Delta,\qquad U=\min(0.035,L_m/0.32),\\
A_1&=\frac{0.00037+(0.008+0.016(0.035))D_*(t_i)+4C}{1-4l\Delta},\\
M_1&=b_1^{-2}-2(9.402)b_1^{-4}-1.016(4A_1+U^2).
\end{aligned}
$$
These estimates apply on every partial cell while $\dot H\ge0$ so $h\le l$. The initial sign follows directly from the first cell bounds at its left end. The geometric term is increasing in $a$ here since $a^2<4\mu$. Hence $\dot H\ge M_1>0$, closing this sign assumption. Advance $C$ by $\Delta l A_1$, replace $l$ by $l-\Delta M_1$, $b$ by $b_1$ and $L_m$ by $(L_m+0.0086\Delta)/(1+8\Delta)$. The last step bounds exponential relaxation from above because $L_m\ge0.0086/8$ and $u\ge L$.

The [rational check](check_turn.py) rounds outward at $10^{-12}$ and obtains $A_1<0.00051$, $V_b+A_1<0.016$, $\sqrt{2A_1}<0.035$, $b_1>4.542$, $M_1>0.00226$ in all required cells. All provisional bounds improve. The upper bound on $h$ becomes negative after 239 cells, contradicting continued contraction. Adding the initial 0.044 gives the claimed time. This bounds feedback along unknown solutions. The separate [spectral experiment](SPECTRUM.md) holds one history fixed.
