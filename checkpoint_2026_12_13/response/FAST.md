# A bounce with finite response time and positive heat production

Take the [guarded volume launch](../../checkpoint_2026_12_12/autonomous/MODEL.md) with $F\ge220$, no bath exchange and the nominal parameters. Use the [normalized filter](THERMO.md) with $\sigma=1$, response time $0<\tau\le10^{-6}$ and $0\le\kappa\le5\times10^{-14}$. Start with $B=0$ and an unexcited scalar at rest. For every mixing angle of the given two modes with zero initial mode velocities, the shell has a first minimum by **4.604** time units from cutoff, with $a_b>4.54965$ and $\dot H_b>0.00242$.

The proof is for dimensionless model quantities. Only the release coefficient has a finite response time here. The incident power response is still instantaneous. The model assumes a conserved material reference, a specified scalar potential, staged damping and no exterior flux after cutoff. The argument stops at the first radius minimum.

## The cost of following a moving target

Write $y=B/M$, $M=(4.7/a)^2$, $d=D/M^2$, $R=x^2/2+D+\rho$. The requested coefficient is $b=Mh$, with
$$
W=4\times10^{-5},\quad q=[\phi/W]_0^1,\quad v=[(q-0.04)/0.96]_0^1,\quad
s(z)=z^2(3-2z),\quad \chi=s([(d-2.4\times10^{-6})/(2\times10^{-7})]_0^1),
$$
$$
h=\frac{0.161}{0.96W}\,30v^2(1-v)^2+50\chi(1-s(q)),\qquad
\tau\dot y=h-y.
$$
Brackets clip to the stated interval. Set $Q=\kappa M^2(y-h)^2/2$, $J=1-\kappa(y-h)h_d$. In this choice $Q$ has radiation pressure. Before activation the exact resting branch has $y=h=0$, $J=1$. The [capture](../../checkpoint_2026_12_12/autonomous/WRITE.md) and [pre-activation bounds](../../checkpoint_2026_12_12/autonomous/TRIGGER.md) therefore apply. In particular $x_0^2/2>0.9955e_0$ at cutoff, $0.16088<x_0<0.16144$, and the trigger is still closed. Use cutoff as $t=0$ below.

Because the full energy obeys $\dot e=-H[3u^2+4(R+Q)]$, the same first-exit argument on $0\le t\le0.044$ gives
$$
4.69<a\le4.7,\quad 0.005<-H<0.017,\quad e<E=0.013089,\quad
|x|,|u|<0.162,\quad 1\le M<1.0043 .
$$
The [local bounds](THERMO.md) give $J>0.85$ and $0\le y,h<7912$. Since $|h_\phi|<8.3\times10^8$, $0\le h_d\le3.75\times10^8$, and $\dot d=0.01 x^2/(M^2J)$, we have $|\dot h|<1.35\times10^8$. Convolution from the resting state yields
$$
|y-h|\le\tau\sup|\dot h|\le135,\qquad |1-J|<0.003,\qquad
|\kappa M^2(y-h)h_\phi|<0.006 .
$$

As long as the field has increased continuously from activation, the positive and negative variations of $h$ are **each** bounded by 7912. The main profile has one peak. In the starter the increasing gate and decreasing field factor contribute at most 50 in each direction. For either sign, $(y-h)_\pm$ is bounded by convolution of $(\dot h)_\mp$ with the nonnegative kernel $\exp(-t/\tau)$ of integral $\tau$. Thus
$$
\int (y-h)_\pm\,dt\le7912\tau,\qquad
Q(t)+\int_0^t\frac{\kappa M^2(y-h)^2}{\tau}\,ds < 1.2\times10^{-7}.
$$
For the second inequality use the supremum 135 for one factor of the square in the integral. It accounts for both the energy still in the controller and the heat already produced. The two one-sided bounds limit the error in $\int yu\,dt$ relative to $\int h\,d\phi$ to **0.001282**, even with the same weight between zero and one on both integrands.

## Starting from rest

Before threshold $x$ does not decrease, so $\dot d\ge0.01(0.16088)^2/1.0043^2$ suffices to reach threshold within 0.0094. From then on write $s_0$ for elapsed time since threshold. The exact store equation gives
$$
x(t)=e^{C(t)}x_0-M(t)\int_0^t e^{-0.01(t-s)}y(s)u(s)\,ds,\qquad C(t)=\int_0^t(-2H-0.01)\,ds .
$$
Throughout the short interval $1\le M(t)e^{-0.01(t-s)}\le1.0043$ for $0\le s\le t$. Put $q_1=0.16$, corresponding to $v=1/8$, and $a_1=0.161v^3(10-15v+6v^2)$ there. On an increasing path up to $q_1$,
$$
x>0.16088-1.0043(a_1+50Wq_1+0.001282)>0.156,\qquad \dot d>0.00024 .
$$

To justify the increasing path, first work until $s_0=0.0006$, $q=0.04$ or $x=0.156$, whichever occurs first. Before the main profile starts, $-75/W\le h_\phi\le0$, so the applied force
$F_*=Bx+\kappa M^2(y-h)h_\phi\ge B(x-\kappa M75/W)$ is positive after onset. The bound on $\dot d$ uses only $x\ge0.156$ here. With $I=\int F_*dt$ from onset and $U=\sup|u|$ since onset, the cubic potential gives
$$
|u-I|\le(s_0+53000s_0^2)U .
$$
Indeed $|\phi|\le0.162s_0<0.0012$, $|V'|\le106000|\phi|$ and $|3H+1|<1$. Since the factor is below $1/2$ and $I$ increases, taking the supremum first implies $u>0$. This excludes the lower $x$ boundary by the preceding estimate. Now $\dot u\le 50 M(0.162)+0.006<8.2$, so the guard cannot be traversed by $s_0=0.0006$.

From that time up to $q_1$, the latest $10^{-5}$ of the history has $\chi\ge s(0.00059\cdot0.00024/(2\times10^{-7}))$. Its weight in the filter is at least $1-e^{-10}$. Hence $y>36$ and
$$
\dot u>36(0.156)-53000Wq_1-0.162-0.006>4.8.
$$
A first loss of positive velocity is impossible. The same store bound still holds and another 0.0017 suffices to reach $q_1$.

## Crossing the transfer interval

Continue provisionally with $u>0$ until $q=1$ or $t=0.0165$. The free growth of $x_0$ is below 0.000091. Using the integral above and the one-sided variation estimates,
$$
-0.004<0.16088-1.0043(0.161+50W/2+0.001282)
\le x\le x_0+0.000091-a_1+0.001282<x_0-0.0012 .
$$
These estimates compare the **unweighted** integrals of $y u$ and $h u$, using the bounds on $M(t)e^{-0.01(t-s)}$ and positivity of $yu$. From $q=1$ onward the full main area replaces $a_1$. Even allowing free growth through 0.044, this gives $|x|<0.004$ while the climb continues, including the tail of the response.

Let $E_c=e-D-\rho$. Then
$$
\dot E_c=-H(3u^2+2x^2+4Q)-\gamma u^2-0.01 x^2/J-\kappa M^2(y-h)^2/\tau .
$$
Up to $q=1$ the scalar dissipation is at most $0.162W$. Subtracting $Q,V$ and $x^2/2$ gives throughout $q_1\le q\le1$
$$
u^2/2>0.16088(0.0012)-0.0012^2/2-0.162W
-\frac{0.01(0.162)^2(0.0165)}{0.997}-1.2\times10^{-7}
-3V_b(W/w)^2>0.016^2/2 ,
$$
where $V_b=0.01272$, $w=0.0012$. The elapsed time to $W$ from cutoff is at most $0.0094+0.0006+0.0017+0.84W/0.016<0.0165$. This closes the provisional estimates.

## From the crest to the first minimum

Put $I_x=0.162^2(0.0165)+0.004^2(0.044)$. The same [upper rectangles](../../checkpoint_2026_12_12/autonomous/check_trigger.py) as in the instantaneous case bound the dissipation through the crest by $0.000135$. After $W$ and up to the crest,
$$
V+u^2/2>0.9955(0.013)-0.000135-0.01 I_x/0.997-1.2\times10^{-7}-0.004^2/2>0.01277.
$$
Thus the remaining time to the crest is below 0.0231 and the crest velocity exceeds 0.01. From $W$ to the crest the filter has decayed for at least $(w-W)/0.162>100\tau$, so $B<10^{-25}$ there. With $h=h_\phi=0$ beyond $W$, the residual $Bx$ is below $10^{-24}$ in magnitude through the first turn, using $a>4.53$ and $e<0.016$ provisionally after the shoulder. On the shoulder $\dot u\ge-8u-10^{-24}$, so another 0.004 suffices, still within 0.044.

At the far shoulder the same potential bounds give $e-V<0.00037$, $0<u<0.028$. With $I=0.000135+8(0.028)(0.00003)$,
$$
D+\rho+Q\le\frac{0.0045(0.01303)+I+0.01 I_x/0.997+1.2\times10^{-7}}
{1-4(0.017)(0.044)}<0.00022.
$$
Integrating $\dot H$ yields $-H<0.01348+(1+E)[3I+2I_x+4(0.00022)(0.044)]<0.0149$.

Apply the [first row of the cell comparison](../../checkpoint_2026_12_12/autonomous/RETURN.md). The energy estimate for $e-V$ is unchanged because exchange cancels in the total. For $3.17<\phi_*-\phi\le\sqrt{2V_b/m^2}$ the quadratic force plus $Bx$ lies strictly between zero and 0.008, preserving the velocity and displacement comparisons. This closes the provisional bounds through the first turn. [Rational checks](check_fast.py) verify the inequalities, including the 228 cells. No claim about the exponentially late maximum of the earlier model is required here.
