# Why a slower response can turn the scalar back

When the field passes $W=0.00004$, the requested coupling $b$ vanishes. The actual coupling $B$ can remain large and keep depleting the signed store amplitude $x$. If $x$ becomes negative, further depletion increases its energy $x^2/2$. The force $Bx$ then opposes the climb. This is one way for a model with an exact energy balance to fail to reach the crest.

The [Radau calculation](radau.py) applies $\tau\dot B=b-B$ to the **entire physical coupling** in the [guarded volume model](../../checkpoint_2026_12_12/autonomous/MODEL.md), with no extra tracker energy. It uses the [archived launch data](../../checkpoint_2026_12_12/autonomous/AUTONOMOUS.json) at cap 220 and zero bath exchange. All times are measured from cutoff. On the center launch the first four rows reach the crest and then a radius minimum. In the last two the scalar reverses below the crest.

| $\tau$ | $x$ at $W$ | $x$ at crest or stall | Extra comoving depletion $\mathcal L$ | First crest or stall |
|---:|---:|---:|---:|---|
| $10^{-7}$ | −0.000795 | −0.000795 | 0.000073 | Crest at 0.019411 |
| $10^{-6}$ | −0.001454 | −0.001455 | 0.000733 | Crest at 0.019423 |
| $3\times10^{-6}$ | −0.002895 | −0.002914 | 0.002191 | Crest at 0.019470 |
| $10^{-5}$ | −0.007358 | −0.007909 | 0.007182 | Crest at 0.019877 |
| $10^{-4}$ | +0.005963 | −0.056495 | 0.055742 | Stall at 0.015354 |
| $10^{-3}$ | +0.102201 | −0.151358 | 0.150572 | Stall at 0.006901 |

The offset, orthogonal and cubic launches have the same event ordering at those six response times. This gives 16 first radius minima and eight first-climb failures. It leaves the subsequent fate of the eight stalled shells open. The six response times alone do not establish monotonicity or a unique transition.

## An exact identity for the excess transfer

Let $c=a/4.7$, $X=c^2x$, $U=c^3u$, $z=c^4D$, $h=c^4\rho$ and $E=c^4 e$. During the first climb define

$$
\mathcal L(t)=\int_0^t (B-b)c^2u\,ds
=-\tau Bc^2u+\tau\int_0^t Bc^2[Bx-V'-(\gamma+H)u]\,ds .
$$

This follows by integrating $B-b=-\tau\dot B$ by parts with $B(0)=0$. The two formulas measure the difference between the applied and requested transfers **along the same filtered trajectory**. They do not subtract trajectories at different $\tau$. After the field passes $W$ and before it stalls, the integral of the main commanded profile in field position is exactly 0.161. The starter adds $S$ between zero and $50W/2=0.001$, since its gate lies in $[0,1]$. Hence

$$
X(t)=X(0)-0.01\int_0^t X(s)\,ds-0.161-S-\mathcal L(t).
$$

A positive $\mathcal L$ drives the signed amplitude lower. In the $10^{-4}$ example, looking only at the small positive remainder at $W$ would miss its subsequent sign reversal and the substantial energy that returns to the store.

## A sufficient condition for stalling

Suppose an increasing first climb reaches $\phi=0.00018$ by $t=0.01$ with $x\le-0.036$. Then **it must stall before $t=0.044$** under this filtered law.

The [short-time bounds](../../checkpoint_2026_12_12/autonomous/TRIGGER.md) give $0.005<-H<0.017$, $|u|<0.162$ and $e<0.013089$ through $t=0.044$. Their argument uses the nonnegative excitation terms and total work equation, which are unchanged because $B$ enters the two exchange terms with opposite signs. Also $B\ge0$ by the linear response equation with $b\ge0$. While $u\ge0$, the equation $\dot x=(-2H-0.01)x-Bu$ now keeps $x\le-0.036$.

Reaching $\phi=0.0011$ would require at least $V(0.0011)+0.036^2/2>0.013117$, above the available energy. On the intervening interval $V'=63.6r(1-r)$ with $r=\phi/0.0012$. This concave function exceeds 4.858 at both endpoints. Thus $\dot u=Bx-V'-(1+3H)u<-4.858$ and $0.01+0.162/4.858<0.044$. The downward crossing occurs inside the time interval used for the bounds.

The program checks the inequalities with exact rational arithmetic. The evidence that eight trajectories reach this sufficient condition is numerical. Failure to satisfy the condition does not imply a bounce.

The same sufficient condition also holds for the [normalized tracker with positive mismatch energy](THERMO.md) when $\sigma=1$, $\kappa\ge0$ and the evolution stays on $J>0$ up to the probe. Under the same launch assumptions, $p_Q=Q/3$ gives the short-time bounds with $R+Q$ replacing $R$. The normalized response remains nonnegative because the target and initial value are nonnegative. Above $W$ the profile and its derivatives vanish, so $J=1$ and the extra scalar force vanishes. The sign and energy estimates therefore persist. The table here uses only $\sigma=0$ and $\kappa=0$.

## Predicting the reversal at the end of the commanded transfer

For the physical filter with no tracker energy, a stronger test uses only the state at the first increasing passage through $W$. Assume increasing motion since onset, $u_e>0$, exit time $t_e\le0.005$ and one row of the following table. All eight sampled slow responses meet these hypotheses numerically. **Each row suffices for a first stall before 0.044**, even though the store is still positive at exit.

| $\tau$ | $x_e$ | $B_e$ | Lower bound on $u_e$ | Rotation angle in the next 0.0008 units if still rising |
|---:|---:|---:|---:|---:|
| $10^{-4}$ | $[0,0.007]$ | $[3900,4000]$ | 0.16 | $[0.38,0.40]$ |
| $10^{-3}$ | $[0,0.103]$ | $[2290,2310]$ | 0.12 | $[1.25,1.28]$ |

The lower velocity bounds use the [capture and climb estimates](../../checkpoint_2026_12_12/autonomous/TRIGGER.md). The exchange cancels in the derivative of $V+(u^2+x^2)/2$. The compression term is nonnegative, $\gamma=1$ and $\int_0^{t_e}u^2dt\le0.162W$. Thus
$$
\tfrac12(u_e^2+x_e^2)>0.9955(0.013)-0.162 W-0.01(0.162)^2(0.005)-V(W).
$$

Set $s=0.0008$. If the first reversal has not yet occurred, $W\le\phi\le W+0.162s$ during this interval and the command stays zero. The remaining applied response rotates the pair $(x,u)$ by the angle
$$
A=\int_{t_e}^{t_e+s} B(t)\,dt=B_e\tau(1-e^{-s/\tau})
$$
in the absence of other forces. The other terms in the pair equation form a vector
$$
((-2H-0.01)x,\ -V'-(1+3H)u)
$$
of norm below 9, by the short-time box and the cubic slope on this field range. The rotation preserves the Euclidean norm. Variation of constants therefore yields
$$
x(t_e+s)\le x_e\cos A-u_e\sin A+9s<-0.036.
$$
For the first row use $\cos A\le1$ and $\sin A>0.37$. For the second use $\cos A<0.33$ and $\sin A>0.92$. The [checker](radau.py) uses rational Taylor bounds for the exponential and trigonometric factors.

The same sign and energy argument as above now confines the rising field below 0.0011. Throughout $[W,0.0011]$ the slope exceeds 2.04. If $u$ stays above 0.07 for another 0.002 units the trajectory reaches 0.00018 by time 0.01 with $x\le-0.036$, giving the preceding stall test. Otherwise the remaining time to a stall is at most $0.07/2.04$. In either case the bound closes before time 0.044.

## Reproduction

Run `python radau.py` in this directory with the repository dependencies to compare both resolutions with [the stored rows](RADAU.json). Before the trigger, $X=X(0)e^{-0.01t}$ and $z-z(0)=[X(0)^2-X^2]/2$, so we locate onset analytically and integrate the geometry to that time. The numerical solver then evolves $\log c,H,\phi/W,U,X,z,h,B$ and the integrated work equation $\dot E=Hc^4(4V-u^2)$. The command reads $z$ directly. A separate sum of the energy components tests $E$ and the junction constraint. Two quadratures check the identity for $\mathcal L$.

A stall is the first observed downward zero of $U$ after crossing the reserved interval. The code checks for negative velocities on accepted samples before that interval ends. A successful climb continues through the shoulder to the first upward zero of $H$. The exact same filter continues beyond $W$. The nominal relative tolerances are $3\times10^{-9}$ and $10^{-10}$ with componentwise absolute tolerances and a twofold refinement of the step caps. Neither integration encloses the trajectory in a rigorous interval.

In the archived run, the two resolutions agreed within $4.3\times10^{-12}$ in crest or stall time and $2.1\times10^{-8}$ in radius-minimum time. On the finer mesh the largest sampled absolute residuals were below $2.5\times10^{-13}$ in comoving energy, $5.0\times10^{-13}$ in the junction constraint and $1.1\times10^{-12}$ in the lag identity. At the diagnostic field position all eight eventual stalls had $x<-0.056$ by $t<0.00521$. All 16 successful climbs had $x>-0.0081$ there.
