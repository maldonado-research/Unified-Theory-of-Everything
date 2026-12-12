# How long does expansion last after the first turn?

**Under the unchanged [staged release](TURN.md), every certified first turn is followed by at least 18,000 wall time units of accelerated expansion, with more than 348 e-folds of radius growth.** The interval starts at the turn. The estimate depends strongly on continuing the quadratic potential and the damping coefficient 8, with all heat retained as radiation and no new flux. Time is dimensionless. The count is a bound on $\log(a/a_b)$ within the homogeneous model. It does not test primordial perturbations or identify this phase with an observed epoch.

## Distance to the minimum

Let $s=t-t_b$ measure wall time from the first turn, with $a_b=a(t_b)>4.56$. Set
$$
D=\phi_*-\phi,\qquad V=m^2 D^2/2,\qquad m^2=0.0025,\qquad
u=\dot\phi,\qquad A=e-V.
$$
At the end of the shoulder, $D=\sqrt{2V_b/m^2}-d/2$ with $V_b=0.01272$ and $d=0.00003$. The [turn proof](TURN.md) gives $A<0.00037$ there. From there until the turn, $0<u<0.028$, $h=-H<0.0141$, and $\dot u\le0.008-7.95u$. The interval has length at most 4.449, so its field displacement is at most
$$
I=\frac{0.028+0.008(4.449)}{7.95}<0.008 .
$$
In particular $D_b>3.17$. Taking the supremum of $A$ on this same interval in $\dot A\le h(4A+u^2)+0.008u$ gives
$$
A_b\le \sup A\le\frac{0.00037+(0.0141\cdot0.028+0.008)I}{1-4(0.0141)(4.449)}<0.00059.
$$

For as long as $H\ge0$, density is nonincreasing by $\dot e=-H(4A+u^2)$. Hence $e<0.016$ and $H<0.24$ by the constraint. While $D>0$ the ratio $r=u/D$ obeys
$$
\dot r=m^2-(8+3H)r+r^2 .
$$
The interval $0<r<0.01$ contains $r_b$ and is invariant because the vector field points inward at both ends. Thus $D=D_b\exp(-\int_0^s r\,dv)$ stays positive at finite times, keeping the solution on the specified part of the potential. The variables remain bounded on each finite expanding interval, so only loss of expansion could invalidate continuation.

## Leaving the small-radius region

Throughout expansion,
$$
0<u\le0.001+0.028e^{-8s},\qquad
A\le A_b+0.008\int_0^s u\,dv <0.000618+0.000008s.
$$
Indeed $m^2D<0.008$ and $\dot u=m^2D-(8+3H)u$. Also $u<0.028$ by comparison at that boundary, and $u<0.0011$ once $s\ge1$.

For $4.56\le a\le10$ and $\mu<9.45$, the geometric term $a^{-2}-2\mu a^{-4}$ exceeds 0.00437 by checking the endpoints of a concave quadratic in $a^{-2}$. Subtracting $(1+e)(4A+u^2)$ and applying the bounds above gives
$$
\dot H>
\begin{cases}
0.001,&0\le s\le1,\\
0.00185-0.000033s,&1\le s\le36 .
\end{cases}
$$
Both bounds are positive. The expansion from the first turn therefore cannot stop in this region during that interval. If the radius stayed below 10 through $s=36$, integration from $s=1$ would give
$$
\log(a(36)/a_b)>
\frac{(0.00185-0.000033)35^2}{2}-\frac{0.000033\cdot35^3}{6}=0.8771 ,
$$
contradicting $4.56\exp(0.8771)>10$. In this note the arguments of $a$ are elapsed times $s$.

## A lower bound on the expansion rate

Since $r<0.01$, the ratio equation gives $\dot r\le m^2-7.99r$. Thus
$$
r\le m^2/7.99+0.01e^{-7.99s},\qquad
r<\delta=0.000314\quad(s\ge2).
$$
Integration from the turn gives
$$
\sqrt{V(s)}\ge\sqrt{m^2/2}\,D_b\exp(-0.01/7.99-\delta s)
>0.111\exp(-\delta s).
$$
At the first arrival at $a=10$ this exceeds 0.1, so $a\sqrt V>1$. Up to $s=18000$ the bound exceeds 0.00037 and is strictly above $r$ (use $r<0.01$ for $s<2$). Whenever $a\sqrt V\ge1$, the constraint gives
$$
H^2=e(2+e)+\mu a^{-4}-a^{-2}\ge2V-a^{-2}\ge V.
$$
The positive branch must persist and $d\log(a\sqrt V)/ds=H-r>0$. This closes the continuation through the entire stated interval.

Finally, integrating from $s=36$ alone gives
$$
\log\frac{a(18000)}{a_b}>
\frac{0.111}{\delta}\left[\exp(-36\delta)-\exp(-18000\delta)\right]>348 .
$$

## Acceleration throughout this interval

Up to $a=10$ we already have $\dot H>0$. The arrival takes longer than two units because $a_b\le4.7$ and $H<0.24$ give $a(2)\le4.7\exp(0.48)<10$. From arrival onward write $Q=A/V$. At arrival $Q<(0.000618+0.000008\cdot36)/0.01<0.091$. Since $\dot V=-2rV$,
$$
\dot Q=-(4H-2r)Q-Hu^2/V+2r .
$$
At $Q=0.75$ the right side is negative using $H>0.00037$ and $r<0.000314$. Thus $Q<0.75$ through $s=18000$. Also $\mu a^{-4}/V\le\mu a^{-2}<0.0945$ and $u^2/V=2r^2/m^2<0.00008$. Combining the constraint and acceleration equations yields
$$
\frac{\ddot a}{a}=2V+e^2-(2+4e)A-\mu a^{-4}-(1+e)u^2>0.35V>0 .
$$
This is accelerated growth of the shell radius. Its physical interpretation requires a model for observations.

The [rational checker](check_expansion.py) uses $280<\exp(18000\delta)<300$ from a degree-24 Taylor sum with a geometric bound on the tail. The proof gives a finite lower bound. The [later evolution](LATE.md) requires a separate argument.
