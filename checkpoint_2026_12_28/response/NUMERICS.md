# A tide at one station

## Experiment

Keep the [quiet launch](../../checkpoint_2026_12_27/quiet/FORWARD.md) and the [narrow cloud](../../checkpoint_2026_12_27/quiet/ECHO.md). In units of the anti-de Sitter radius the incident pulse has width $d=0.00016857444798801247$ and shape $[4z(1-z)]^5$ for $0\le z=(T-x-u_0)/d\le1$. Use angular degree 20. Within the cloud let $B=2(x-0.8)/d\in[0,1]$. The columns are [radial tidal curvature](DETECTOR.md) per unit incident amplitude and unit active mass, relative to an entirely soft control. A pure profile has normalized mass density $B^{i-1}(1-B)^{j-1}/\mathrm{Beta}(i,j)$ per unit $B$. The three original shapes have $(i,j)=(5,15),(10,10),(15,5)$. The extra shape $(8,12)$ fills part of the gap between the first two. They overlap.

The fixed station is at $x_o=0.8-d/2$, strictly inside the gap. The [table](tide.csv) gives the fractional time $Y=(T+x_o-u_0-1.6)/d$ on the uniform grid $i/80$ and eight tidal columns. Each of the first three profiles appears once with instantaneous active slope one and once with the [relaxing law](RELAXATION.md) at $a=3/4$ and $\lambda d=4$. The last two columns give the extra profile in that same law order. The step response reaches $1/4$ asymptotically. The local proper time from first to last sample is $\sqrt{1+\tan^2 x_o}\,d$. Times, amplitudes and slopes are model inputs. No detector sensitivity or physical unit scale has been inferred.

## Pressure feedback

Use $k=\ell(\ell+2)$, $m=k-3$, $A=(k-6)/3$, $c=1+r^2/(3f)$, $f=1+r^2$. In [tides.py](tides.py) the variable `a` in `relaxing` denotes $c$, and `depth` denotes the fractional pressure drop. Solve the [soft equations](../../checkpoint_2026_12_19/compression/SIGNAL.md) for $Z_0$. Define $X=\Delta\zeta$, $L=X+3rfc\Delta\psi$, then use
$$
 \Delta Z=\frac{k}{3rfc}(L-X)-3X/r,\quad
 Z=Z_0+\Delta Z,\quad P=Z-aU,\quad \dot U=\lambda(Z-U),
$$
$$
 \ddot X=AX-fcr\,\Delta Z+(3f^2c/r)P,\qquad
 \ddot L=(2mX-kL)/3.
$$
All differences start at zero. These equations result by subtracting the two momentum equations at fixed layer. Angular pressure cancels in the $L$ equation. Thus the same conserved source pair $D,E$ applies. For a dimensionless integration matrix $J$ on the current pulse interval, solve $(1+\lambda dJ)U=\lambda dJ Z$ inside the iteration. The rate acts in coordinate time throughout. In particular this is not a prescription for averaging the final signal.

[The independent layer check](check_material.py) uses two separate solutions at $r=1$ with polynomial forcing. It computes the Taylor coefficients as exact fractions before taking differences, then compares the source terms to the integral solver. It uses degrees 20, 48 and 96, a test width $1/6000$, zero relaxation rate, zero drop, partial and full relaxation. With 72 and 88 terms and 32 collocation nodes the largest discrepancy observed was below $10^{-12}$ relative to the peak of the corresponding source. This manufactured input tests the material equations only.

## Observation and checks

Use the prior [Riemann integral](../../checkpoint_2026_12_27/quiet/ECHO.md), with one endpoint change. Its upper limit in $z$ becomes $1+Y$, at fixed $x_o$. Rescale the rectangle to unit coordinates, evaluate its potential at $x=0.8+d[Yv-(1+Y)u]/2$ with $u,v\in[0,1]$, and multiply the double kernel integral by $Y(1+Y)$. The source domain stays $0\le B\le Y$, $0\le z\le Y-B$ because only the illuminated wedge contributes. A material point never needs the incoming pulse beyond its prescribed width. Convert the return to the [local curvature](DETECTOR.md) with angular factor one. The main common pulse reaches the station earlier and cancels under ideal pairing.

- [Direct recomputation](check_tides.py) uses 20 and 27 nodes for the short integrations, with 56 and 74 nodes for the incident spatial propagation. Peak-scaled changes were below $10^{-12}$ per column on this run. The [decision weights](DESIGN.md) retained their signs and the smallest margin changed by less than $10^{-10}$ of peak on the other grid. Both calculations share the physics and floating-point arithmetic. Grid changes are a sensitivity check.
- [Independent transfer](check_detector.py) propagates the original null samples through the vacuum gap to this station and back. It checks all 243 instantaneous readings for the three original profiles.
- [Exact discrimination](check_design.py) treats the archived decimal entries as rationals. It proves bounds on this particular data table. It does not bound continuum discretization error.

From this directory, `python -B tides.py > /tmp/tide.csv` regenerates a table with the pinned dependencies. The runner uses numerical tolerances for recomputation and the archived rational data for exact comparisons.
