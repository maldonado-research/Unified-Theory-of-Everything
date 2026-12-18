# What can optical data determine about a spherical cloud?

With zero radial pressure, the local radial light travel rate on an interval determines the **enclosed mass** there once the mass at one radius is fixed. The inversion takes one ordinary integral. If the interval covers only part of the material, even a known total mass and absolute travel times can leave an ambiguity.

This is an ideal inverse problem. It assumes that the radii of the initial data and the optical rate can be supplied independently. A single receiver history has no demonstrated ability to supply either.

## A first integral

Follow [the timing notation](TIMING.md). Write $m(r)$ here for **enclosed cloud mass**, distinct from the donor rest mass. The total cloud mass is $M$. Set
$$
 f=1+r^2,\quad C=\frac1{r^2 f},\quad F=f(1-Cm),\quad
 D=\frac{dT_i}{d(\arctan r)}=\frac{f}{N\sqrt F},\quad Y=D^2 .
$$
Work at $r>0$ on the static branch $1-Cm>0$ with continuous nonnegative density. The [radial Einstein equation](STATIC.md) with zero radial pressure gives $(\log N)'=(r+m/r^3)/F$. Logarithmically differentiating $Y$ and eliminating $N'$ gives
$$
 (1-Cm)Y'=(Cm'+2C'm)Y,\qquad
 \boxed{(m C^2Y)'=C Y'.}
$$
A nonzero radial pressure changes the first equation. The symmetry and pressure assumption are essential to this calculation.

Given $m_*=m(r_*)$ at one radius, put $Z=Y-1$ and use a star for other quantities at that radius. Integration by parts gives
$$
 \boxed{\displaystyle m(r)=
 \frac{m_* C_*^2Y_*+C(r)Z(r)-C_* Z_*-\int_{r_*}^r C'(s)Z(s)\,ds}
 {C(r)^2Y(r)}.}
$$
Subtracting unity reduces cancellation for weak gravity. No derivative of the measured $D$ enters. Taking $Z=Y$ instead leaves the formula unchanged. This shows that with a supplied mass anchor even a common multiplicative clock calibration cancels. The inferred function must still obey $0\le m\le M$, $m'\ge0$ and $Cm<1$. The local density $3m'/(2\kappa_5^2 r^3)$ requires a derivative.

* In the outer vacuum collar with the matched clock, $D_*=(1-C_* M)^{-1}$. Thus $m_*=M=(1-1/D_*)/C_*$ there. An independent value of $M$ also checks the calibration.
* In a known empty central hole without a point mass, use $m_*=0$ at **positive** radius even though the interior clock is redshifted.
* In a band lying strictly inside the material, either endpoint mass suffices. Without one, local solutions differ by $A/(C^2Y)$ for a constant $A$. Physical tests can restrict $A$. In particular a known vacuum subinterval with its mass constant supplies extra information.

If an ideal experiment provided the full starting-radius map $r_M(t)$ and its [local width](TIMING.md) $W_M(t)$ for known $M$, one could insert $D(r_M(t))=h\dot u K/W_M(t)$, with $K$ obtained from the matched donor trajectory. Extracting the width from positions requires differentiation. Even this ideal map covers only the radii swept during the observation window.

## A partial band can remain ambiguous

Consider a smooth cloud with $m'>0$ throughout the open annulus $(a,b)$ and an observed closed band strictly inside it. Keep both vacuum regions and the total mass fixed. Absolute travel from each observed radius to $R_e>b$ supplies the integral of $D/f$ above that radius. The following perturbation preserves **all** those integrals.

1. Above the band but inside the annulus, pick a nonzero smooth compact function $v$ with $\int v/f\,dr=0$, using two separated opposite bumps. Set $D_{\rm new}=D+\eta v$ there. Take arbitrarily small $\eta$ with
$$
 J=\int C'(2\eta Dv+\eta^2v^2)\,dr\ne0 .
$$
This is possible because the quadratic coefficient is strictly negative.
2. Below the band but inside the annulus, choose a smooth compact nonnegative bump $w$ of positive integral. Set $Y_{\rm new}=Y-Jw/\int C'w\,dr$ there. Leave $D$ unchanged everywhere else and use the positive square root.
3. Invert from the original outer anchor. On the band the mass changes by $J/(C^2Y)$. Below both perturbations it is unchanged since $\int C'(Y_{\rm new}-Y)\,dr=0$. Above both it is unchanged by construction.

The reconstructed $m$ is arbitrarily close in value and first derivative to the original on a compact interior interval containing both perturbations. There $m'$ has a strictly positive minimum, so small enough changes preserve monotonicity and the static branch. Outside that interval the solution is unchanged. Defining $N=f/(D\sqrt F)$ recovers the radial equation by the first integral and preserves the collar normalization. Thus these are admissible spherical solutions. Their donors have identical motion. Absolute travel, local width and the initial position map on the observed band agree despite different enclosed masses. This argument requires unobserved room on both sides of the band.

## Stability in the stated data norm

Compare two profiles on the **same areal radii** with the collar clock normalization and $Y,\widetilde Y\ge1$. Write $\epsilon=\|\widetilde Y-Y\|_\infty$ and $\Delta$ for the difference. Subtracting the formulas gives
$$
 C^2\widetilde Y\,\Delta m=
 C(1-Cm)\Delta Y-C_*(1-C_*m_*)\Delta Y_*
 -\int_{r_*}^r C'\Delta Y\,ds+C_*^2\widetilde Y_*\Delta m_*.
$$
Since $C$ decreases, the first three terms are bounded together by $2\max(C,C_*)\epsilon$. The last term displays the separate sensitivity to an erroneous mass anchor. With a fixed mass at the **outer endpoint** the uniform mass error is at most $2\epsilon/C_{\min}$. The same bound holds if the anchor is inferred from a calibrated outer vacuum, since its combined boundary contribution becomes $-C_*\Delta D_*$. For a fixed inner mass use $2C_{\max}\epsilon/C_{\min}^2$.

Over $[4.67,4.69]$ these constants are below 1012 and 1029 respectively. An absolute error of $10^{-7}$ in $D^2$ can therefore give an upper bound of about $10^{-4}$ in mass parameter units. Relative errors for tiny clouds can be large. These bounds make no stability claim for density, radius registration or recovery of $D$ from noisy travel times.

## Checks

Run [check_inverse.py](check_inverse.py) with the [pinned environment](../../docs/VERIFICATION.md). The script verifies the differential identity symbolically and integrates the lapse directly for $m/M=10s^3-15s^4+6s^5$, $s=(r-a)/(b-a)$. It tests both fixed endpoint masses, inference from the outer collar, rescaled clocks and oscillatory errors. At $M=9$ the maximum reconstruction error over the three choices falls from $2.10\times10^{-8}$ to about $10^{-12}$ as the grid increases from 64 to 1024 intervals.

A separate synthetic example at $M=1$ tests the ambiguity on $0.36\le s\le0.60$ with 4096 intervals. The midpoint mass difference is about $-1.35\times10^{-8}$ while the computed travel differences across the band are below $10^{-17}$. Reintegrating the lapse from the changed mass recovers the prescribed optical profile. The numerical examples check the construction on sampled grids. The exact ambiguity follows from the integral argument.
