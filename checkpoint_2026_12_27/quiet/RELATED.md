# Can a source produce the specified wave?

**Yes, as a controlled vacuum boundary problem.** In fact, a positive pulse that returns smoothly to zero on the prescribed null surface forces the canonical energy flux of the master wave to point **back into the source** near the end of the pulse. An emitter that only permits outward flux in this variable would fail. The total net energy supplied is positive.

This is a test of the incident wave in [the quiet-cloud calculation](front.py). The power here is the conserved energy current of a linear scalar master equation, in the normalization below. It is quadratic in the wave. It is distinct from the material luminosity, a local stress tensor for gravity or the small paired expansion response. Negative outward flux can just mean absorption.

## Construct the drive on a timelike surface

Use $u=T-x$, $v=T+x$, $x=\arctan r$, wavefront $u=u_0$, $s=u-u_0$, $x_0=0.30$, $v_0=u_0+2x_0$, $d=0.00016857444798801247$. At $v=v_0$ require the real master field $\Phi$ to take the values
$$
 G(s)=[4(s/d)(1-s/d)]^5,\qquad 0<s<d .
$$
The field is zero ahead of the wave. To test the full switch-off also set $G=0$ for $d\le s\le 2d$. The direct simulation only needs $0\le s\le d$. Place an ideal controlled boundary at $x_b=x_0-d$, well inside the cloud's inner edge $x=0.40$. The following argument takes place entirely in the vacuum between this boundary and the specified null segment.

With $z=v_0-v$, $H(s,z)=\Phi(u_0+s,v_0-z)$ and $k=\ell(\ell+2)$ define
$$
 Q(s,z)=\frac{1}{4}\left(\frac{k+3/4}{\sin^2 x}
                   -\frac{1}{4\cos^2 x}\right),
 \qquad x=x_0-(s+z)/2 .
$$
The exterior part of the backward region is the triangle $s,z\ge0$, $s+z\le 2d$. The sign in $H_{sz}=QH$ is positive because $z$ decreases with $v$. The solution is the unique fixed point
$$
 H(s,z)=G(s)+\int_0^s dp\int_0^z dy\, Q(p,y) H(p,y).
$$
Indeed $0<q_-\le Q\le q_+$ using the endpoints at $x_0$ and $x_b$ respectively. In supremum norm the integral operator is bounded by $\varepsilon=q_+ d^2$ because $sz\le d^2$. For the three degrees tested, $\varepsilon<0.000767$. Iteration gives $H\ge G\ge0$.

At $z_b(s)=2d-s$ the derivatives are
$$
 U(s)=\partial_u\Phi|_b=G'(s)+\int_0^{z_b(s)} Q(s,y)H(s,y)\,dy,\qquad
 S(s)=-\partial_v\Phi|_b=\int_0^s Q(p,z_b(s))H(p,z_b(s))\,dp .
$$
Prescribe **only $U$**, the characteristic coming from the boundary into the exterior. The returning characteristic $S$ follows from the field equation and the quiet front. The required drive at time $s$ uses $G$ only up to $s$. The identity
$$
 H(s,z)=\int_0^s\left[U(p)-\int_z^{2d-p}Q(p,y)H(p,y)\,dy\right]dp
$$
is also a forward construction, unique by contraction with norm at most $2\varepsilon$. Thus the control really does reproduce the null data. No feedback from the cloud is needed. All points of this triangle have $x\le x_0$, and the first ray cannot have travelled from the cloud to this triangle.

## Absorption is forced at switch-off

Let $I=\int_0^d G(s)\,ds=256d/693$. On any rectangle $[0,s]\times[0,z]$ inside the triangle the supremum over $y\le z$ of $\int_0^s H(p,y)\,dp$ is at most $I/(1-\varepsilon)$, by integrating the fixed point and moving the bound $\varepsilon$ times this supremum to the left. Therefore for $d\le s\le 2d$,
$$
 q_- z I\le H(s,z)\le\frac{q_+ z I}{1-\varepsilon},\qquad
 q_- I\le S(s)\le\frac{q_+ I}{1-\varepsilon},
$$
$$
 \frac{q_-^2 I z_b^2}{2}\le U(s)\le
 \frac{q_+^2 I z_b^2}{2(1-\varepsilon)},\qquad
 \frac{|U|}{S}\le\rho_*=\frac{q_+\varepsilon}{2q_-(1-\varepsilon)}<0.00039 .
$$
In particular, at $s=d$ these results need only the original pulse through $d$ and its vanishing value and derivative there. The same bounds at $d$ apply to any differentiable nonnegative initial pulse with those endpoint conditions and positive area $I$.

For the wave equation $\Phi_{TT}-\Phi_{xx}+4Q\Phi=0$, take energy density $\mathcal E=(\Phi_T^2+\Phi_x^2+4Q\Phi^2)/2$ and outward flux $j=-\Phi_T\Phi_x$. Since $Q$ depends only on $x$, $\mathcal E_T+j_x=0$. At the boundary $j_b=U^2-S^2<0$ for $d\le s\le2d$ and, by continuity, on an interval **before** $d$. A source with $j_b\ge0$ at every time cannot even supply the entire direct interval with a quiet front in this geometry. A real material source could accept returned energy.

The stationary boundary supplies a net energy
$$
 N=\int_0^{2d}j_b(s)\,ds
   =\int_0^d\big[G'(s)^2+Q(s,0)G(s)^2\big]\,ds>0 .
$$
To see this, integrate the current over the triangle. The front contributes zero. On $v=v_0$ the transported energy is $(\mathcal E+j)\,ds/2$. Write $R=-\int_d^{2d}j_b(s)\,ds$ for the amount returned in that final interval alone. Then
$$
 d(q_- I)^2(1-\rho_*^2)\le R\le
 d[q_+I/(1-\varepsilon)]^2 .
$$
The ratio $R/N$ quantifies a small mandatory return, excluding any earlier absorption.

## How much error must an outward-only source allow?

**At least one sample in continuous time must miss the target by more than 16.5% of its peak** if $j_b\ge0$ throughout the direct interval. This is an error on the launch segment, with the quiet front and the same potential. It allows a signed perturbed pulse and does not require it to end smoothly at zero. Require a continuously differentiable real master field.

Suppose instead that the perturbed null data $\widetilde G$ differ from $G$ by at most $\eta=0.165$ on $[0,d]$. The backward solution operator has norm at most $1/(1-\varepsilon)$. Positivity for the target gives
$$
 \widetilde H(s,z)\ge G(s)-\frac{\eta}{1-\varepsilon},
 \qquad
 |\widetilde H(s,z)-G(s)|\le
 \frac{\eta+\varepsilon}{1-\varepsilon}=\delta .
$$
Set $\alpha=0.36$. On $\alpha d\le s\le d$ the prefix mean $s^{-1}\int_0^s G(p)\,dp$ exceeds $0.1704$. Its minimum occurs at an endpoint since the pulse rises then falls. Indeed the derivative of $sG(s)-\int_0^s G$ is $sG'(s)$, so the mean can turn only from increasing to decreasing. Direct polynomial integration checks both endpoints. Consequently
$$
 \widetilde S(s)\ge s\left(0.1704\,q_- -
 q_+\frac{\eta}{1-\varepsilon}\right)>0
$$
throughout this interval. Nonnegative flux would force $|\widetilde U|\ge\widetilde S>0$. Continuity fixes the sign of $\widetilde U$. The boundary value $\widetilde B(s)=\widetilde H(s,2d-s)$ must then be monotone, since $\widetilde B'=\widetilde U-\widetilde S$. But $\delta<0.166$ and $G(\alpha d)<0.665$, so $\widetilde B(d/2)$ is strictly above both $\widetilde B(\alpha d)$ and $\widetilde B(d)$. This contradiction proves the claim. The estimate need not be sharp. An emitter that can take in energy avoids this obstruction.

## What happens if the drive is cut at $d$?

Turning off $U$ at $s=d$ leaves earlier readings unchanged. It fails to give zero null data through $2d$. Let $W(s)=\int_d^s U(p)\,dp$ for $s\ge d$. The difference between the desired and truncated fields obeys the forward construction with source $W$. The subtracted integral is a positive operator $K$ with norm at most $\varepsilon/2$ on this last triangle, since $\int_d^{2d}(2d-p)\,dp=d^2/2$. Monotonicity gives $KW\le(\varepsilon/2)W$. Grouping the convergent inverse in pairs, $\sum_{n\ge0}K^{2n}(W-KW)\ge0$. The forward equation then bounds the difference between $(1-\varepsilon/2)W$ and $W$. At $s=2d,z=0$ the truncated field is negative, with magnitude $C$ satisfying
$$
 \left(1-\frac{\varepsilon}{2}\right)\frac{q_-^2 I d^3}{6}
 \ \le C\le\ \frac{q_+^2 I d^3}{6(1-\varepsilon)} .
$$
This residual concerns a boundary experiment beyond the direct window. It is neither a measurement at the wall nor an error in the earlier trace.

| Degree | Upper bound for $\rho_*$ | Returned energy $R/N$ | Cutoff error $C$ per unit peak |
|---:|---:|---:|---:|
| 20 | $1.797\times10^{-5}$ | $(2.781,2.789)\times10^{-11}$ | $(7.913,7.932)\times10^{-11}$ |
| 48 | $9.789\times10^{-5}$ | $(8.253,8.275)\times10^{-10}$ | $(2.347,2.354)\times10^{-9}$ |
| 96 | $3.839\times10^{-4}$ | $(1.267,1.273)\times10^{-8}$ | $(3.605,3.618)\times10^{-8}$ |

[The check](check_related.py) encloses sine and cosine by alternating Taylor polynomials with rational endpoints. It integrates $G'^2$ and $G^2$ by beta integrals and uses the endpoint bounds for $Q$. As a numerical check, piecewise Gauss integration solves the two integral equations, tests the net energy identity, and propagates the omitted drive separately. The rectangular quadrature extends the smooth coefficients beyond the triangle. The exact equations on the triangle only use that triangle. The analytic inequalities establish the bounds.

## Which HDblast results enter?

- [The quiet-core calculation][quiet] supplied the idea of constraining an unmeasured characteristic by the retarded field equation. Here the source controls an outward characteristic, the geometry is external to the source and the bounds are for a short triangle. No HDblast delay or luminosity is substituted.
- [The first echo][echo] distinguishes the tide coming back to an emitter from a change of its material output. Here return is possible even before a signal can reach the cloud because the vacuum potential scatters the wave. [The static shell analysis](../../checkpoint_2026_12_19/compression/RELATED.md) is a further warning against inferring source stability from successful waveform control.
- [Thermal beams with the same recoil][thermal] shows how identical transmission can hide different reflected phases and internal energy budgets in a frozen reciprocal device. Our boundary construction leaves open the Einstein junction, physical preparation of the source and any internal mechanism for accepting the return. No bound on energy stored in a thermal apparatus follows from $R$.

[Public inventory](INVENTORY.json), 27 December 2026 UTC, before this release. Two Zenodo creator-name passes agreed on 233 versions across nine concepts. An ORCID query matched 223. Ten name-only matches remain unassigned. Relative to the [previous inventory](../../checkpoint_2026_12_19/compression/INVENTORY.json) there were 16 additions, comprising Edition 46 and 15 HDblast records. Of seven GitHub main branches, HDblast advanced by 37 commits and this repository by four. We inspected selected texts and public pages including the [arrival comparison](https://maldonado-research.github.io/HDblast/arrival/). The unchanged AntiMatter, Millennium-Prize-Problems, black-holes-hrf, dmde-research and faster-than-light introductions supplied no additional source law for this test. The review covers public metadata and selected findings. It cannot establish novelty.

[quiet]: https://github.com/maldonado-research/HDblast/blob/26f630d08ec260b63bc4a46f1198bc0cb711e8b7/research/HDBLAST_TIDAL_BENDING_20261219/quiet.md
[echo]: https://doi.org/10.5281/zenodo.25402702
[thermal]: https://doi.org/10.5281/zenodo.25678349
