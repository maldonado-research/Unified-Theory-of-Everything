# Can a thin emitter be replaced by a smooth layer?

**Yes in the static example, with a qualification about radial pressure.** A thin shell can obey the dominant energy condition (DEC) even when every sufficiently narrow, smooth replacement with zero radial pressure violates it. A bounded radial pressure can repair the violation while its integral through the layer tends to zero. Its **gradient** still contributes to the angular stress.

The example uses [HDblast's emitting interface][source] at radius $R=1.8$ and mass parameter $M=8$, **with power set to zero**. At that point the surface pressure is about $0.577$ times the surface density. A smooth replacement with zero radial pressure approaches a local pressure ratio of $1.075$ at its outer edge. We construct a replacement of width $0.01$ with both local pressure ratios below $0.627$. This is a separate static benchmark. It gives no law for emitting the pulse or exciting a nonspherical mode.

## Static gravity and the surface limit

Use five dimensions, unit AdS length and $k=\kappa_5^2>0$. HDblast uses $k=6$ in the cited example. The ratios below are independent of $k$. Keep the cosmological constant on the geometric side. Here the diagonal matter DEC means $\rho\ge\max(|p_r|,|p_t|)$, as in the [literature comparison](SOURCES.md). In
$$
 ds^2=-e^{2\nu}dt^2+dr^2/F+r^2d\Omega_3^2,\qquad
 F=1+r^2-m(r)/r^2 ,
$$
the static Einstein equations and radial conservation for orthonormal stresses $(\rho,p_r,p_t,p_t,p_t)$ give
$$
 \rho=\frac{3m'}{2kr^3},\qquad
 r\nu'=\frac{r^2+m/r^2+kr^2p_r/3}{F},\qquad
 3p_t=3p_r+(\rho+p_r)r\nu'+r p_r'. \tag{1}
$$
Normalize the lapse in the exterior vacuum and integrate inward. The angular Einstein equation then follows from conservation. Take a smooth nondecreasing mass from zero to $M>0$ on $[R-w/2,R+w/2]$, constant on either side. Require $1+R^2>M/R^2$ and take $w$ small enough that $F>0$. Define
$$
 A=\sqrt{1+R^2},\quad d(m)=\sqrt{A^2-m/R^2},\quad D=d(M),
 \qquad Q=1+2R^2,\qquad B=\frac{Q}{AD}.
$$

First set $p_r=0$, as in the [static cloud calculation](static_cloud.py). Across the layer, $e^\nu$ changes by $O(w)$ since $\nu'$ is bounded. The proper integral of the density tends to
$$
 \Sigma=\lim_{w\to0}\int \rho\,\frac{dr}{\sqrt F}
 =\frac{3}{2kR^3}\int_0^M\frac{dm}{d(m)}
 =\frac{3(A-D)}{kR}.
$$
In the same limit $3p_t/\rho=Q/d^2-1+O(w)$ wherever $\rho>0$. The limiting density measure is uniform in $d$ on $[D,A]$ because $\partial m/\partial d=-2R^2 d$. Hence the ratio of integrated pressure to integrated density tends to
$$
 \gamma=\frac{1}{3}\left(\frac{Q}{AD}-1\right).
$$
This is also the Israel pressure divided by $\Sigma$, from the jumps in temporal and angular curvature with the normal toward increasing radius,
$$
 p_{\rm surf}=\frac{1}{k}\left[\frac{R+M/R^3}{D}-\frac RA+\frac{2(D-A)}R\right]
 =\gamma\Sigma.
$$

## What averaging loses

The surface satisfies DEC for $4AD\ge Q$. For the zero-radial-pressure layer to satisfy DEC all the way to its outer edge as $w\to0$, one needs $4D^2\ge Q$. A strict inequality in the latter direction suffices at small width by continuity. Expressed as upper mass thresholds these are
$$
 M_{\rm surf}=R^2\left(A^2-\frac{Q^2}{16A^2}\right),\qquad
 M_{\rm vol}=\frac{R^2(3+2R^2)}4 .
$$
At $R=1.8$, they are $11.06544$ and $7.6788$. For $M=8$ the limiting fraction of the proper energy in regions with $p_t>\rho$ equals
$$
 \frac{\sqrt{Q/4}-D}{A-D}=0.050441835 .
$$
This result is independent of the shape of the mass transition. The crossing at $d=\sqrt{Q/4}$ has zero limiting measure. At finite width the pressure ratio approaches its outer value from within the matter, where the density is still positive.

For comparison, the [earlier sampled band](../synchronization/MASS.md) at $r\ge4.68$, with an enclosed mass capped at $9.396$, admits even the stronger local test $2m<r^2$ for the zero-radial-pressure model. Indeed (1) then gives $3p_t/\rho=r\nu'<1$, the squared speed criterion for timelike circular streams. This check concerns that band alone. It gives no stability criterion or guarantee that a wave source fits the available mass.

## A smooth completion for strict surface DEC

For any $0<\gamma<1$ above, let $s=(r-R+w/2)/w$, $m=M P(s)$, with $P$ the cumulative integral of a smooth symmetric unimodal bump on $[0,1]$ of unit area, strictly positive in the interior. For example normalize $\exp[-1/(s(1-s))]$ there and extend the bump by zero. Choose
$$
 y(m)=B(A-d)(d-D),\qquad p_r(r)=\frac{3}{kR^2}y(m(r)).
 \tag{2}
$$
The radial pressure is nonnegative, bounded independently of $w$ and vanishes in both vacuum regions. Define $p_t$ by (1). The identity
$$
 \frac{Q+y}{d^2}-1+2R^2\frac{dy}{dm}=B-1=3\gamma \tag{3}
$$
explains this choice. It makes the leading pressure ratio constant across the layer. Equivalently, the first-order equation (3) gives $(y/d)'_d=Q/d^2-B$ with zero values at $A,D$, fixing $B$ and (2).

To check the edges where the density vanishes, set $L=R-w/2$, $U=R+w/2$, $C=B(A-D)/(2R^2D)$ and $Y=B(A-D)^2/4$. Then $|y_m|\le C$, $0\le y\le\min(Y,Cm,C(M-m))$. Unimodality gives $\min(P,1-P)\le P'/2$. Everywhere inside,
$$
 0\le z=\frac{p_r}{\rho}
 =\frac{2wr^3 y}{R^2 M P'}\le h=\frac{wU^3 C}{R^2}.
$$
For fixed $m$, put $G(r,m)=[1+(2+y/R^2)r^2]/F-1$. The exact expression is
$$
 3p_t/\rho=G+2r^4 y_m/R^2+z(3+G).
$$
With $f=1+L^2-M/L^2>0$, $N=1+(2+Y/R^2)U^2$, bound $|\partial_r G|$ at fixed mass by
$$
 g=\frac{2U(2+Y/R^2)}{f}+\frac{N(2U+2M/L^3)}{f^2}.
$$
Comparing with (3) yields
$$
 3|p_t/\rho-\gamma|
 \le \frac{w}{2}\left(g+\frac{8U^3 C}{R^2}\right)+h(2+N/f).
$$
Thus both ratios meet DEC for sufficiently small width. The proper radial pressure integral tends to zero and the angular pressure integral to $\gamma\Sigma$. For the HDblast numbers and $w=0.01$, $h<0.00419$ and $|p_t/\rho-\gamma|<0.04969$ uniformly. At the vacuum endpoints all stresses vanish. This proves existence of a static stress profile, leaving its material equation of state and response to motion open. The [moving-interface calculation][motion] illustrates why static data alone do not determine that response.

## The sharp threshold for a smooth static replacement

There is a converse even without assuming bounded radial pressure in advance. Keep $M,R$ fixed, a regular vacuum core, and vacuum outside a shrinking annulus. For any smooth static DEC family let $d\ell=dr/\sqrt F$, $u=(r^2+m/r^2)/F$, $v=kr^2p_r/(3F)$. Then $r\nu'=u+v$. Integrating (1) by parts with zero pressure at both edges gives the exact relation
$$
 3\int p_t\,d\ell
 =\int \left[\rho u+(2+2u+v)p_r\right]d\ell . \tag{4}
$$
Indeed the derivative of $r/\sqrt F$ contributes $-1+rF'/(2F)$ in the pressure coefficient. The term $-m'p_r/(2rF)$ cancels $\rho v$ exactly.

For all sufficiently small widths, $F$ stays uniformly positive, so $u$ is uniformly bounded. Wherever $p_r\ge0$, (1) implies $rp_r'\le3\rho$. Wherever $p_r\le0$, it implies $rp_r'\ge-(3+u)\rho$ since $0\le\rho+p_r\le\rho$ and $v\le0$. Integrate from the preceding zero of $p_r$ in either case. Since $\int\rho\,dr\le3M/(2kL^3)$, these bounds keep $|p_r|$ uniformly bounded. The second term on the right of (4) therefore contributes only $O(w)$, irrespective of rapid pressure gradients.

It follows that $\int p_t\,d\ell/\int\rho\,d\ell\to\gamma$ for every such family. Thus **$\gamma\le1$ is necessary**, and the limiting lower bound on the supremum of absolute pressure divided by density in the matter is $\gamma$. Construction (2) attains this bound in the limit for $\gamma<1$.

### At the threshold

Suppose $\gamma=1$. Keep $M$ fixed. Since $M_{\rm surf}=R^2[3(1+R^2)/4+1/4-1/(16(1+R^2))]$ increases strictly with radius, the strict construction at radii approaching $R$ from above already yields a sequence tending to this same interface.

We can even keep the exact support endpoints $L=R-w/2$, $U=R+w/2$ for every sufficiently small $w$. The following proof uses an **asymmetric** mass profile concentrated around $R_*=R+w/4$. It imposes no symmetry or fixed mass centroid. Use starred quantities $A_*,D_*,Q_*,d_*,\gamma_*$ evaluated at $R_*$. Then $0<\gamma_*<1$. Instead of prescribing $p_r$, set $p_t=\eta\rho$ and tune the constant $\eta$ to make $p_r$ vanish at both ends. Put $s=(r-L)/w$, $y=kR_*^2p_r/3$, $m_s=dm/ds$. Equation (1) gives
$$
 \frac{dy}{ds}=\frac{R_*^2 m_s}{2r^4}(3\eta-G_*)-\frac{w}{r}(3+G_*)y,
 \qquad G_*=\frac{r^2+m/r^2+(r/R_*)^2y}{F}. \tag{5}
$$

1. Start with $m_s$ a smooth unimodal bump of integral $M$ on an interval of length $\delta$ centered at $s=3/4$. Take $y=0$ to its left. In the rescaled coordinate along the bump, $r=R_*+O(w\delta)$ and the last term of (5) acquires a factor $\delta$. At $\delta=0$ the rescaled solution is
   $$
    y=(A_*-d_*)[(1+3\eta)d_*-Q_*/A_*].
   $$
   Its exit value is $3D_*(A_*-D_*)(\eta-\gamma_*)$. This has a simple zero at $\gamma_*$. The rescaled problem uses a fixed smooth bump shape and has smooth coefficients near this bounded solution since $F$ stays positive. For each fixed small $w$, smooth dependence and the implicit function theorem therefore give an exit zero with $0<\eta<1$ by taking $\delta$ sufficiently small. Continue by zero through the remaining vacuum.
2. For fixed $w,\delta$ this is also a simple zero of $y(1)$ starting from $y(0)=0$. The vacuum continuation multiplies the exit derivative by a positive exponential. Replace $m_s$ by a convex combination with a second smooth unimodal bump of the same integral and mode, positive on all of $(0,1)$ and flat at both endpoints. With a sufficiently small positive mixing weight the simple zero persists with $0<\eta<1$. The solution extends smoothly by zero at both endpoints of the full support.
3. The two small parameters may depend on $w$. Choose them so that $|y|$ stays bounded independently of $w$, possible by uniform closeness in each step to the preceding bounded solution. The displayed limiting polynomial is bounded uniformly as $R_*\to R$. Equation (5) then gives $|dy/ds|\le c(m_s+w|y|)$ with $c$ independent of the concentration. Integrating from either zero endpoint and applying Grönwall gives $|y|\le c e^{cw}\min(m,M-m)$. Unimodality implies $\min(m,M-m)\le m_s$, using the left integral before the peak and the right integral after it. Thus $|p_r|/\rho=2wr^3|y|/(R_*^2m_s)=O(w)$ uniformly inside the layer.

This establishes sufficiency at equality for arbitrary smooth anisotropic stresses in the sense of existence, with no constitutive law or dynamical stability assumed. A fixed symmetric shape at equality is a separate question.

## Can the central clock distinguish the two layers?

Use the exterior vacuum time for the [clock comparison](timing.py). The cavity lapse is $e^\nu=\alpha\sqrt{1+r^2}$. Subtracting $F'/(2F)$ from (1) and integrating gives
$$
 -\log\alpha=\int_L^U \left(\frac{m'}{2r^2}+\frac{kr p_r}{3}\right)\frac{dr}{F}.
$$
The mass term approaches $\log(A/D)$, and the pressure term tends to zero for any of the DEC families above. The same limiting clock factor $\alpha=D/A\simeq0.646264$ in the example thus accompanies different local pressure profiles. At **equal mass profile** and finite width, compare the pressure in (2) with the zero-radial-pressure reference. The repaired layer slows the central clock by a logarithmic amount
$$
 0<\log(\alpha_{0}/\alpha_{\rm repaired})
 \le \frac{w U Y}{R^2 f}<0.001160
$$
for $w=0.01$ and the same HDblast parameters. The bound covers only the change in radial stress at fixed geometry of the spatial slice. The reference fails DEC. Agreement of the limiting cavity clocks by itself cannot diagnose that failure.

## Public research review

The [inventory](INVENTORY.json) records searches on 18 December 2026 UTC. Between 22:09:06 and 22:09:29 two all-version Zenodo queries for the creator name with page sizes 20 and 25 agreed on **212 versions across nine concepts**. An ORCID query matched the same 202 records carrying that identifier. The ten name-only matches remain unconfirmed. The latest-only query returned nine representatives. Since the [previous snapshot](../synchronization/INVENTORY.json), the index added [shared synchronization](https://doi.org/10.5281/zenodo.25396995) and [pulse arrival](https://doi.org/10.5281/zenodo.25398462).

The review covered metadata, the two added descriptions, selected GitHub texts and the public [HDblast](https://maldonado-research.github.io/HDblast/), [arrival](https://maldonado-research.github.io/HDblast/arrival/), [pairs](https://maldonado-research.github.io/HDblast/pairs/) and [Unified Theory](https://maldonado-research.github.io/projects/unified-theory-of-everything/) pages. GitHub main branches checked at 22:08:43–44 showed seven new commits in HDblast and two in Unified Theory. The emitting interface considered here comes from the later HDblast GitHub work. The arrival paper addresses the receiving wall. The unchanged project summaries for black-holes-hrf, Millennium-Prize-Problems, DMDE, AntiMatter and faster-than-light supplied no additional radial constitutive law for (1). The inventory lists commits and selected files. This comparison does not establish priority or cover every archived full text.

[Offline checks of the surface limit, finite layer and snapshot](check_related.py)

[source]: https://github.com/maldonado-research/HDblast/blob/76f96f6b28d26f37da6e1d4dc06339cfff3abd77/research/HDBLAST_STATIC_EMITTER_20261218/source.md
[motion]: https://github.com/maldonado-research/HDblast/blob/76f96f6b28d26f37da6e1d4dc06339cfff3abd77/research/HDBLAST_EMITTER_LAUNCH_20261218/motion.md
