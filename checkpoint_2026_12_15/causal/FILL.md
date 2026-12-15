# Specifying the oscillator energy without changing the first three force moments

The [mass and count adjustment](MASS.md) still allows the first three moments of the old oscillator force to vanish at release, even when we require the passive label $Q=X^2/2+d+r_0$ to be as small as $.00005$. The extra stored energy can be supplied by **one adjustable drive direction** with support after transfer. This construction prescribes the earlier scalar field and clock. The [homogeneous work bound](MASS.md) explains why the actual loading question goes further.

## The energy to be supplied

Use the unshifted $T=6$, $N=16384$ spectrum of [MOMENTS.md](../reach/MOMENTS.md), with the same $\phi=.006$ and proper field velocity $.001$ at release. For sufficiently small $\delta$ the retuned family has $.000504<R<.000519$, $4.4259<a<4.4261$ and $|H_0|<.01$. The angular shape $1-.01Q_2$ lies between $.99$ and $1.01$, so the count normalization gives $.93<c=n^{-1/3}<.95$. Require
$$
 E_{\rm target}=c^4R-.00005,\qquad .00032<E_{\rm target}<.00038 .
$$

Start with the seven-term real drive $f_0$ in [MOMENTS.md](../reach/MOMENTS.md) on conformal lag $0\le s\le3$. The proof there of the coefficient bounds, three vanishing moments and $\|f_0\|_2^2<.00015$ extends to this smaller clock. Those estimates use $0<c\le1.01$ only, through upper bounds on the endpoint value, endpoint derivative and proper duration. Its separate lower bound for $Q$ at the old $R$ is unnecessary here. For any real drive $f$, write
$$
 T_j(f)=\int_0^3 f(s)e^{i\omega_js}\,ds,\quad
 \omega_j=(2j+1)\pi/6,\quad w_j=\frac{2}{3(1+\omega_j^2/10000)},\qquad
 E(f)=\tfrac12\sum_{j<N} w_j|T_j(f)|^2 .
$$
Thus $E(f_0)\le\|f_0\|_2^2<E_{\rm target}$.

## A direction with a guaranteed energy

Choose a unit real vector $(b_6,\ldots,b_{10})$ and set
$$
 P(s)=\sqrt2\sum_{k=6}^{10} b_k\sin(2\pi k(s-1/4))
 \quad(1/4\le s\le5/4),\qquad P=0\quad\text{elsewhere}.
$$
Impose $\sum k b_k=0$ and the three force conditions
$$
 \sum_{j<N} w_j\operatorname{Re} T_j(P)=
 \sum_{j<N} w_j\omega_j\operatorname{Im} T_j(P)=
 \sum_{j<N} w_j\omega_j^2\operatorname{Re} T_j(P)=0 .
$$
Four homogeneous linear equations in five variables allow such a unit vector. Fix it for every material element. The first equation matches the derivative to zero at both edges. The area vanishes identically, so this perturbation changes neither the total field displacement in $G$ nor the endpoint drive values and slopes.

Orthogonality gives $\|P\|_2=1$ and $\|P'\|_2\le20\pi$. Extend by zero to a length-six interval. All odd signed frequencies form a complete Fourier basis after multiplication by a phase. By reality and Parseval,
$$
 \sum_{j\ge0}|T_j(P)|^2=3,\qquad
 \sum_{j\ge0}\omega_j^2|T_j(P)|^2=3\|P'\|_2^2 .
$$
Use Jensen's inequality for the convex decreasing function $z\mapsto(1+z/10000)^{-1}$ with weights $|T_j(P)|^2/3$, then subtract an upper bound on the discarded tail. This gives
$$
 E(P)\ge\frac{1}{1+(20\pi)^2/10000}
       -\frac{(20\pi)^2}{\omega_N^2}>.71 .
$$
Consequently $E(f_0+bP)=E_{\rm target}$ has exactly one positive solution in $b$. The constant term after subtraction is negative, so the positive root is simple and analytic in the release parameters. By the triangle inequality for $\sqrt E$,
$$
 b\le\frac{\sqrt{E_{\rm target}}+\sqrt{E(f_0)}}{\sqrt{E(P)}}<.038 .
$$

## Preserving the stores

The new contribution to $G(\phi(s))=\int_s^3 f$ vanishes off the window. Inside, Cauchy–Schwarz on the five coefficients bounds it by $.038\sqrt{10}/(6\pi)<.0064$. On that same window the earlier low-frequency primitive obeys
$$
 G_0\ge \frac{16(.0023)}{5p}\big[1-(5p/4)^5\big]-.000016>.012,\qquad p=\pi/6 ,
$$
using the seven-term error bound and $\sin(ps)\le ps$. The field therefore remains above the shoulder there. The earlier transfer is unchanged. In particular the earlier prescribed store initialization $X=.162$, $d=.000003$ leaves $X^2/2+d<.000032$ once transfer ends. Choose the advected $r_0=.00005-(X^2/2+d)_{\rm end}$ at the start. It is positive and below $.00005$. The initial trigger is already saturated in this preparation. No original donor history or prescribed initial radiation fraction is recovered.

At release the reduced labels, canonical oscillator pairs and metric data depend analytically on position. The spatial one-form of the earlier construction again has only one polar variable. The three moments preserve the material force through its second derivative, so the [expansion calculation](../reach/MOMENTS.md) through fourth order applies. This exact energy adjustment preserves the early sign argument under the same local gravity choice. It gives no claim about the forcing cost in a free solution.

[Checks](check_fill.py) include rational bounds and a numerical null direction for the actual frequencies.
