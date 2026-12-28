# Can the delay in pressure be distinguished from the depth of the matter?

**Yes, for a shared single relaxation time and exact data.** Work in the [quiet cloud experiment](../../checkpoint_2026_12_27/quiet/THEORY.md) with an initially unperturbed cloud on a compact annulus inside $0<x<\pi/2$. We compare a cloud containing a nonzero amount of relaxing material to a matched, entirely soft cloud. Recovering a continuous material profile requires arbitrarily precise histories. The statements below concern the coefficient linear in both mass and wave amplitude.

- The first two calibrated front coefficients determine a weighted mass and the product of two material parameters.
- Two angular degrees, 20 and 48, determine both parameters separately from coefficients through relative order seven. With a third distinct degree, order four suffices.
- Once the parameters are known, **one even angular degree** $\ell\ge2$ determines the relaxing mass distribution from an exact early history. Odd orders in the calibrated response now supply a second sequence of moments.
- This pressure law dissipates compressional energy locally. Nevertheless, a layer has a growing mode at every degree used in the numerical tests. We derive the rate ordering below.

The data assumptions include a known incident wave for each degree, common geometry, a common mass distribution across degrees and a known observation map. No independent incident perturbation or incoming reflection is allowed during the measurement. See the [numerical experiment](NUMERICS.md) and [physical context](CONTEXT.md).

## One material variable

Set $x=\arctan r$, $R=r^2$, $f=1+R$, $c=1+w=1+R/(3f)$, $k=\ell(\ell+2)$, $m=k-3$ and $A=(k-6)/3$. Here $c$ takes the place of the earlier background factor $1+w$ called $a$. We reserve $a$ for the relaxation depth. Dots denote differentiation in coordinate time $T$ at fixed $r$.

In the [fluid stress and conservation equations](../../checkpoint_2026_12_18/medium/SCALAR.md#conservation-and-coupling-to-the-metric), $Z$ is the logarithmic compression of the three angular directions. Replace each $\sigma Z$ by $P$ with
$$
 P=Z-aU,\qquad \dot U=\lambda(Z-U),\qquad
 0<a\le1,\quad \lambda>0,\quad b=a\lambda .
$$
All perturbations including $U$ vanish in advance of the front. This specifies the angular pressure change $(\rho+p)P$ at fixed label and layer spacing. The radial pressure stays zero. The other linear stress components remain as before. The energy equation is unchanged and the two momentum equations use $P$ without derivatives. This is a linear constitutive extension. Energy dissipated by the new variable enters at quadratic order in the perturbation.

The pressure response begins with unit stiffness and relaxes to slope $1-a$ under held compression. Its local mechanical work, divided by $\rho+p$, obeys
$$
 P\dot Z=\frac{d}{dT}\left[\frac{1-a}{2}Z^2+
                     \frac a2(Z-U)^2\right]+a\lambda(Z-U)^2.
$$
This gives a nonnegative stored energy and dissipation for the angular compression channel. We choose the same $a,\lambda$ on all relaxing layers. Proper time there advances by $\sqrt f\,dT$ at leading order, so the local proper rate is $\lambda/\sqrt f$. A common proper rate would be a distinct inverse problem.

For large real Laplace parameter $s$ the multiplier is $\sigma(s)=1-b/(s+\lambda)$. This is a change to the dynamics of the layer itself. Applying a filter to the final recorded signal would miss the pressure feedback on $Z$.

## Which modes grow?

Consider one layer in a prescribed unperturbed metric. Define
$$
 B_\sigma=fc(r-3f\sigma/r),\qquad c_\sigma=3B_\sigma/r-kf\sigma/R,\qquad
 d_\sigma(q)=(q-A)(q-c_\sigma)-2mB_\sigma/r .
$$
The [displacement equations](../../checkpoint_2026_12_19/compression/SIGNAL.md#how-the-difference-drives-gravity) together with the equation for $U$ give characteristic polynomial $(s+\lambda)d_{\sigma(s)}(s^2)$. Put
$$
 H=(k+9fc)f/R,\qquad q_* = A-\frac{6mfc}{k+9fc}.
$$
Then
$$
 d_\sigma(q)=d_0(q)+\sigma H(q-q_*),\qquad
 d_0(q_*)=-\frac{4m^2 kfc}{(k+9fc)^2}<0 .
$$
Suppose $k>15+12R$, as holds for $0.40\le x\le1.30$ and degrees 20, 48 and 96. For any constant $0\le\sigma\le1$,
$$
 d_\sigma(0)=-kfc+\sigma kf(3fc-A)/R<0 .
$$
Thus each quadratic in $q$ has one positive root. It lies above $q_*$ and decreases strictly with $\sigma$, since the slope with respect to $q$ at this root is positive. Meanwhile $\sigma(s)$ increases strictly with real positive $s$. The increasing $s^2$ therefore crosses the decreasing positive root once and transversely. The growth exponent lies strictly between the instantaneous stiff and soft rates. **Increasing $\lambda$ at fixed $a$ makes the growth faster** because it lowers the stiffness at each fixed positive $s$.

There are no other roots in the closed right half-plane. Away from $s^2=q_*$ the characteristic equation reads
$$
 s^2+q_*-A-c_1-\frac{C}{s^2-q_*}=\frac{bH}{s+\lambda},
 \qquad C=-d_0(q_*)>0 .
$$
For $\Im s\ne0$ and $\Re s\ge0$, the imaginary part on the left is $2\Re s\,\Im s(1+C/|s^2-q_*|^2)$. The right side has imaginary part of strictly opposite sign to $\Im s$. Equality is impossible, and the excluded denominator zero is ruled out by $d_0(q_*)<0$. Zero itself fails the constant-term test above. The other four roots thus lie in the open left half-plane.

The short duration matters. For $x\le1.30$, $R<13$ by bounding $\cos(1.30)$ below with its degree-ten Taylor polynomial, which exceeds $1/\sqrt{14}$. At the three degrees $A\le3134$, $c_0\le55$ and $2mfc\le344850$, so
$$
 d_0(57^2)\ge115\cdot3194-344850>0 .
$$
The positive growth rate is therefore less than 57. Over a single local pulse duration $0.00016857444798801247$ in $T$, **a pure growing eigenmode** gains a factor below $1.0097$. This bounds neither the forced solution nor transient amplification of a combination of modes.

This instability already occurs in the dilute material equations. In fact, for fixed $r$ the positive roots in $q$ for both endpoint laws equal $k/3+O(1)$ as $k\to\infty$, directly from the quadratic after dividing by $k^2$ and scaling $q$ by $k$. The growing rate is unbounded over angular degrees. The calculation below uses finitely many degrees and the first short interval of propagation. It gives no stability theorem for matter coupled to gravity at finite mass.

## Front coefficients

Let $\alpha$ be the fraction of relaxing material at each radius and use the [same weight and Green function](../../checkpoint_2026_12_27/quiet/THEORY.md#which-coefficients-can-be-read) as before,
$$
 d\nu=f^2 c\,r^{-7}\alpha\,dM,\qquad
 g=2s/(n_--p),\qquad V=(k+3/4)f/R-f/4,\qquad S=A+3f-2R .
$$
Here $p,n_-$ are the right and left vacuum logarithmic derivatives. Write $q=s^2$, $t=1/s$ and $D_i=t^4d_i(s^2)$ for $i=0,1$. Primes are $x$ derivatives. Define the vacuum numerator
$$
 N=t^4\left[\big((q-S)^2-4R(q+V)\big)g-2r(q-S)g'+2Rg''\right].
$$
The Laplace-domain elimination at fixed $r$ is unchanged after inserting the new multiplier. In the old formula the contrast factor $1$ becomes $\sigma(s)$ and the denominator $d_1$ becomes $d_{\sigma(s)}$. Affinity in $\sigma$ gives a convenient expansion in **all** inverse powers,
$$
 \sum_{j\ge0}C_jt^j\ \sim\
 \frac{N[1+(\lambda-b)t]}
      {D_0[(1+\lambda t)D_1-bt(D_1-D_0)]}.                         \tag{1}
$$
The instantaneous stiff case has $b=0$. Agreement of the two limiting high-frequency stiffnesses implies that the relaxing-minus-stiff response for the same population starts one order later than the relaxing-minus-soft response, with relative coefficient $-b$.

Define $h_j=\int C_j\,d\nu$. The transmitted difference $\phi$ relative to the soft control has front coefficients
$$
 \phi\ \sim\ -\frac{km}{2}\sum_{j\ge0} h_j\, I^{5+j}\Phi ,
$$
where $I$ integrates from first arrival at fixed position before evaluation at the collar. $\Phi$ is the known common incident field. The [earlier front argument](../../checkpoint_2026_12_27/quiet/THEORY.md#which-coefficients-can-be-read) carries through because the extra first-order equation has smooth bounded coefficients on the compact annulus and the rational factor in (1) has a regular expansion at $t=0$. Use real $s$ above all growth rates at the degree considered. These are asymptotic expansions at any fixed finite order.

For a known incident front beginning with $\tau^n$ in elapsed time $\tau$, the $j$th term begins at $\tau^{n+5+j}$. Subtract known lower terms before extracting its coefficient. In particular $h_1/h_0$ is a ratio after this subtraction. The wall experiment requires the same calibrated causal receiver inversion as before. With $n=5$, relative order seven corresponds to order 17 at the collar or 18 in the expansion signal.

## Separating delay from profile

We have $h_0=\int d\nu>0$, $h_1=-b h_0$. If $h_0=0$ there is no relaxing mass to identify. If $b=0$ the delay cannot be recovered this way. Otherwise use normalized moments $\mu_i=\int R^i\,d\nu/h_0$ and write
$$
 P_j(k)=\begin{cases}
 h_j/h_0 & j\text{ even},\\
 -h_j/(bh_0)& j\text{ odd}.
 \end{cases}
$$
Set $M=\mu_{-1},\,U_1=\mu_1,\,E=\mu_{-2},\,D=\mu_2$. In this section $M$ denotes an inverse moment. The first nontrivial rows of (1) give
$$
 \begin{aligned}
 P_2 &= -(79U_1+95)/8-(75/8+3k/2)(1+M)+b\lambda,\\
 P_3 &= P_2-(k+9)(1+M)-12(1+U_1)+\lambda^2-b\lambda .
 \end{aligned}                                                    \tag{2}
$$
Use $[P]=(P(2400)-P(440))/1960$ for the slope between degrees 20 and 48. Then $[P_2]$ fixes $M$. If either $a$ or $\lambda$ is known, $b$ already determines the other.

**A short three-degree route.** At order four, $P_4$ is quadratic in $k$ with leading coefficient $15(1+2M+E)/8$. A third distinct angular degree therefore determines $E$. The slope
$$
 [P_4]=\frac{85563E+171433M+203U_1+86073}{16}
       -(1+M)(b^2+5b\lambda/2)
$$
together with $P_2$ now determines $\lambda$. Eliminating $U_1$ leaves coefficient $-b(395M+192)/158$, strictly negative. Finally $a=b/\lambda$.

**Two degrees alone.** Equation (2) gives at most two candidate rates. Suppose distinct candidates $\lambda_+,\lambda_-$ agree in all observed coefficients through order seven. Let $d=\lambda_+-\lambda_->0$ and use an overbar for a midpoint. Subtracting the two versions of (2) yields
$$
 \Delta U_1=8bd/79,\qquad 2\bar\lambda=175b/79,\qquad
 d\le17b/79 ,
$$
where the last inequality follows from both rates being at least $b$. For a row $P$, write $\mathcal D P=(P_+-P_-)/(bd)$, with the appropriate candidate moments included. Every observed row must have zero difference.

The following elimination uses rational arithmetic. The [exact check](check_relaxation.py) generates the coefficients directly from (1) using the vacuum recursion $g^2=1+t^2(gg''/2-(g')^2/4-Vg^2)$. It performs these steps and verifies the strict rational bounds below. The finite calculation is part of the argument.

1. Solve $\mathcal D[P_4]=0$ for $\Delta E/(bd)$. The equation $\mathcal D[P_5]=0$ then forces $M=4208907/11488909$.
2. Solve $\mathcal D P_4(440)=0$ for $\Delta D/(bd)$. Substitution in $\mathcal D P_5(440)=0$ gives
$$
 b^2=\frac{5400805375}{7698382}\bar U_1
      -\frac{6241}{289}d^2
      +\frac{2846399759662396226}{44223005122619}
 <702\bar U_1-21d^2+64365 .
$$
3. In $[P_6]$ and $[P_7]$ the coefficients of $\mu_3$ vanish. The respective coefficients of $\mu_{-3}$ are $-3952907037/256$ and $-11878709011/256$. Eliminate this moment and substitute the results above. The remaining rational expression satisfies
$$
 \mathcal D\left([P_6]-\frac{3952907037}{11878709011}[P_7]\right)
 < -3372\bar E-19\bar U_1+\frac{38}{100}d^2-3573 .
$$
Since $d^2\le (17/79)^2 b^2 < b^2/21$, step 2 gives $42d^2<702\bar U_1+64365$. Thus the last displayed expression is strictly negative for positive moments, a contradiction. The two rates must agree.

## Why one calibrated degree then suffices

Fix the recovered $a,\lambda$ and one **even** degree $\ell\ge2$. At orders $2j$ and $2j+1$ the normalized rows contain just moments of indices $-j$ through $j$. To see this, let $F=N/(D_0D_1)$ and $J=(D_1-D_0)/D_1$. The multiplier on $F$ in (1) is
$$
 1-\frac{bt(1-J)}{1+t(\lambda-bJ)}.
$$
Each coefficient of $t^{2i}$ in $F$ or $J$ is a Laurent polynomial of degree range $[-i,i]$ in $R$, by the earlier [vacuum and layer recurrences](../../checkpoint_2026_12_27/quiet/THEORY.md#extreme-powers-of-the-green-function). Higher terms from the geometric expansion cost extra powers of $t$ without increasing the degree range. Consequently at $j\ge1$ the two extreme coefficients in $P_{2j}$ come from $F$ alone. For $P_{2j+1}$ they come from $F(1-J)=F D_0/D_1$.

Let $u_j,v_j$ denote the upper and lower extremes for the even row, and $\tilde u_j,\tilde v_j$ for the normalized odd row. Encode the sequences as formal generating functions in $z$. Put $K=(\ell+1)^2+8$. The upper and lower extremes of $D_0/D_1$ are respectively $(1-4z)/(1+8z)$ and $1/(1+Kz)$, by taking $z=Rt^2$ at the upper end or $z=t^2/R$ at the lower end. Hence
$$
 \tilde u_j-u_j=-12\sum_{i=0}^{j-1}(-8)^i u_{j-1-i},\qquad
 \tilde v_j-v_j=-K\sum_{i=0}^{j-1}(-K)^i v_{j-1-i}.
$$
Both $8^j j!\,u_j$ and $8^j j!\,v_j$ are odd integers. Indeed the [earlier recurrences](../../checkpoint_2026_12_27/quiet/THEORY.md#top-coefficient) start at one. After scaling, the vacuum term multiplies the preceding scaled vacuum coefficient by $(2j-1)((2j-1)^2-4n^2)$ for $n=0,\ell+1$ respectively, always odd. Every remaining lower-order term carries a factor of eight.

Subtract the even row from the normalized odd row. Scale the even row by $8^j j!$ and the new row by $8^{j-1}(j-1)!$. The two extreme columns reduce modulo two to
$$
 \begin{pmatrix}1&1\\0&1\end{pmatrix}
$$
because $K$ is odd. The determinant cannot vanish. Inductively the paired rows give $\mu_{\pm j}$ after all lower moments have been subtracted. Polynomials are dense on the compact interval of $R$, so the moments determine $d\nu$ and hence $\alpha\,dM$ uniquely. This proof does not decide whether odd degrees alone suffice.

This uniqueness has sharp qualifications. Normalizing the odd rows divides by $b$ and the higher rows require increasingly high derivatives. The [oscillatory counterexample](../../checkpoint_2026_12_27/quiet/THEORY.md#why-this-is-a-uniqueness-test-only) still applies because the extra material equation preserves continuity of the short-time response kernels. Inferring arbitrary profiles remains unstable. Radially varying rates, a mixture of relaxation laws, an uncertain source or errors in the soft control require a new analysis.
