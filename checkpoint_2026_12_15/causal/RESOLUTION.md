# What can a finite set of angular measurements tell us about contraction?

Two questions have different answers. A small enough change in the mean expansion guarantees that **some open region** misses the bounce in the example below. Even exact readings of finitely many angular averages through cubic order can leave **the pole itself** undecided.

## The quantity being tested

Use the [one-pattern experiment](../reach/MARKER.md), including its choice of initial contraction. Write $s=-C_p>0$, $\mu=s/2$, $x=\cos\chi$, $Y_2=(4x^2-1)/3$ and $a=a_*$ for the limiting radius. Allow [initial tides](../reach/TIDES.md) given by a fixed analytic symmetric trace-free tensor $A$ on that sphere. Use the same mixed tensor as the initial radius varies. These data are free locally. We do not prescribe an incoming history.

Let $D$ be the initial spatial derivative at the limiting radius and let brackets denote the initial volume average. For bounded $z$ and proper time $\tau=\delta+z\delta^{3/2}$ the material expansion divided by three satisfies
$$
 \frac{\Theta}{\delta^3}\longrightarrow P_A-\frac{\kappa z^2}{2},
 \qquad P_A=\mu-sY_2-\frac{D_iD_j A^{ij}+|A|^2}{18}.
 \tag{1}
$$
The two total rates in that experiment have the same limit with $P_A$ replaced by
$$
 \langle P_A\rangle=\mu-L,\qquad L=\langle |A|^2\rangle/18.
$$
Indeed the tides change no lower Taylor coefficients and add precisely the last term in (1) to the cubic coefficient. The Ricci contraction vanishes by tracelessness and roundness. On this initial slice the material acceleration and its first derivative vanish, so the rest and synchronized volume elements agree through this order in the rates. Averaging the cubic term uses the initial measure since all lower rate coefficients are spatially constant. The local analytic construction controls the remainder for a **fixed** tensor on the compact sphere. No uniform time of validity over high frequencies is used.

For $L<\mu$ the two totals have a minimum followed by a maximum at limiting $z=\mp\sqrt{2(\mu-L)/\kappa}$. If $P_A<0$ at a point, a neighborhood keeps shrinking throughout that interval for small enough $\delta$. These statements follow from the simple total zeros and strict local sign in (1).

## A guaranteed region using a single weighted average

Choose a nonnegative response $w=128 x^8/7$, with $\langle w\rangle=1$. Write $H=(D^2 w)_{\rm TF}$ for its trace-free Hessian. On the three-sphere
$$
 \langle wY_2\rangle=2/3,\qquad D_w=\langle |H|^2\rangle=3520/(3a^4),\qquad
 \frac{\langle w|H|^2\rangle}{D_w}=\frac{323}{77}.
$$
These follow from $\langle x^{2k}\rangle=\binom{2k}k/(4^k(k+1))$ and $|H|^2=2(1-x^2)^2(w'')^2/(3a^4)$. Twice integrating by parts gives
$$
 \langle wP_A\rangle=-s/6-\frac{\langle H:A+w|A|^2\rangle}{18}
 \le -s/6+\sqrt{D_w L/18}.
$$
Thus a sufficient condition for an open region to miss the bounce while the totals grow is
$$
 \boxed{L<\min(\mu,L_0),\qquad L_0=3a^4s^2/7040.}
$$
The weight favors both poles but has support across the sphere. The test does not locate that region. In the [one percent marker example](../reach/SERIES.md) $L_0$ is about $2.55\times10^{-9}$ in model units. This is a loss in the **mean cubic rate coefficient** relative to known initial data. It is neither a fractional change in volume nor a gravitational wave energy.

### Sharp threshold for this detector

For $\lambda>0$ complete the square to obtain
$$
 \langle wP_A\rangle+s/6
 =\lambda L+\frac1{72}\left\langle\frac{|H|^2}{w+\lambda}\right\rangle
 -\frac1{18}\left\langle(w+\lambda)\left|A+\frac{H}{2(w+\lambda)}\right|^2\right\rangle.
$$
At a specified $L>0$ choose the unique $\lambda$ satisfying
$$
 L=\frac1{72}\left\langle\frac{|H|^2}{(w+\lambda)^2}\right\rangle .
$$
The right side decreases continuously from infinity to zero. In the zero limit of $\lambda$ the integrand grows as $|x|^{-4}$ near the equator. The analytic tensor $-H/[2(w+\lambda)]$ attains the maximum, even allowing non-axial competitors. The maximum is continuous and strictly increasing with $L$ because the supporting affine bounds are attained with positive slope at every finite $L>0$.

For $4.4<a<4.5$, $0<s\le 1.3\times10^{-4}$, the smallest loss giving $\langle wP_A\rangle=0$ lies between $L_0$ and $1.002 L_0$. To see the upper bound, take $A=-\sqrt{18L/D_w}\,H$ at $L=1.002 L_0$. The weighted result is $(\sqrt{1.002}-1)s/6-(323/77)L>0$. The [checker](check_resolution.py) verifies the constants. This is the cost of changing **one weighted sign**. [Suppressing a whole angular pattern](../reach/COST.md) is a different optimization. A positive reading here still allows contraction elsewhere.

## Why arbitrarily many fixed bins can miss the pole

Consider any fixed finite list of angular measurements $\int P_A\,d\nu_i$ with finite signed measures giving the north pole zero mass. This includes averages over sharp bins, finitely many harmonic coefficients and point samples elsewhere. **There are two analytic tensors giving identical readings and the same arbitrarily small positive mean loss, yet opposite signs at the pole.** They have the same initial material and metric, and the tidal tensors themselves vanish at the pole.

For $j\ge1$ let $J_j=(Y_{2j}+Y_{2j+1})/2$ in the normalized [harmonics](../reach/TIDES.md). Each $J_j$ equals one at the north pole, vanishes at the south pole and tends to zero everywhere else. Since $|J_j|\le1$, the finite measurement vectors $v_j=(\int J_j\,d\nu_i)_i$ tend to zero. Choose finitely many $v_{j_k}$ forming a basis of their span, possibly empty. Writing $v_j=\sum_k b_{jk}v_{j_k}$ gives $b_{jk}\to0$. Consequently
$$
 F_j=J_j-\sum_k b_{jk}J_{j_k}
$$
has exactly zero readings and $F_j(1)\to1$.

Define a linear inverse on this span of harmonics by
$$
 T Y_\ell=\frac{27a^4}{q(q-3)}(D^2Y_\ell)_{\rm TF},\qquad
 q=\ell(\ell+2),\qquad \ell\ge2 .
$$
Then $D_iD_j(TY_\ell)^{ij}=18Y_\ell$. By the harmonic derivative bounds in the tidal calculation $\|TY_\ell\|_\infty=O(\ell^{-2})$. Rotational invariance forces the traceless tensor to vanish at the pole. Thus $A_\pm=\pm s T F_j$ tend uniformly to zero. The squared term in (1) agrees pointwise and the linear difference integrates to zero in every detector. At the pole
$$
 P_{A_\pm}(1)=-s/2\mp s F_j(1).
$$
Choose a sufficiently large **fixed** $j$ and then take $\delta$ small. Both totals grow at the comparison time while only one pole grows. The detector equalities apply to the limiting profiles and to the Taylor coefficients through cubic order on the common initial slice. At nearby radii the double divergence has the same overall radius factor for every term. Equality of the finite-time records at higher orders is unproved. A bound on tidal derivatives, an actual retarded gravitational history or direct pole data could remove this ambiguity.

**An explicit pair.** Take
$$
 F=J_{13}-\frac{11}{26}J_5-\frac1{54}J_6,\qquad A_\pm=\pm sTF .
$$
The two rate profiles match in all harmonics through degree eight, in the $x^8$ detector above and at $x=-1,0,1/2$. In particular the detector can establish some continued contraction in both cases. Yet $F(1)=196/351>1/2$. At the north pole one limiting peak is $-(1/2+196/351)s$ and the other is $(196/351-1/2)s>0$. By orthogonality the mean losses are both about $6.96\times10^{-12}$ for the one percent example. This small number by itself cannot certify the direction at the pole.

## The exact effect of an angular cutoff

An upper limit on tidal frequencies changes the pole test substantially. Suppose the scalar $D_iD_j A^{ij}$ contains no degree above $J\ge2$. This leaves the other components of the tensor unrestricted. Define
$$
 K_J=\sum_{\ell=2}^J(\ell+1)^2 Y_\ell,\qquad
 D_J=\sum_{\ell=2}^J\frac{q(q-3)(\ell+1)^2}{27a^4}
 =\frac{J(J-1)(J+1)(J+2)(J+3)(J+4)(2J+3)}{378a^4}.
$$
Here $q=\ell(\ell+2)$ in the sum. At fixed mean loss,
$$
 \boxed{\max_A P_A(1)=-s/2+\sqrt{D_J L},\qquad
 L_{\rm pole}(J)=\frac{s^2}{4D_J}.}
$$
Below $L_{\rm pole}$ the north pole necessarily continues shrinking. Above it, both signs are possible. Overall growth at the comparison time also requires $L<\mu$.

For the proof, $D_iD_j A^{ij}$ has vanishing projections at degrees zero and one because those harmonics have vanishing trace-free Hessian. Averaging about the polar axis preserves the value at the pole and leaves only the zonal functions with $\langle Y_\ell^2\rangle=1/(\ell+1)^2$. Thus the value of the double divergence there equals its inner product with $K_J$. Write $H_J=(D^2 K_J)_{\rm TF}$. Integrating twice, the most favorable linear change is bounded by
$$
 -\langle H_J:A\rangle/18\le\sqrt{D_J L},\qquad
 \langle |H_J|^2\rangle/18=D_J
$$
by orthogonality and the harmonic identity used above. The quadratic change at the pole is nonpositive. Taking $A=-\sqrt{L/D_J}\,H_J$ attains equality in both bounds since $H_J$ vanishes there. Reversing this tensor gives the other sign for the linear change. The same proof works with any nonempty subset of the degrees in the sums.

For the same one percent example the approximate thresholds are

| Maximum degree $J$ | 2 | 4 | 8 | 16 |
|---|---:|---:|---:|---:|
| $L_{\rm pole}$ | $1.12\times10^{-7}$ | $2.55\times10^{-9}$ | $4.47\times10^{-11}$ | $5.79\times10^{-13}$ |

At $J=4$ the pole threshold equals the simple bound $L_0$ for the weighted sign. In general $L_{\rm pole}\sim189a^4s^2/(4J^7)$. Using all the degrees is more efficient than putting the entire correction into the last degree, which costs order $J^{-6}$.

A related test allows a soft frequency penalty. Let $A_\ell$ be the orthogonal projection onto the trace-free Hessians of degree $\ell$, with the remaining tensor component orthogonal to all scalar Hessians. If one knows
$$
 L_\sigma=\sum_{\ell\ge2}(1+q)^\sigma\langle |A_\ell|^2\rangle/18,
$$
the same Cauchy inequality uses $L_\sigma$ and replaces $D_J$ by the infinite sum with each term divided by $(1+q)^\sigma$. The sum converges exactly for $\sigma>7/2$, since the terms scale as $\ell^{6-2\sigma}$. The bound is sharp as a supremum by taking finite weighted versions of $H_J$, multiplying the term at each degree by $(1+q)^{-\sigma}$ and rescaling to the budget. For $\sigma\le7/2$ these finite tensors allow arbitrarily large positive changes at the pole for any positive budget. This concerns only the scalar tidal projection and an upper bound on the pole rate. A physical calculation must justify any proposed cutoff or smoothness budget.

## A test with incomplete observations

Suppose we know the local profile $P_A$ only through harmonic degree $n$, with $2\le n\le J$. Form $p_n$, the value of this truncated profile at the north pole. Without assuming any cutoff on $|A|^2$,
$$
 P_A(1)\le p_n+\sqrt{(D_J-D_n)L}
 +\frac{(n+1)(n+2)(2n+3)}6 L .
$$
Indeed the omitted linear term uses only the Hessian of $K_J-K_n$. Dropping the nonpositive quadratic term at the pole costs at most the projection of $|A|^2/18$ there, bounded in magnitude by the maximum norm of the projection kernel times $L$. That kernel adds $1+4Y_1$ to $K_n$ and is bounded by $\sum_{j=0}^n(j+1)^2$. Any known absolute error in $p_n$ can be added to the right side. A strictly negative bound certifies continued contraction there. Increasing $n$ reduces the unknown linear term but can enlarge the error allowance from the squared tide.

The [HDblast comparison](RELATED.md) explains why the detector question matters. The argument here relies on angular harmonics of the shell.
