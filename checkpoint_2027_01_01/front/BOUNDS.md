# What four calibrated probes can bound

At a single radius, two particle populations can give the same density, isotropic pressure and first four odd-probe readings while differing by more than 14% in the zeroth moment relative to the smaller value. Here are exact examples, bounds usable with four moments, and a distinction between finitely many tests and the whole sequence.

These are local statements. A positive distribution of velocities at one point need not extend to a stationary distribution on the same global spacetime. In particular, the ring examples below are measures in momentum space. They test the information content of the readouts, without assuming a classical evolution for singular data.

## What the measurements count

Put $v=p_r/W$, $t=v^2$, $u=p_\perp^2/W^2$ and let $dD=fW\,d^3p$ denote local energy. Use both signs of the radial speed equally and uniform tangential angle. For massive particles $t+u<1$. Then

$$
 \rho=\int dD,\qquad P_r=\int t\,dD,\qquad
 2P_t=\int u\,dD,\qquad m_j=\int t^j u^2\,dD=\int t^j\,d\nu(t).
$$

Here $P_t$ is one tangential pressure and $\nu$ is the image of $u^2dD$ under $t$. Equivalently $\nu$ is the image of the even velocity measure $\mu$ under $v\mapsto v^2$. The front coefficient after calibration uses $b(v)$. With $b_j=v^{2j-1}(1+v)$, $j\ge1$, its even part is $t^j$ while $(1-v)b_j$ is odd at preparation. These probes give $m_j$. The additional choice $b=1$ gives $m_0$ and can change the initial angular stress.

## Four numbers and two extremal measures

Suppose $0\le t\le B<1$. Write $a_j=\int t^j d\sigma$ for $j=0,1,2,3$. Choose $\sigma=\nu$ if $m_0,\ldots,m_3$ are given or $\sigma=t\nu$ if $m_1,\ldots,m_4$ are given. Assume a positive measure with at least three distinct support points. For a function $F$ with $F^{(4)}\ge0$ on $[0,B]$,

$$
 G[F]\ \le\ \int F\,d\sigma\ \le\ L[F].
$$

* For the Gauss rule $G$, solve $a_2-Aa_1+Da_0=a_3-Aa_2+Da_1=0$ for $A,D$. Use the two roots $l<h$ of $t^2-At+D$ as nodes. Match $a_0,a_1$ for the weights.
* For the Lobatto rule $L$, use $0,c,B$ where $c=(Ba_2-a_3)/(Ba_1-a_2)$. Match $a_0,a_1,a_2$ for the weights.

The first polynomial is orthogonal to $1,t$. It has two interior sign changes, since otherwise multiplication by a constant or linear factor would give a nonzero integral of one sign. The second rule has $0<c<B$ because $c$ is the mean under $t(B-t)d\sigma$. Its node polynomial $t(t-c)(t-B)$ integrates to zero. Polynomial division now gives exactness through cubics for both rules. For $G$ integrate the squared linear cardinal functions to see that both weights are positive. For $L$ use $(B-t)(t-c)^2$, $t(B-t)$ and $t(t-c)^2$, each normalized to one at its own node. These also prove nonnegativity.

The Hermite cubic matching value and slope at $l,h$ has error $F$ minus cubic of the sign of $(t-l)^2(t-h)^2$. Matching values at $0,c,B$ and slope at $c$ instead gives the sign of $t(t-c)^2(t-B)$. This proves both inequalities by integration. They are sharp for unrestricted positive $\sigma$ on the stated interval, since the two quadratures themselves match all four data. Extra restrictions matter. In particular $\sigma=t\nu$ cannot have a positive atom at zero, so that upper quadrature may be inadmissible. These are classical quadrature arguments. See [the literature comparison](CONTEXT.md).

For $\sigma=\nu$ take $F=t^4$ to bound the next probe. A second choice,

$$
 F_z(t)=\frac{1+zt}{(1-zt)^2}=\sum_{j\ge0}(2j+1)z^jt^j,\qquad 0\le z<1,
$$

bounds the reduced transverse response after averaging $(1-\lambda v)^{-2}$ over the signs of $v$, with $z=\lambda^2$. The series gives $F_z^{(4)}\ge0$. The full kinetic term includes $1-z$ and vanishes in the null limit. This second application concerns a prescribed local oscillation.

For $\sigma=t\nu$, the four odd probes alone constrain the missing mass. If $\rho>0$,

$$
 \boxed{\max\left\{\frac{(2P_t)^2}{\rho},\ G[1/t]\right\}
 \le m_0\le 2P_t-G[1/(1-t)].}
$$

Cauchy–Schwarz gives the first lower bound. For the second, apply the Gauss bound to $1/(t+\epsilon)$ and let $\epsilon\downarrow0$. The limiting integral counts $\nu$ away from zero. For the upper bound,

$$
 m_0+\int\frac{d\sigma}{1-t}=\int\frac{u^2}{1-t}\,dD\le\int u\,dD
$$

by the speed constraint, and the reciprocal again has positive fourth derivative. This interval need not be optimal after imposing all the stress data.

## Two laws transferred from a reflection calculation

Take the two three-direction probabilities from [HDblast, laws C and D](https://github.com/maldonado-research/HDblast/blob/f2413d8db0edf69293e858c665d1fddb9c0556a3/research/HDBLAST_CROSSING_20261230/inverse.md). Their variable $x$ is a speed in that separate model. Here it only generates nodes. The middle probability is the remainder.

| Law | Low $x$ | Middle $x$ | High $x$ | Low probability | High probability |
|---|---:|---:|---:|---:|---:|
| C | $1/10$ | $493/755$ | $1$ | $77/10020$ | $1025/1572$ |
| D | $1/4$ | $139/173$ | $1$ | $35/766$ | $67/136$ |

Set $B=3/8$, $t_i=Bx_i$, $w_i=P_i/[Zx_i(1+x_i)]$ with $Z=1775/2496$. Both probability measures $Q=\sum_i w_i\delta_{t_i}$ have the same first four moments

$$
 (a_0,a_1,a_2,a_3)=(1,807/2840,10359/113600,27891/908800).
$$

**With the zeroth measurement.** Give each ring energy $w_i$ and put $u=2a_1$ throughout. Then $\rho=1$, $P_r=P_t=a_1$, $B+u<1$ and $\nu=u^2Q$. The table divides out $u^2$. Both extremal rules also give valid local populations with exactly this same stress.

| Distribution | $m_4/m_0$ | $\int F_{1/2}\,d\nu/m_0$ |
|---|---:|---:|
| Gauss, nodes $9/80,69/200$ | 0.01050139 | 1.57453614 |
| D | 0.01055793 | 1.57460804 |
| C | 0.01065995 | 1.57472322 |
| Lobatto, interior node $177/776$ | 0.01070909 | 1.57477295 |

**Four odd probes only.** Now set $K=1/10$. Give these same nodes energies $Kw_i/t_i$ and $u=1/3$. Their total energy $M$ is about $0.5653$ in C and $0.4604$ in D. Put the remaining $1-M$ at $t=0$ with $u=(2K-M/3)/(1-M)$. All speeds are subluminal. Both laws have $\rho=1$, $P_r=P_t=K$ and $\sigma=t\nu=Q/90$. Thus $m_1,\ldots,m_4$ agree, while

$$
 m_0^{\rm C}=\frac{648293}{10271565}\simeq0.0631153,\qquad
 m_0^{\rm D}=\frac{4957787}{89868915}\simeq0.0551669.
$$

Using $G/90$ in the boxed interval gives approximately $[0.0496246,0.1841995]$.

## Smooth populations and the limit of many probes

The ambiguity for **any finite number** $n\ge1$ of consecutive odd probes persists for smooth local data. Choose smooth nonnegative probability densities $g(t),h(u)$ supported in small intervals around $1/8,1/4$ with these means, strictly inside the massive triangle. Let $P$ be the monic degree-$n$ orthogonal polynomial for $t g(t)\,dt$ and $H$ the monic quadratic for $h(u)\,du$. Use the two energy densities

$$
 g(t)h(u)\,[1\pm\epsilon P(t)H(u)]\,dt\,du.
$$

They are positive wherever the base is positive for small $\epsilon$. The change integrates to zero against $1,t,u$ by orthogonality of $H$. Thus the stress is isotropic and unchanged. The speed moments $m_1,\dots,m_n$ agree by orthogonality of $P$. Yet $\int H u^2 h=\int H^2 h>0$ and $\int Pg\ne0$, since otherwise $P$ would be orthogonal under $g$ to every polynomial through degree $n$, including itself. Hence $m_0$ differs. The map back to momentum density is smooth on these supports away from the axes with the radial signs and tangential angles distributed as above.

**All positive orders** give $\nu((0,B])$ as the limit of $\int[1-(1-t)^n]d\nu$ by bounded convergence. They determine $\nu$ away from zero by polynomial density applied to $t\nu$. Smooth distributions have no atom at zero. For measures, even the full sequence and stress may miss such an atom. Use a common ring $(t,u)=(1/4,1/8)$ of energy $2/5$. For the rest take $t=0$ and either $u=1/4$ throughout or an equal split at $u=1/8,3/8$. Both give $\rho=1$, $P_r=P_t=1/10$ and $m_j=4^{-j}/160$ for every $j\ge1$. Their $m_0$ values are $7/160$ and $17/320$.

[Exact fraction checks](check_rings.py) reproduce the discrete examples. Finite precision can make the moment equations ill-conditioned, particularly near a singular moment matrix. No noise tolerance or global reconstruction follows from these local bounds.
