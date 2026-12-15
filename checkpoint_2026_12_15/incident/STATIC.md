# A rational bound for the regular static interior

For a single scalar gravitational harmonic of degree $\ell\ge2$ in pure five-dimensional anti-de Sitter space, let $r=\tan\chi$, $f=1+r^2$ and $a=(\ell+2)/2$. Here $a$ is a hypergeometric parameter. We need the logarithmic slope with respect to $\chi$ at a prescribed radius. The regular static solution, up to scale, is
$$
 u(r)=r^{2a-1/2}\,{}_2F_1(a,a;2a;-r^2),\qquad
 \lambda(r)=\partial_\chi\log u=f\,\partial_r\log u .
$$
See the [literature comparison](SOURCES.md) for the mode and normalization. The following calculation brackets $\lambda$ without evaluating a special function.

## A positive integral and a backward recurrence

Euler's integral represents the hypergeometric factor by the integral of
$[x(1-x)]^{a-1}(1+r^2x)^{-a}$ for $0<x<1$, divided by the beta function $B(a,a)$. To verify this representation for $r<1$, expand the last factor by the binomial series and integrate each term against the beta weight. The integral then continues the solution along all $r>0$. The mode is strictly positive. Normalize this weight to a probability distribution. Differentiating in $r$ at fixed $x$ gives
$$
 \lambda=\frac f r \left(2a\,\mathbb E[(1+r^2x)^{-1}]-\frac12\right).
$$
Set $b=\log\sqrt f$, $c=\cosh b$ and $v=\log(1+r^2x)-b$. Since $x(1-x)/(1+r^2x)=2\sqrt f(c-\cosh v)/r^4$, the transformed weight is proportional to $(c-\cosh v)^{a-1}$ on $[-b,b]$. It is even, so the expectation equals $\mathbb E[\cosh v]/\sqrt f$. In particular $\lambda>0$ for $1<f\le25$ since $2a/\sqrt f\ge4/5$ there.

Define
$$
 I_j=\int_{-b}^b(c-\cosh v)^j\,dv,\qquad
 s_j=\frac{I_j}{\sqrt f\,I_{j-1}},\qquad
 d=\frac{f+1}{2f},\quad h=\frac{f-1}{2f}.
$$
The derivative of $\sinh v\,(c-\cosh v)^j$ integrates to zero for $j\ge a$. Expanding $\sinh^2 v=\cosh^2 v-1$ gives
$$
 (2j+1)cI_j=j(c^2-1)I_{j-1}+(j+1)I_{j+1}.
$$
Consequently the required quantities can be evaluated with rational operations when $r$ is rational, including for odd $\ell$.
$$
 \boxed{s_j=\frac{jh^2}{(2j+1)d-(j+1)s_{j+1}},\qquad
 \lambda=\frac f r \left(2a(d-s_a)-\frac12\right).}
$$

For $1<f\le25$, start at $j=a+N$ with $0\le s_j\le d-1/5$. This follows from $0\le c-\cosh v\le c-1$. Each backward step maps this interval into itself since the denominator is at least $jd+(j+1)/5$ and $h^2=d^2-1/f\le d^2-1/25$. The map is increasing with derivative bounded above by
$$
 (1+1/j)\,[h/(d+1/5)]^2\le (3/2)(2/3)^2=2/3 .
$$
The endpoints converge geometrically. Reverse their order in the final affine expression for $\lambda$.

## Numerical comparison

Replacing $x$ by $1-x$ in Euler’s integral gives Pfaff’s transformation, hence $u=(\sin\chi)^{\ell+3/2}\sqrt{\cos\chi}\,{}_2F_1(a,a;2a;z)$ with $z=\sin^2\chi$. Since $dz/d\chi=2r/f$, the alternative expression is
$$
 \lambda=\frac{\ell+3/2}{r}-\frac r2
   +\frac{ar}{f}\frac{{}_2F_1(a+1,a+1;2a+1;z)}{{}_2F_1(a,a;2a;z)}.
$$

The [checker](check_static.py) uses 60 backward steps at three radii and all degrees 2 through 48. The largest of the 141 rational interval widths was below $4.6\times10^{-21}$. Here are selected slopes rounded to eight decimal places.

| Radius | Degree 2 | Degree 3 | Degree 20 | Degree 48 |
|---|---:|---:|---:|---:|
| 4.65 | 2.79198869 | 3.86813453 | 21.48434000 | 50.17865475 |
| 4.67 | 2.78819343 | 3.86447894 | 21.47897471 | 50.16830808 |
| 4.70 | 2.78251108 | 3.85901102 | 21.47102418 | 50.15301518 |

At these twelve points direct differentiation of the negative-argument formula with 70-digit arithmetic fell inside the intervals. Across the 141 tests the largest observed relative difference using the positive-argument formula in SciPy was $2.39\times10^{-7}$, at degree 48 and radius 4.67. The rational bounds avoid that loss of precision. They concern the pure vacuum interior alone. A nonzero bulk mass changes the radial equation.
