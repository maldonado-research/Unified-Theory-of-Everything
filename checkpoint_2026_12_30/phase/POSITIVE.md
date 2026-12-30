# A uniform positivity certificate

For the [compact construction](SPHERE.md) set $a=6/5$. We show $|\sum_l J^l\delta g_l|<6g_0^{(0)}$ on all perturbed orbits using rational arithmetic. Thus even at $|\alpha|=1/8$ the distribution stays above a quarter of its base value. The estimate is deliberately conservative.

## Derivatives in the occupied region

On $1\le X\le a$, write $p=P_0(a)$, $\rho_*=\rho_0(a)$ and $d_*=\rho_*/6+p/2$. Equation (3) gives
$$
 F^{-1}\le a^2,\quad D\ge\rho_*/6,\quad X_y\ge d_*,\quad
 y\le6(X-1)/\rho_*\le y_{\max}=99/32 .
$$
For $q\le a$ this bounds $J$ by $y(q/X-1)\le 3(q-1)^2/(2\rho_*)$.

The following recursion gives upper bounds for the absolute Taylor coefficients (absolute derivatives divided by factorials) about **any** point of the interval. Use formal nonnegative series through order four. Every product is the ordinary coefficient convolution. Write $z$ for a local increment. On $1\le x\le a$, pressure and density are bounded coefficient by coefficient by
$$
 \mathcal P(z)=\frac{(1+z)^4}{11(1-z)^2},\qquad
 \mathcal R(z)=3\mathcal P(z)+\frac{8(1+z)^3}{11(1-z)} .
$$
These bounds follow directly from $0\le2-x\le1$ and $1/x\le1$.

Let $U$ majorize the increments of $X(y)$, with $U_0=0$. For orders $j=0,\ldots,3$ proceed in the following order, where brackets extract coefficients.
* The bound for $D$ is $D_j=[z^j]\mathcal R(U)/(2(3+2j))$ from the integral in (3), including the $t^{2j}$ from the scaled argument.
* For $j>0$ use $F_j=2(y_{\max}D_j+D_{j-1})$. Bound the reciprocal by $I_0=a^2$, $I_j=a^2\sum_{i=1}^j F_i I_{j-i}$.
* Now $U_{j+1}=[z^j](a+U)(D+\mathcal P(U)/2)I/(j+1)$.

For the inverse increments use $V_0=0,V_1=1/d_*$ and
$V_j=[z^j](U(V)-U_1V)/d_*$ for $2\le j\le4$. This is the coefficient equation for $X(Y(x))=x$, isolating the term $X_y Y^{(j)}/j!$ and bounding every other product. The quotient $Y(x)/x$ is majorized by $Z=(y_{\max}+V)/(1-z)$.

## Bounding the Abel inverses

For $l=0,1,2$ the functions $11x^{l+2}\delta P_l(x)$ equal $(a-x)^8$ times $(Y/x)^2,-2Y/x,1$ respectively. Bound those three factors by $T_l=Z^2,2Z,1$. Put $d=l+3$, $j=8-d+i$ with $0\le i\le d$, and $m=j-1+2l$. For $l=2$ only $i=0$ contributes. Dividing (5) by the base coefficient gives
$$
 \frac{J^l|\delta g_l|}{g_0^{(0)}}
 \le \left(\frac{3}{2\rho_*}\right)^l
 \sum_i {d\choose i}\,i![z^i]T_l\,
 \frac{8!\,\Gamma(5/2)}{4!\,l!\,\Gamma(j+3/2)}
 (a-1)^m\frac{(j-1)^{j-1}(2l)^{2l}}{m^m} .
$$
Use $0^0=1$. To obtain the bound, apply the product rule, integrate $(a-t)^j/\sqrt{t-q}$ by the beta integral and use $c_l\Gamma(l+5/2)=\pi\Gamma(3/2)l!$. The factor $(a-q)^{j+1/2}/(2-q)^{3/2}$ is at most $(a-q)^{j-1}$. Maximize the product of this last bound and $(q-1)^{2l}$ over $1\le q\le a$. All gamma ratios reduce to rational products.

[Exact evaluation](check_positive.py) bounds the three terms separately by $3.914,\ 1.956,\ 0.0021$. Their sum is strictly less than six. Above $a$ there is no change. The guarantee uses no numerical interpolation of $X$ or its derivatives.
