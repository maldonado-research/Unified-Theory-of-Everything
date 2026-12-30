# A second example with a closed-form metric

The same construction works on the relativistic Plummer sphere, also called the Buchdahl model. This puts the test directly in the $n=2$ geometry of [Gauy and Ramos-Caro, Eqs. (2) and (37)](https://arxiv.org/pdf/1707.08666v1), with their scale radius one and central potential parameter $2/21$. Here the matter extends to infinity, the total mass is finite and the escape energy is exactly the support endpoint. The [first example](SPHERE.md) has a finite surface.

## Geometry and isotropic background

Use $8\pi G=c=1$ with unit rest mass, $b=1/21$, and isotropic radial coordinate $\sigma$. Write
$$
 u=\frac{b}{\sqrt{1+\sigma^2}},\qquad
 w=\frac{1-u}{1+u},\qquad
 ds^2=-w^2dt^2+(1+u)^4(d\sigma^2+\sigma^2d\Omega_2^2).
$$
The center is regular and the lapse tends to one at infinity. The areal radius $r=\sigma(1+u)^2$ increases strictly since
$A=(dr/d\sigma)/(1+u)^2=1-2u\sigma^2/[(1+u)(1+\sigma^2)]>0$.
Set $x=w^2,\ y=r^2,\ x_0=100/121$, so $x_0\le x<1$. The physical curve is
$$
 y=Y(x)=16\left[\frac{b^2}{(1-x)^2}-\frac{1}{(1+\sqrt{x})^4}\right].
$$
With $F=A^2$ we have $r(1-F)/2\to2b$. The Einstein equations give, with $H=1/(16b^4)$,
$$
 \rho=\frac{1-F}{r^2}-\frac{F_r}{r}=6H(1-w)^5,\qquad
 P=\frac{F-1}{r^2}+\frac{2F w_r}{rw}=H\frac{(1-w)^6}{w}.
$$
The relation $P_r'=-(\rho+P)w_r/w$ holds, where $P_r'$ denotes the radial derivative of the radial pressure. Thus the tangential pressure also equals $P$ by stress conservation.

For $q=E^2$ let $U(x)=x^2 P/H=w^3(1-w)^6$. Define
$$
 g^{(0)}(q)=-\frac{2H}{\pi^2}\int_q^1\frac{U'''(t)}{\sqrt{t-q}}\,dt,\qquad
 f_0=E g^{(0)}(q).
$$
Use $x_0\le q<1$ and zero at and above 1. Equations (1), (2) and (5) of [the sphere calculation](SPHERE.md) reproduce $P$ and $\rho$ since $U$ and its first two derivatives vanish at 1. The sign follows from
$$
 -U'''(x)=\frac{3(1-w)^3}{8w^3}(105w^3-69w^2+3w+1)\ge (1-x)^3 .
$$
Indeed $w>9/10$ gives $w^2(105w-69)+3w+1>24$. Hence $g^{(0)}$ is positive inside support and vanishes as $(1-q)^{7/2}$ at escape.

## An angular-momentum dependent partner

Let $a=9/10$ denote an energy-squared cutoff for the change alone. With $J=L^2$ as in [SPHERE.md](SPHERE.md), choose
$$
 \delta P=H\frac{(a-x)_+^8}{x^4}(y-Y(x))^2,\qquad
 (U_0,U_1,U_2)=(a-x)_+^8 (Z^2,-2Z,1),\qquad Z=Y(x)/x.
$$
Here $U_l=x^{l+2}\delta P_l/H$ for the coefficient of $y^l$. For $x_0\le q<a$ set
$$
 \delta g_l(q)=\frac{2H(-1)^{l+3}}{\pi^2 l!}
 \int_q^a \frac{U_l^{(l+3)}(t)}{\sqrt{t-q}}\,dt,\qquad
 f_\alpha=E\left[g^{(0)}(q)+\alpha\sum_{l=0}^2 J^l\delta g_l(q)\right].
$$
Take $\delta g_l=0$ for $q\ge a$. This is the same Abel inverse because
$c_l\Gamma(l+5/2)\sqrt{\pi}=\pi^2 l!/2$. All required cutoff derivatives of $U_l$ vanish. The distribution is continuously differentiable through both cutoffs. On $y=Y(x)$ the change and its two first partial derivatives vanish, giving the same density and pressures. But
$$
 \delta g_2=\frac{6144H}{\pi^2}(a-q)^{7/2}\qquad(x_0\le q<a),
$$
from $6720\,\mathrm B(1/2,4)=6144$. At each $x_0<q<a$ there is an interval of attainable $J$ of positive length. For any nonzero $\alpha$ the distribution therefore changes on occupied phase space. The [fourth moment test](MOMENTS.md) also applies wherever $x<a$.

## A positive range without numerical integration

On $q\le a$ the background obeys
$$
 \frac{\pi^2 g^{(0)}}{2H}\ge\mathrm B(1/2,4)(1-q)^{7/2}
 \ge\frac{32}{35}\frac{3}{10^4}.
$$
Here $Y(x)\le16b^2/(1-a)^2<4$ and $x>0.81$, so all attainable angular momenta satisfy $J\le Y(x)(q/x-1)<4/9$.

To bound the perturbation, extend each left formula for $U_l$ analytically on the circle of radius $1/20$ about any $t\in[x_0,a]$, using the principal square root. With complex argument $z$ we have $|z|\ge0.76$, $|1-z|\ge0.05$, $\Re\sqrt z>0.87$, $|a-z|\le0.14$. Therefore
$$
 |Z(z)|\le\frac{16}{0.76}\left(\frac{400}{441}+\frac{1}{1.87^4}\right)<22 .
$$
Cauchy's derivative estimate and $2\sqrt{a-q}\le0.6$ give, even for $0\le J\le1/2$,
$$
 \frac{\pi^2}{2H}\sum_l J^l|\delta g_l|
 \le 0.6(0.14)^8 \sum_{l=0}^2\frac{(l+3)!\,20^{l+3}}{2^l l!}M_l
 <16,\qquad (M_0,M_1,M_2)=(484,44,1).
$$
Thus $|\alpha|\le10^{-5}$ suffices for strict positivity below escape. If an extension to all $J\ge0$ is desired, multiply only the perturbation by a smooth taper in $[0,1]$ equal to one through $J=4/9$ and zero from $1/2$ onward. The polynomial pressure calculation uses the untapered extension. The two distributions with and without the taper agree on every physical mass shell.

[Symbolic and rational checks](check_buchdahl.py) cover the field equations, inverse radius, signs, normalization and bounds. See [the comparison](CONTEXT.md) for the scope of the nonuniqueness statement.
