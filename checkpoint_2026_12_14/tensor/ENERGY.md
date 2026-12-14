# A tensor energy bound on the moving domain

The [tensor equation](JUNCTION.md) has an energy estimate uniform in angular momentum. The constants below apply directly to an exterior extending from a horizon to the receiving wall. **A donor in the interior introduces an additional flux.** We give its exact form and then use a [separate transmission calculation](DUST.md) for that geometry. These are linear estimates on specified backgrounds.

## An energy that follows the wall

Use the static time $T$ and tortoise coordinate $x$ in a vacuum region with $dr/dx=F=1+r^2-\mu/r^2>0$. Let $t$ be wall proper time, $a$ its radius and $b(T)=x(a)$. The vacuum mass here lies in $(9.391,9.402)$. With $G=a^{-2}-2\mu a^{-4}$ and $Q=3u^2+4R$ in the [homogeneous model](../../checkpoint_2026_12_13/bath/TURN.md),
$$
\frac{dT}{dt}=\frac{a(1+e)}{F(a)},\qquad
v=\frac{db}{dT}=\frac H{1+e},\qquad
y=\operatorname{atanh} v,\qquad \gamma=\cosh y .
$$
Here $R$ denotes the radiation-like density in $Q$, and $\gamma$ is a Lorentz factor. From $\dot H=G-(1+e)Q$, $\dot e=-HQ$ and $1-v^2=F(a)/[a^2(1+e)^2]$,
$$
\dot v=G/(1+e)-Q(1-v^2),\qquad
\dot y=\frac{(1+e)a^2}{F(a)}G-Q . \tag{1}
$$
A dot denotes $d/dt$.

For one real tensor harmonic put $L=\ell(\ell+2)$, $\ell\ge2$, $W=r^3$, $U=LrF$. Set $p=h_T$, $q=h_x$ for its dimensionless amplitude $h$. The equation $Wh_{TT}=(Wh_x)_x-Uh$ gives
$$
E=\tfrac12[W(p^2+q^2)+Uh^2],\qquad P=Wpq,\qquad S=E-Uh^2,
$$
$$
E_T=P_x,\qquad P_T=S_x+\tfrac12[W_x(q^2-p^2)+U_x h^2].
$$
The usual energy $\int E\,dx$ can increase on a contracting domain. In its wall term $P+vE$, the boundary condition $q=-vp$ leaves $v[Uh^2-W(1-v^2)p^2]/2$, with indefinite sign.

Instead take the multiplier $\gamma(\partial_T+v\partial_x)$, with the same $v(T)$ throughout the annulus. Its energy and flux are
$$
M=\gamma(E+vP),\qquad J=\gamma(P+vS).
$$
The wall contribution is $J+vM=\gamma W(q+vp)(p+vq)=0$. In the bulk,
$$
M_T-J_x=y_T\gamma(P+vE)+\tfrac12\gamma v[W_x(q^2-p^2)+U_x h^2]. \tag{2}
$$
The first term is bounded above by $|y_T|M$ because $E\ge|P|$. Write $M_k$ for the part of $M$ without the potential. Squaring the boost shows $M_k\ge W|q^2-p^2|/2$ since the difference of the squares of the unboosted kinetic energy and momentum is $W^2(p^2-q^2)^2/4$.

The radial coefficients obey
$$
0<W_x/W=3F/r\le 3F(a)/a,\qquad
0<U_x/U=3r+1/r+\mu/r^3\le 3F(a)/a
$$
for $r_h<r\le a$, $a\ge4.542$, where $F(r_h)=0$. Indeed $F/r$ increases since $r^4-r^2+3\mu>0$. The second ratio is convex with endpoint values $4r_h+2/r_h<10$ at $1<r_h<2$ and at most $3F(a)/a$ at $a$ because $a^2>2\mu$. The latter bound exceeds 10. Thus
$$
M_T-J_x\le k(T)M,\qquad k=|y_T|+3\gamma |v|F(a)/a. \tag{3}
$$
All constants are independent of $L$.

## The inner boundary matters

Let $m(T)=\int_{d(T)}^{b(T)}M\,dx$. Then
$$
m'(T)\le k(T)m(T)-(J+d'M)|_{x=d(T)}. \tag{4}
$$
For a black-hole exterior one can start with an artificial inner edge $d(T)=d_0+T-T_0$. There $J+M=\gamma[(1+v)W(p+q)^2+(1-v)Uh^2]/2\ge0$. Take $d_0\to-\infty$ on every finite time interval with finite initial energy. This requires no condition at a finite reflecting inner boundary. The resulting energy degenerates at the horizon. It does not bound derivatives in a freely falling frame there.

For a timelike donor use $s$ for its proper time, $r_d(s)$ for its radius, $D=dr_d/ds$, and $\beta_j=\sqrt{F_j(r_d)+D^2}$ on side $j=o,i$. The unit vectors $u_d,n_d$ are future tangent and normal toward larger radius. In static coordinates $(T,x)$ on the outer side they have components $(\beta_o,D)/F_o$ and $(D,\beta_o)/F_o$. Put $p_d=u_d h$, $q_d=n_d h$ for directional derivatives. The multiplier on that side decomposes as $A u_d+B n_d$, with
$$
A=\gamma(\beta_o-vD),\qquad B=\gamma(v\beta_o-D).
$$
Direct substitution into the flux gives
$$
(J+d'M)\frac{dT}{ds}
=r_d^3\left[A p_d q_d+\tfrac12B(p_d^2+q_d^2-Lh^2/r_d^2)\right]. \tag{5}
$$
The outer annulus subtracts (5). An interior adding the same expression cancels it when the traces of $h,p_d,q_d$ agree and the two multipliers have identical coefficients $A,B$ in this frame. The time variables on the two sides need not agree. In particular matching only the spatial position of the interface does not remove this flux. See [DUST.md](DUST.md) for the interior estimate.

## Constants on the oscillator backgrounds

Define $\mathcal E=\int E\,dx$. Since $e^{-|y|}E\le M\le e^{|y|}E$, in the absence of positive inner input (4) implies
$$
\mathcal E(T)\le \mathcal E(T_0)
\exp\!\left(|y_0|+|y(T)|+\operatorname{TV}(y)
+3\int_{t_0}^{t}\gamma |H|\,dt\right). \tag{6}
$$
Here $\operatorname{TV}$ is total variation. For an annulus the same exponential multiplies an upper bound on initial energy plus positive input integrated over the interval, by the integrating factor in (4). In a combined estimate the outer **bulk** cost alone is $\int k\,dT=\operatorname{TV}(y)+3\int\gamma|H|\,dt$.

Start at cutoff. [The first-turn argument](../../checkpoint_2026_12_13/bath/TURN.md) gives $4.542<a\le4.7$, $|H|<0.017$, $e<0.016$ in contraction. Thus $\gamma<1.00015$. The first three terms in (6) at a contracting endpoint equal $2|y_0|+2\int(-\dot y)_+dt$. They increase at most until shoulder exit, as $\dot H>0$ and $\dot e\ge0$ thereafter in contraction. At that exit $|H|<0.0149$, elapsed time below 0.044, and throughout this short interval (1) gives $\dot y\le 1.016 G<0.0069$. Rewriting the same three terms as twice the exit rapidity magnitude plus twice the integrated positive derivative bounds (6) on **every prefix to the first minimum** by the exponential of
$$
B_0=2\operatorname{atanh}(0.0149)+2(0.044)(0.0069)+3(1.00015)\log(4.7/4.542).
$$
This factor is below **1.143**.

For any further uninterrupted expansion of duration $\tau$ from the minimum, $e$ is nonincreasing. The extra rapidity cost is $2\int(\dot y)_+dt\le 2(1.016)\int G\,dt$ by (1). The other cost is bounded by $3\sup\gamma\log(a/a_b)$ with $a_b$ the minimum. On the [guaranteed expansion interval](ECHO.md), use $\dot H\le G\le 1/(8\mu)<0.01332$, so $H\le0.01332\tau$ and $\log(a/a_b)\le0.01332\tau^2/2$. For $\tau\le0.48$ these give $a<4.708$, $1.016G<0.0072$ and $\gamma<1.00015$. For $\tau\le5.5$ one has $\gamma<1.003$.

| Last time considered | Upper factor on $\mathcal E$ relative to cutoff, no positive inner input |
|---|---:|
| First minimum | 1.143 |
| 0.48 later | 1.156 |
| 5.5 later | 2.431 |

The [checker](check_energy.py) tests the current identities, interface substitution and rational estimates. The factors apply to sums over harmonics by nonnegativity and approximation for finite initial energy. They control a weighted tensor norm, leaving pointwise curvature, scalar and vector perturbations, backreaction and late stability open.
