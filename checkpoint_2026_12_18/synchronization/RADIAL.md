# Can an outgoing flash supply the stationary source?

A short pulse carries radial momentum as well as energy. On the fixed five-dimensional anti-de Sitter background this gives a necessary preparation test for the [stationary material](../emitter/ACTION.md). Even if the material can develop tension, an isolated, initially outward null pulse confined to $4.65\le r\le4.6935$ can leave **at most $6.25\times10^{-8}$ of its energy in a stationary component** after coordinate time $0.000024$. The remaining current must be future causal. The number illustrates the time and radial scales of the earlier emitter. It assumes that the *whole* pulse and its products stay inside that annulus over the test.

This adapts [HDblast's radial momentum balance][balance] and [scalar test][stress] to a static curved geometry. The lapse changes the balance. A joint pressure inequality gives a sharper rate than bounding radial and angular stresses separately.

## Conserved energy and radial momentum

In curvature units one use $r=\tan x$, $N^2=1+r^2$ and
$$
 ds^2=N^2(-dT^2+dx^2)+r^2d\Omega_3^2 .
$$
Take a smooth, symmetric, covariantly conserved **total matter stress** supported in $1\le r_-\le r\le R$ on the time strip studied, with no boundary terms. Include all interacting matter. Assume the dominant energy condition (DEC). In the static orthonormal frame write $\rho=T^{\hat 0\hat 0}$, $j=T^{\hat 0\hat r}$, $S=T^{\hat r\hat r}$ and $\tau$ for the trace over the three angular stresses. No angular symmetry is required. Use Killing energy and the signed radial projection of its current,
$$
 dW=N^2r^3\,dx\,d\Omega_3,\quad E=\int\rho\,dW>0,\quad
 P=\int j\,dW,\quad z=P/E,\quad \bar x=\langle x\rangle ,
 \qquad \langle u\rangle=E^{-1}\int u\rho\,dW .
$$
Integrate $\partial_\mu(\sqrt{-g}\,T^\mu{}_\nu)=\sqrt{-g}\,T^{\alpha\beta}\partial_\nu g_{\alpha\beta}/2$ for $\nu=T,x$. The time equation also gives the first moment by multiplying by $x$. Since $\partial_x\log N=r$ and $\partial_x\log r=k(r)=r+1/r$,
$$
 E'=0,\qquad\bar x'=z,\qquad
 P'=\int[-r(\rho-S)+k(r)\tau]\,dW . \tag{1}
$$
As a sign check, $S=0,\ \tau=\rho r^2/N^2$ for the circular support gives zero pointwise. Other static supports can give zero after integration.

By DEC, $|j|\le\rho$ and $2|j|-\rho\le S\le\rho$, using the two radial null directions. If $\tau\ge0$, then $(E-P)'\le2R(E-P)$. Hence $z(0)=1$ forces $z=1$ throughout the interval by Grönwall. This includes positive kinetic matter. More generally if $E_s$ belongs to a component with zero radial current and the remainder has future causal energy current, $|P|\le E-E_s$. Thus $E_s/E\le 1-|z|$ even when tension is present.

## Joint bound allowing tension

On positive density set $v=j/\rho$ and $h=(1-S/\rho)/2$, so $0\le h\le1-|v|$. Then
$$
 \frac{|\tau|}{3\rho}\le h+\sqrt{(1-h)^2-v^2}. \tag{2}
$$
Indeed, DEC implies nonnegative stress pairing of any two future null vectors. For each unit angular direction $w$ take vectors $(1,c,\pm\sqrt{1-c^2}\,w)$, $|c|<1$. Average pairings with matching signs and separately with opposite signs to eliminate the angular flux and mixed stresses. This bounds each absolute angular stress divided by $\rho$ by
$$
 \frac{1-2cv+c^2(1-2h)}{1-c^2}
 =h+(1-h)\cosh t-v\sinh t,\qquad c=\tanh(t/2).
$$
Minimize over $t$ and sum. The inequality is locally sharp. Put $s=\sqrt{(1-h)^2-v^2}$. In units of the desired density, radially boost the principal stress with energy $h+s$, radial pressure $s-h$ and three pressures $-(h+s)$. This satisfies DEC. Choosing $\cosh(2u)=(1-h)/s$ and $\sinh(2u)=v/s$ for rapidity $u$ gives density one, flux $v$ and equality. Use continuity of the resulting tensor at $s=0$.

Since $k$ increases on the stated annulus, put
$$
 K=R+1/R,\qquad A=1+\frac{2R}{3K},\qquad B=\sqrt{A^2-1},\qquad u_*=\frac BA .
$$
Equations (1) and (2) imply
$$
 \frac{-z'}{3K}
 \le \left\langle Ah+\sqrt{(1-h)^2-v^2}\right\rangle
 \le \langle F(v)\rangle\le F(z),\qquad
 F(v)=\begin{cases}
 A-B|v| & |v|\le u_*,\\
 \sqrt{1-v^2} & u_*\le |v|\le1.
 \end{cases} \tag{3}
$$
For the middle step maximize over $h$ at $\max(0,1-|v|/u_*)$. The even function $F$ is concave with matching slopes at the joins and a downward jump in slope at zero, giving Jensen's inequality.

## Time and available space

Starting at $z=1$, the time to reach $0\le z\le1$ obeys
$$
 3KT\ge\int_z^1\frac{dy}{F(y)}
 =\begin{cases}
 \arccos z & z\ge u_*,\\
 \arccos u_*+B^{-1}\log[A(A-Bz)] & z\le u_* .
 \end{cases}
$$
Integrate (3) with denominator $F+\epsilon$ and let $\epsilon$ decrease to zero. Monotonicity of the trajectory is unnecessary. In particular for $3KT\le\arccos u_*$,
$$
 z(T)\ge\cos(3KT),\qquad
 \frac{E_s(T)}{E}\le 1-\cos(3KT),\qquad
 \bar x(T)-\bar x(0)\ge\frac{\sin(3KT)}{3K}.
$$
For $R=4.6935$ the short-time interval ends at $0.04462226$ and the formal time bound to reach $P=0$ is $0.09630166$. There is a stronger obstruction for a narrow annulus. Put $D=\arctan R-\arctan r_-$. If $3KD<1/A$, the centroid bound limits residence to $\arcsin(3KD)/(3K)$, only about $0.00190607$ at $r_-=4.65$. The stress cannot stay confined there until it stops. After escape the same constants need no longer apply.

## Sharp initial rate

Take a radial, free, minimally coupled massless scalar with compact initial profile inside the annulus. Write $a=\phi_T$, $d=\phi_x$. The field equation is $a_T=d_x+3kd$, $d_T=a_x$. Its DEC stress has
$$
 \rho=S=\frac{a^2+d^2}{2N^2},\quad j=-\frac{ad}{N^2},\quad
 \tau=\frac{3(a^2-d^2)}{2N^2}.
$$
For nonzero outgoing data $a_0=-d_0$, $(a+d)_{T,0}=3k d_0$ and $(\tau/3)_{T,0}=-3kd_0^2/N^2$. Thus
$$
 1-z=\frac1{2E}\int (a+d)^2r^3\,dx\,d\Omega_3
 =\frac92\langle k^2\rangle_0 T^2+O(T^3).
$$
For each fixed smooth pulse first take $T\downarrow0$, then concentrate the initial supports toward $R$. This attains the universal leading coefficient $9K^2/2$ in the limit for **radial momentum deficit**. It establishes neither sharp finite-time conversion nor production of a stationary component.

This argument concerns fixed-geometry matter. It excludes no advance reservoir, external impulse, incoming counterstream, wall reaction or longer preparation elsewhere. A signed perturbation alone need not obey DEC. Applying the same bound to nonlinear gravitational radiation would require a separate energy and flux argument.

[Offline checks](check_radial.py) · [Cross-project inventory](RELATED.md)

[balance]: https://github.com/maldonado-research/HDblast/blob/fd352f8cd7a4654dcac07f0f0f927424738a8162/research/HDBLAST_RADIAL_STRESS_20261218/balance.md
[stress]: https://github.com/maldonado-research/HDblast/blob/fd352f8cd7a4654dcac07f0f0f927424738a8162/research/HDBLAST_RADIAL_STRESS_20261218/pressure.md
