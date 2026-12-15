# Which total volume turns first?

In [the marker example](MARKER.md), the pole changes from expansion to contraction at the same proper time that the volume of a synchronized slice passes through a minimum. The sum of local rest volumes has already passed through a minimum. This order matters. Requiring the pole to turn at the minimum of the **rest** total instead can remove the nearby slice minimum entirely.

## Two readings from the same material clocks

Synchronize the clocks on the initial sphere. Carry the spatial labels $x$ with the material and use elapsed proper time $\tau$ for the time coordinate. As long as the equal-clock slices are spacelike, write
$$
 q=-d\tau^2+2\beta_i d\tau dx^i+h_{ij}dx^idx^j,\qquad
 U=\partial_\tau,\qquad
 \Gamma=\sqrt{1+h^{ij}\beta_i\beta_j}.
$$
Here $h$ is the synchronized slice metric, which need not have the form assumed on Gaussian time slices. The determinant identity $-\det q=\det(h+\beta\beta^t)=\Gamma^2\det h$ gives the two volume elements of the [earlier construction](../scalar/BULK.md),
$$
 dV_s=\sqrt{\det h}\,d^3x,\qquad
 dV_r=\Gamma\,dV_s=d\mathcal N/n.
$$
The count $d\mathcal N$ on a fixed label cell is conserved. Thus $dV_r$ grows at logarithmic rate $3\Theta=\nabla_a U^a$. Primes below mean differentiation at fixed initial data and material labels. For the integrated volumes, define
$$
 S=\tfrac13(\log V_s)',\qquad M=\tfrac13(\log V_r)'.
$$
Use normalized means and covariance with subscripts $s,r$ for the two volume elements. Then exactly
$$
 M=\langle\Theta\rangle_r,\qquad
 \boxed{M-S=\tfrac13(\log\langle\Gamma\rangle_s)'
 =\frac{\operatorname{Cov}_s(\Gamma,\Theta)}{\langle\Gamma\rangle_s}
       +\tfrac13\langle(\log\Gamma)'\rangle_s .}                        \tag{1}
$$
Even though $V_r\ge V_s$, this gives no general ordering of their rates.

## The first difference for compensated marker data

Here $u,R$ denote their uniform initial values, $B=g^2n(0,x)^{4/3}\sum_j\lambda_j^2$ and the initial oscillators are quiet. The initial $\Theta,\Theta'$ are uniform. In these coordinates $\beta_i=U_i$ and $\beta_i'=\mathfrak a_i$ exactly since $q_{\tau\tau}=-1$. From the [matter equations](LOCAL.md), the projected Euler law is
$$
 4R(\tau)\beta_i'
 =3F(\partial_i\phi+\beta_i\phi')-(\partial_iR+\beta_iR').
$$
Initially $F=0$, $F'=-Bu$, $\beta=0$. The work equation $R'=-4R\Theta-F\phi'$ gives a uniform initial $R'$ and $\partial_iR''(0)=u^2\partial_i B$. Thus $\beta_i'(0)=\beta_i''(0)=0$. Since the initial scalar and its first proper derivative are uniform, $F\partial_i\phi=O(\tau^3)$ or smaller. It follows that
$$
 \beta_i=-\frac{u^2}{24R}\partial_i B\,\tau^3+O(\tau^4),\qquad
 M-S=J_0\tau^5+O(\tau^6),\qquad
 J_0=\frac{u^4}{(24R)^2}\langle|DB|^2\rangle_0.                   \tag{2}
$$
The norm and mean use the initial physical metric. Indeed $\Gamma-1$ begins with half the squared leading shift at order six. Varying the averaging measure cannot affect that coefficient. The family is analytic, so time derivatives of the remainder lose only the corresponding powers. For $B=\overline B+A(-Q_2+dQ_4)$ the gradient mean is
$$
 \langle|DB|^2\rangle_0=\frac{A^2}{a^2}\left(\frac89+\frac{24d^2}{25}\right).
$$
This follows from the Laplacian and the squared means $1/(j+1)^2$ of the pole-normalized harmonics $Q_j$. Write $J=\lim_{\delta\to0}J_0>0$ for fixed nonzero contrast. In particular $J_0=J+O(\delta)$ on the analytic family.

## Order of the six nearby extrema

Let $P$ be the value of $\Theta$ at the pole. The parameter $\delta>0$ is the target time in [the marker construction](MARKER.md). For some $s,r>0$, the constructed family has
$$
 S(\delta)=P(\delta)=0,\qquad S'(\delta)=s\delta^3,
 \qquad P'(\delta)=-r\delta^3+O(\delta^4).
$$
The limiting second derivative of all three rates at zero is $-\kappa=-6(1+e)u v<0$ with $v=-V_\phi$. Hence all three rates are strictly concave in a common small neighborhood, with second derivatives below $-\kappa/2$. Each upward zero of a rate gives a volume minimum, each downward zero a maximum. The two extrema of each volume near the initial time have the following elapsed times.

| Volume | Minimum | Maximum |
|---|---:|---:|
| Sum of rest volumes | $\delta-\sqrt{2J/\kappa}\,\delta^{5/2}+o(\delta^{5/2})$ | $\delta+\sqrt{2J/\kappa}\,\delta^{5/2}+o(\delta^{5/2})$ |
| Infinitesimal rest element at the pole | $\delta-(2r/\kappa)\delta^3+o(\delta^3)$ | $\delta$ |
| Synchronized slice | $\delta$ | $\delta+(2s/\kappa)\delta^3+o(\delta^3)$ |

To see the two different scales, at $\tau=\delta+z\delta^3$ divide $S,P$ by $\delta^6$. The limits are $sz-\kappa z^2/2$ and $-rz-\kappa z^2/2$. By (2), $M(\delta)=J\delta^5+O(\delta^6)$ and $M'(\delta)=s\delta^3+O(\delta^4)$. At $\tau=\delta+z\delta^{5/2}$ divide $M$ by $\delta^5$ to get the limit $J-\kappa z^2/2$. The limits hold with one $z$ derivative on bounded intervals by Taylor expansion. Each zero is simple, so the roots persist, and concavity excludes additional roots nearby. Both totals increase and the pole contracts for a nonempty interval just after $\delta$. The time estimates hold for sufficiently small $\delta$ at fixed profile contrast and finite spectrum. They need not be uniform when the contrast tends to zero.

## What changes if the rest total is tuned instead?

Replace $S$ by $M$ in the three tuning equations for the marker family. By (2) the rate, its derivative and the divided contrast $(P-S)/\delta^3$ change by $O(\delta^5),O(\delta^4),O(\delta^2)$, respectively. These corrections are analytic in the initial parameters with the same orders for their parameter derivatives. Thus the limiting Jacobian is unchanged and the implicit construction also gives $M(\delta)=P(\delta)=0$, $M'(\delta)=s\delta^3$ and the same leading negative pole slope. Now
$$
 S(\delta)=-J\delta^5+O(\delta^6),\qquad
 S'(\delta)=s\delta^3+O(\delta^4).
$$
Throughout the common concavity neighborhood,
$$
 S(\tau)\le S(\delta)+S'(\delta)(\tau-\delta)-\tfrac14\kappa(\tau-\delta)^2
 \le S(\delta)+S'(\delta)^2/\kappa<0 .
$$
The slice therefore continues to shrink through both turns of the rest total in this alternative family. These are different initial data under the same synchronization convention. The argument gives no conclusion about later events outside the local neighborhood.

[Symbolic checks](check_clocks.py) test the determinant and averaging identities, low-order pressure and shift terms, angular normalization, scaled limits and the concavity bound.
