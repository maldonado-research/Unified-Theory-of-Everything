# Does propagation really cancel half the launch term?

A direct integration of the particle equations gives a useful check on the [geometric signal](GEOMETRIC.md). At the shortest tested delay the launch and propagation contributions were $1.000572$ and $-0.500173$ in units of the predicted launch term. The calculation uses the whole orbit through the pulse, without putting either limiting factor into the integral.

**Scope.** The background is flat, the spherical quadrupole is a prescribed vacuum solution, and the particles respond to it. We integrate their resulting angular stress along an outgoing ray. We omit feedback on the metric and use a signed stress-free distribution difference. The outer endpoint is chosen to make a measured moment vanish. Particles are still present there. This tests a delicate transport calculation and leaves the full curved Einstein–Vlasov evolution to a separate experiment.

## An exact pulse

Use $N=1$, $z=r$ in the [axial equations](AXIAL.md), and set $F(s)=s_+^5/30$. For $s_\pm=1-r\pm t$ take
$$
 Z=\sum_{\pm}\left[r F''(s_\pm)+3F'(s_\pm)+3F(s_\pm)/r\right],
 \qquad h_t=-Z_r/4,\quad h_z=-Z_t/4 .
$$
Direct differentiation gives $(\partial_t^2-\partial_r^2+6/r^2)(Z/r)=0$. At $t=0$, $Z_t=0$ and $-Z/(2r^2)=-(2/3)(1-r)_+^3+O((1-r)_+^4)$ near $r=1$. Thus $p=3$, $c=-2/3$ and $\alpha=1$ in the geometric calculation. Only the domain near the outgoing edge is used. An interior taper of the initial data cannot affect it.

## A signed contrast with zero stress

Write $P=|\mathbf p|$, $W=\sqrt{1+P^2}$, $\lambda=P/W$, $\xi=p_r/P$, $v=\lambda\xi$, $w=P^2(1-\xi^2)$ and $J=r^2w$. For $0<\lambda<1/2$ use
$$
 f(W,J)=(1-\lambda^2)^3\lambda^4(1-a)^3(a^2+b a+c_0)
       (1-h J/P^2),\qquad a=4\lambda^2 ,
$$
extended by zero outside, including at rest. Choose $b,c_0$ so that the monic quadratic is orthogonal to $1,a$ in $\lambda^6(1-a)^3\,d\lambda$. The code solves these equations in exact rational arithmetic. The angular factor is independent of speed at fixed radius and direction. Since $P^2 W\,dP=\lambda^2(1-\lambda^2)^{-3}d\lambda$, the density and both pressures vanish separately at every radius. The function is stationary because $W,J$ are conserved.

Write $I(r)=\int f w^2/[W^3(1-v)^2]\,d^3p=I_0-h r^2 I_2$. The code computes both constants by direct integration and takes $h=I_0/(4 I_2)\simeq0.30298353$, giving $I(2)=0$ and $I(1)\simeq1.89285\,10^{-8}$. This is a local signed test with a speed cutoff. It supplies no isolated finite cloud.

## Direct characteristic integration

For each delay $d$ integrate the geometric source
$$
 J_{\rm ray}(d)=-\int_0^{1+d}\frac{\dot U(t,1+t-d)}{1+t-d}\,dt .
$$
Split at $t=2d$, beyond which a particle with speed below $1/2$ cannot carry free initial data from the interior of the preparation. The predicted launch contribution is $d^3 I(1)/12$ and the propagation contribution is $d^3[I(2)-I(1)]/24$ to leading order, before the endpoint is set to zero.

Evaluate at the equator. With $Y=X_{ab}P^aP^b$ and $B=X^aP_a$ as in the geometric calculation, let $Y_0$ be the current value of $Y$. A particle traced backward a time $s$ in Cartesian space has
$$
 R^2=r^2-2rvs+\lambda^2s^2,\quad
 V=(rv-\lambda^2s)/R,\quad
 \frac{Y_s}{Y_0}=\frac{R+sV}{r},\quad
 \frac{B_s}{Y_0}=-\frac{s}{W r R}.
$$
Indeed $B=P_\phi\cos\theta$ and $Y=P_\phi W R^2\,d(\cos\theta)/dt$ on the orbit. The polar Cartesian coordinate at lag $s$ is minus $s$ times its constant velocity. These ratios extend by continuity through zero angular factors.

With $E=W$, the source for the time-differentiated distribution, divided by $Y_0$, is
$$
 V f_E\frac{B_s}{Y_0}\frac{Z_t}{R^4}
 +\frac{Y_s}{Y_0}
 \frac{\big[f_E/(WR^2)+2f_J\big] Z_{tr}+2f_J V Z_{tt}}{4R^2}.
$$
Evaluate at $(t-s,R)$ and integrate from $s=0$ to $t$. Add the initial value at $s=t$, obtained by replacing $(Z_t,Z_{tr},Z_{tt})$ with $(Z,Z_r,Z_t)$ since $g(0)=0$. Then $\dot U=r^4\int(\dot g/Y_0)w^2d^3p/(4W)$. No expansion in the delay or subtraction by the null response is used in these integrals.

[check_transport.py](check_transport.py) splits the time integral at $d/2$, at the time when the backward orbit first has initial radius one, and at $2d$. It integrates each pulse branch over its supported lag interval. Gauss–Legendre quadrature uses $n$ nodes each for speed and direction cosine, $n/2$ for each time interval and eight for particle lag.

| Delay | Launch | Propagation | Sum |
|---:|---:|---:|---:|
| 0.01000 | 1.004556 | −0.501347 | 0.503209 |
| 0.00500 | 1.002285 | −0.500684 | 0.501601 |
| 0.00250 | 1.001144 | −0.500345 | 0.500799 |
| 0.00125 | 1.000572 | −0.500173 | 0.500400 |

Entries use $n=28$ and divide by $d^3 I(1)/12$. The maximum absolute change from $n=20$ was below $2\times10^{-9}$ with eight lag nodes in both runs. This is a numerical comparison with no rigorous truncation bound. Linear extrapolation in delay from the shortest two rows agrees with $(1,-1/2,1/2)$ within $2\times10^{-6}$.

Changing $h$ to zero and to twice its original value gives endpoint ratios $I(2)/I(1)=1$ and $-2$ respectively. The predicted normalized totals change to $1$ and $-1/2$. Both extrapolated totals agree within $2\times10^{-5}$. These controls test the endpoint dependence as well as the factor of two.
