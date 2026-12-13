# What does an accurate rotation cost in a thermal environment?

**Independent benchmark.** In a simple thermal model, if the response time is a tenth of the available time, transferring 99% of the initial energy on average at readout requires at least about $35.03\,k_B T$ of mean input work to the controller. This bound is sharp under the assumptions below. It concerns an externally controlled rotation. It assigns no temperature, cost or probability of a bounce to the shell.

## A noisy coefficient with a fixed response time

Isolate the exchange pair $\dot x=-Bu$, $\dot u=Bx$ with $x(0)>0$ and $u(0)=0$. Remove expansion, damping, the scalar potential and all other forces. A controller with energy $U=\kappa(B-b)^2/2$ has a prescribed center $b(t)$, constant stiffness $\kappa>0$, thermal energy $K=k_B T>0$ and response time $\tau>0$. Use overdamped Langevin dynamics with mobility $1/(\kappa\tau)$ and a standard Wiener process $W_t$,

$$
dB=(b-B)\,dt/\tau+\sqrt{2K/(\kappa\tau)}\,dW_t .
$$

The center is zero before time zero and returns to zero at readout time $L$. Allow piecewise smooth deterministic protocols with finite jumps, including at the endpoints. Initially $B$ is drawn from the stationary Gaussian with mean zero and variance $K/\kappa$, independently of subsequent noise. The coupling is one way. The pair does no work on the controller. This is the moving harmonic trap of [Schmiedl and Seifert, equations (1)–(6)](https://arxiv.org/pdf/cond-mat/0701554v1) with a different optimization objective. We constrain the integrated rotation and its mean energy transfer. The [literature comparison](SOURCES.md) distinguishes this example from scalar friction.

Let $m=\mathbb E[B]$. Then $\tau\dot m=b-m$, $m(0)=0$ and the covariance of $B$ at times $t,s$ is $(K/\kappa)e^{-|t-s|/\tau}$. The integrated angle $\Theta=\int_0^L B\,dt$ is Gaussian with

$$
\theta=\mathbb E[\Theta]=\int_0^L m\,dt,\qquad
V=\operatorname{Var}(\Theta)
=\frac{2K}{\kappa}\int_0^L(L-t)e^{-t/\tau}dt
=\frac{2K\tau L}{\kappa}F(r),
\qquad
F(r)=1-r(1-e^{-1/r}),\quad r=\tau/L .
$$

For each realization the norm of $(x,u)$ is constant. The mean fraction of initial energy in $u$ at the readout is

$$
P=\frac{\mathbb E[u(L)^2]}{x(0)^2}
=\mathbb E[\sin^2\Theta]=\frac{1-e^{-2V}\cos(2\theta)}{2}.
$$

This fraction is distinct from an event probability. The average does not require an Itô correction to the pair dynamics since $B$ enters those equations multiplied by $dt$.

## Work with the center returned to zero

On smooth pieces the mean work rate is $\kappa(b-m)\dot b$. It equals $\kappa\tau\dot m^2$ plus the derivative of $\kappa(b-m)^2/2$. At jumps count the full mean change of $U$ at fixed $B$. The mean $m$ stays continuous and the variance contribution $K/2$ to the mean energy of the tracker is constant. Summing yields

$$
\mathcal W=\kappa\tau\int_0^L\dot m^2dt+\frac{\kappa}{2}m(L)^2 .
$$

The last term counts the free energy remaining when the center has returned to zero. The controller state itself need not be back at equilibrium. Holding the center fixed subsequently dissipates that excess without further protocol work.

Set $s=t/L$, $h(s)=Lm(Ls)$, $w=h'$ and use integrals on $[0,1]$ in the next formulas. Since $h(0)=0$,

$$
\theta=\int(1-s)w\,ds,\qquad
L^2\mathcal W/\kappa=\langle w,w\rangle_r,\qquad
\langle v,w\rangle_r=r\int vw\,ds+\tfrac12\int v\,ds\int w\,ds .
$$

Take $d=1/[2(1+2r)]$, $g(s)=1-s-d$ and $C=\int(1-s)g\,ds=(1+8r)/[12(1+2r)]$. Because $\int g\,ds=2rd$, one has $\langle g,w\rangle_r=r\theta$ and $\langle g,g\rangle_r=rC$. Cauchy–Schwarz gives

$$
\boxed{\mathcal W\ge\frac{\kappa r\theta^2}{L^2 C},
\qquad
\frac{\mathcal W}{K}V\ge\frac{2r^2 F(r)\theta^2}{C}.}
$$

Equality holds for $w=\theta g/C$. The required center for $0<s<1$ is

$$
Lb(Ls)=h(s)+rw(s),\qquad h(s)=\frac{\theta}{C}\left[(1-d)s-\frac{s^2}{2}\right].
$$

For $\theta>0$ this center is a concave quadratic with positive one-sided endpoint values $\theta r(1-d)/C$ and $\theta rd/C$. It respects $b\ge0$ without imposing a cap or a slew rate. However, $m(L)>0$. In fact any nonzero, nonnegative drive of positive duration has $m(L)>0$ by the exponential response kernel. The optimal mean residual angle from relaxing the controller after readout is $\tau m(L)=12\theta r^2/(1+8r)$. Noise also continues if the bath remains connected. The result concerns energy **at** $L$, with no guarantee of retention. A mechanism to isolate the output would require its own accounting.

## Optimizing the accuracy requirement

For $P\ge0.99$, choose $\theta=\pi/2-\delta$. Other angles reduce by reflection and periodicity to $0\le\delta<\tfrac12\arccos(0.98)$ with the same transferred fraction and no greater absolute mean angle. For fixed $\theta$ the cheapest stiffness allows the largest admissible variance,

$$
V_*(\delta)=\tfrac12\log[\cos(2\delta)/0.98],\qquad
\kappa=2K\tau L F(r)/V_*(\delta).
$$

Minimize $\theta^2/V_*(\delta)$. Its derivative has the sign of $\theta\tan(2\delta)-2V_*(\delta)$, which starts negative and ends positive. The derivative of this latter expression is $\tan(2\delta)+2\theta\sec^2(2\delta)>0$, giving a unique minimum. The best mean angle is about $1.56436595915$ radians with variance about $0.01006000289$.

| Response time divided by $L$ | Minimum $\mathcal W/K$ with $\theta=\pi/2$ | Minimum $\mathcal W/K$ with angle optimized |
|---:|---:|---:|
| 0.01 | 0.548129 | 0.545885 |
| 0.10 | 35.174251 | 35.030254 |
| 0.30 | 176.458528 | 175.736140 |
| 1.00 | 718.878811 | 715.935856 |

[The checker](check_noise.py) verifies the covariance integral, work identity, optimal profile and its direct protocol work including jumps. It checks the stationary point bracket and table using high-precision interval arithmetic. These computations concern a single classical thermal variable. The deterministic shell has a state-dependent target, variable geometry and energy densities. Applying this benchmark there would require a physical volume, a bath model, backreaction and a rule for preparing and disconnecting the controller.
