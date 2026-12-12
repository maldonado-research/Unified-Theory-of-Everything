# Starting the driven shell from zero material energy

A pulse can populate the [finite-response material](../compression/RESPONSE.md) from vacuum in the homogeneous equations. Although $\sqrt r$ in the coupling is not Lipschitz at zero density, the initial-value problem has a unique local physical solution. The result includes the evolving geometry and the donor clock. It does not establish a spatial evolution theorem at vacuum.

## What is assumed

Here $t$ is wall proper time **from first light**. A dot denotes differentiation in $t$. The scalar starts at $\phi=u=0$ with $u=\dot\phi$, $V(0)=V'(0)=0$. Set $A=D=M=B=x=r=0$ initially. The radius $a$ is positive, $H=\dot a/a$ and $\theta=3H$. Use the [donor and arrival equations](../wave_capture/simulate.py) on a regular branch, with $ds/dt>0$ for donor proper time $s$. Write $j$ for the signed incident amplitude, so that the incident power per area is $j^2$.

Use the same $h,q,N,R$ as in the finite-response model, with $N\ge\delta>0$, $f=\epsilon\sqrt r/N$, $e_1=(1,0,0)^T$, $L=h\theta+qu$ and the driven equations

$$
\begin{aligned}
\dot r &=j^2-\tfrac43\theta r + f x\cdot L,\\
\dot x &= f(L-2j e_1)-f^2Rx-\tfrac23\theta x,\\
\dot D &=j-\theta(D-g),\qquad \dot A=j,\qquad \dot M=u-\theta M/2 .
\end{aligned}
$$

The material pressure deviation and scalar force are $P=p-r/3=-fh\cdot x$ and $F=-fq\cdot x$. The other homogeneous equations, including the scalar equation $\dot u=F-\theta u-V'$, are locally Lipschitz in all variables when expressed in terms of $y=\sqrt r$ on the regular branch. This requires only local Lipschitz continuity of $g'$ and $V'$, which holds even at the knots in the chosen functions. The donor flux $j$ is locally Lipschitz in the joint state on each side of a prescribed pulse cutoff. A jump at a fixed donor time is handled by joining two solutions with continuous states.

## Existence and uniqueness through first light

Temporarily set $f=\epsilon\sqrt{\max(r,0)}/N$ wherever it occurs. The extended right hand side is continuous on each time interval with continuous forcing, so local existence follows by Peano's theorem. With $\rho=r-|x|^2/2$, the exact identity

$$
\frac{d}{dt}(a^4\rho)=a^4\left[(j+fx_1)^2+f^2 x_2^2\right]\ge0
$$

holds even in the extension. Consequently $\rho\ge0$, $r\ge0$ and $|x|\le\sqrt2\,y$ along a solution starting in the physical domain. The extension has no effect on that solution.

Where $y>0$,

$$
\dot y=\frac{j^2}{2y}-\frac23\theta y+\frac{\epsilon}{2N}x\cdot L .
$$

On a short bounded interval $\dot y\ge -c y$ for some $c$, because $|x|\le\sqrt2\,y$. Once positive, $y$ stays positive on this interval. It is absolutely continuous through departure from zero. Indeed on its positive interval $e^{ct}y$ is nondecreasing and differentiable. Integrating its derivative back to the left endpoint and using continuity gives the integral formula there as well. While $y$ stays zero, $x=0$ and the density equation requires $j=0$. The displayed equation for $y$ therefore holds almost everywhere if $j^2/y$ is assigned zero there.

Compare two solutions with square roots $y,z>0$ and corresponding incident amplitudes $j,k$. The potentially singular term satisfies

$$
(y-z)\left(\frac{j^2}{y}-\frac{k^2}{z}\right)
=(j-k)^2-\left(j\sqrt{z/y}-k\sqrt{y/z}\right)^2
\le(j-k)^2 .
$$

The inequality also holds almost everywhere on a zero set by the preceding convention. Since $j$ is locally Lipschitz in the joint state, the derivative of the squared Euclidean distance between the full states in the $y$ coordinates is bounded above by a constant times that distance squared. Grönwall's inequality gives uniqueness and continuous dependence in these coordinates. In the donor clock all regular terms are divided by $\sigma=ds/dt$. For the singular term use $j/\sqrt\sigma$ in place of $j$ in the same estimate. The smooth positive clock factor on a regular branch preserves the proof.

For the [general passive direction](MODEL.md), replace $e_1$ by the fixed vector $v$ and use the corresponding nonnegative bath identity. The existence and uniqueness proof is unchanged. The asymptotic coefficients below refer to $v=e_1$.

This argument continues the ordinary differential equations until they leave the regular domain or the solution becomes unbounded. At vacuum the material inertia $r+p$ vanishes. The argument does not fix a spatial fluid velocity in vacuum or extend the positive-density characteristic proof to the first-light surface.

## Leading behavior of the response

Let $j(t)=Jt^m+O(t^{m+1})$ with $J\ne0$ and integer $m\ge1$. Define $\kappa=\epsilon|J|/(\delta\sqrt{2m+1})$ and $b_0=B'(0)$. For the unmodified two-mode launch, $m=1$ when the following coefficient is nonzero,

$$
J=\sigma_0^2\sqrt{\frac{E_0}{a(0)^3}}\,\omega
  \left(G_1\cos\alpha+4G_2\sin\alpha\right).
$$

Here $\alpha$ is the initial **mode mixing angle** and $\sigma_0$ is the positive initial clock ratio. The donor velocities start at zero, with derivatives $-\omega\cos\alpha$ and $-4\omega\sin\alpha$ in donor proper time. One factor of $\sigma_0$ converts the amplitude and the other converts its derivative.

At the exceptional mixing angles where this coefficient vanishes, put $\Omega=\operatorname{diag}(\omega,4\omega)$ and use $X_0=(\cos\alpha,\sin\alpha)^T$ with the donor coupling vector $G$. The donor velocity derivatives at zero are $-\Omega X_0$, $0$, $\Omega^3 X_0$ in orders one through three, since $G^T\Omega X_0=0$. Distinct positive frequencies and two nonzero couplings imply $G^T\Omega^3 X_0\ne0$. Then $m=3$ with $J=-\sigma_0^4\sqrt{E_0/a(0)^3}\,G^T\Omega^3 X_0/6$. Thus the incident drive departs from zero for every mixing angle.

The storage constraint gives $\dot r=j^2+O(r)$, hence $r=J^2t^{2m+1}/(2m+1)+O(t^{2m+2})$. Since $F=O(r)$ and $V'$ vanishes at the origin and is Lipschitz, the scalar equation first gives $u=O(t^{2m+2})$, $\phi=O(t^{2m+3})$. The adjustment $g$ is inactive. Thus

$$
\begin{aligned}
A,D &= Jt^{m+1}/(m+1)+O(t^{m+2}),\\
h &= \frac{J}{2(m+1)}(1,b_0,0)^T t^{m+1}+O(t^{m+2}),\\
f &= \kappa t^{m+1/2}(1+O(t)).
\end{aligned}
$$

The leading term in $\dot x$ comes from $-2fj e_1$. Integrating with the bounded linear terms in $x$ gives

$$
x=-\frac{4\kappa J}{4m+3}e_1\,t^{2m+3/2}+O(t^{2m+5/2}).
$$

Substitution into the outputs yields

$$
\begin{aligned}
F &= \frac{4b_0\kappa^2J}{4m+3}\,t^{3m+2}+O(t^{3m+3}),\\
P &= \frac{2\kappa^2J^2}{(4m+3)(m+1)}\,t^{4m+3}+O(t^{4m+4}).
\end{aligned}
$$

For $m=1$, integrating the scalar equation with this refined forcing gives

$$
u=\frac{2 b_0\kappa^2J}{21}t^6+O(t^7),\qquad
\phi=\frac{2 b_0\kappa^2J}{147}t^7+O(t^8).
$$

Thus even a pulse whose amplitude rises linearly deposits energy in the material well before the scalar responds appreciably. This is an asymptotic statement at fixed parameters. It gives no uniform error estimate over a whole pulse. [Exact algebra checks](check_vacuum.py) cover the storage identity, comparison estimate and leading coefficients.
