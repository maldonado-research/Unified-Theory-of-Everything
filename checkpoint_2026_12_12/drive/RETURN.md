# How much energy would have to come back, and how fast?

The [driven material](MODEL.md) can only add comoving energy to the bath. Consider a **different** material that can release some of it after the same launch. The shell is already moving inward. Giving it positive acceleration for an instant will not necessarily stop it. We account for that motion with a differential inequality.

Keep the reference launch through its end $T$, with $\epsilon=1/32$, $\delta=10^{-3}$. Reset wall time to zero at $T$ in this note. Write $a_0,H_0,S_0$ for the resulting data, $\mu$ for the now constant bulk mass parameter and $k=4-3\sqrt{2}/32$. Assume $a>0$, locally absolutely continuous $a,H$, $\dot a=aH$ and almost everywhere

$$
a^4\dot H \le a^2-2\mu-kS(t),\qquad S(t)\ge0 .
$$

This holds, for example, with the same junction equation, nonnegative total energy and $3(u^2+K)\ge k S/a^4$. We no longer require $\dot S\ge0$. A new stress or incoming flux could invalidate this comparison. $S$ is comoving bath energy per solid angle, so dilution has already been factored out.

## Estimates inherited from the launch

Put $B=a_0^2-2\mu$, $L=kS_0$ and $b=B/a_0^2$ in this note. If $B\le0$, no release can yield a bounce under the comparison. Otherwise $0<b<0.168$ by the [geometry bounds](GEOMETRY.md). Two useful inequalities are

$$
L/a_0^2>0.808(1+b),\qquad x=-a_0 H_0>0.049+0.05b.
$$

Indeed $S_0\ge0.843a_0^4 e_0$ from the [energy estimate](BOUND.md) and the constraint gives $a_0^2e_0(2+e_0)\ge(1+b)/2$. Use $k>3.867$ and $e_0<0.016$. For the second inequality the mass loss is $22.09-\mu\ge11.045(1+b)$. The integrated flux and acceleration estimates in the launch enclosure give

$$
x>4.699\left[\frac{11.045(1+b)}{2(4.701)^4(1.033)}-0.00046\right] .
$$

## An obstruction from the speed of contraction

Take a constant lower bound $s\ge0$ on $S$ up to a proposed first turn, $C=2\mu+ks$ and
$$
D_C=1-C/a^2+\sqrt{2C}\,H .
$$
Then
$$
\dot D_C\le \frac{\sqrt{2C}}{a^2}D_C .
$$
A nonpositive $D_C$ therefore stays nonpositive. A bounce would have to occur with $a^2>C$, since at or below this radius further contraction with the same floor precludes positive acceleration. For a first upward crossing one must thus have $D_C(0)>0$. Equivalently, for $p=C/a_0^2$,

$$
1-p>\sqrt{2p}\,x,\qquad p<p_{\max}=1+x^2-x\sqrt{2+x^2}.
$$

For clarity, a first arrival at $H=0$ from below with $a^2=C$ and $D_C\le0$ is also impossible in finite time. A negative $D_C$ stays strictly negative. At equality throughout, $H=(C/a^2-1)/\sqrt{2C}$ approaches zero only asymptotically. This argument only needs the floor up to the proposed first arrival.

## Necessary amount

Use $s=\inf S$ through the proposed turn. If $p\ge0.9$, $\sqrt{2p}>1.34$, so $ks/a_0^2=p+b-1<b-1.34(0.049+0.05 b)$. If $p<0.9$, the same upper bound follows from $p+b-1<b-0.1$. For $0\le b\le0.168$ the upper bound is below $0.1(0.808)(1+b)$. Hence a bounce requires a loss of **more than 90%** of the original comoving bath energy for every mixing angle. For the [17 computed endpoints](TESTS.md) the stronger necessary fractional loss

$$
1-\frac{p_{\max}a_0^2-2\mu}{L}
$$

ranges from approximately 0.942688 to 0.942697. This is a decrease in the comoving bath variable. The calculation imposes no prescription for where that energy goes.

## Necessary timing

For $\Gamma>0$, suppose the bath keeps at least $S_0\exp(-\Gamma t)$ of its initial comoving energy. A locally absolutely continuous $S$ with $\dot S\ge-\Gamma S$ suffices. Take $z>0$ with $L\exp(-z)>B$. Until $t_*=z/\Gamma$, the upper bound for $\dot H$ is negative while contracting. Hence no turn can occur in this interval and

$$
\dot H\le\frac{B-L\exp(-\Gamma t)}{a_0^4}.
$$

The numerator is negative, fixing the direction of the denominator comparison. Write $h_*=-H(t_*)$, $A_*=\log(a_0/a(t_*))$. Integrating once and twice gives

$$
\begin{aligned}
h_*&\ge-H_0+\frac{L(1-\exp(-z))-Bz}{a_0^4\Gamma},\\
A_*&\ge\frac{-H_0z}{\Gamma}
+\frac{L(z-1+\exp(-z))-Bz^2/2}{a_0^4\Gamma^2}.
\end{aligned}
$$

Even if the entire bath were released immediately afterward, the obstruction with $s=0$ at $t_*$ would demand

$$
2\sqrt\mu\,h_*<1-(1-b)\exp(2A_*)\le b-2(1-b)A_* .
$$

Take $z=1.7$, $\Gamma=2$ in inverse model proper time. Using $0.18<\exp(-1.7)<0.185$ gives $L\exp(-z)>B$ for this entire range of $b$. Define $l=0.808(1+b)$ and $h=(0.049+0.05b)/4.7$. Then

$$
h_* > h+\frac{0.815l-zb}{4.7^2\Gamma},\quad
A_* > hz/\Gamma + \frac{0.88l-z^2 b/2}{4.7^2\Gamma^2}.
$$

Both numerators are positive. Substituting these lower bounds into $6.06 h_*+1.664 A_*-b$ gives an affine function positive at both endpoints $0,0.168$. Since $\sqrt\mu>3.03$, this contradicts the necessary inequality. Thus **even a release allowed to deplete the bath at a fractional rate up to 2 cannot rescue the shell** under these assumptions. The envelope need only hold for the first 0.85 model time units. If the comparison ends earlier the initial negative acceleration already rules out a turn while it holds. There is no conversion to physical seconds.

[Exact comparisons and numerical endpoint check](check_return.py). Neither requirement is sufficient to make a bounce happen. A concrete recovery law must also satisfy energy balance, causality and the gravitational constraint.
