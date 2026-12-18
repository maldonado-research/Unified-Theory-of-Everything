# A two-sign dominant energy bound with an exact angular test

**For a range of stresses one tilted pair of null rays at a pole determines the least spherical support density.** The condition below covers all angles and all causal observers. For both degree-20 examples with 240 time intervals, every occupied radius on the grid passes this test at its maximizing sampled time. The pulse and the checks of the conditions use floating point. Neither time nor radius has been enclosed between grid points.

## Which density is being minimized?

Fix the radius and work to first order on the AdS background. Add the same static support to either sign of the [linear switch stress](../synchronization/DESIGN.md). In an orthonormal frame ordered as time, radius, then three sphere directions, the two stress tensors are
$$
 \rho\,{\rm diag}(1,0,p,p,p)
 +\sigma\begin{pmatrix}0&j^t\\ j&P\end{pmatrix},
 \qquad
 p=\frac{r^2}{3(1+r^2)},\qquad \sigma=\pm1 .
$$
Here $p$ is a pressure **ratio**. This value follows from radial conservation with zero radial pressure and static lapse $\sqrt{1+r^2}$. A finite self-gravitating [cloud](STATIC.md) changes the ratio. This calculation addresses local dominance for a prescribed support form. It leaves the dynamics and energy cost of a material actuator open.

Write the six entries from [pulse.py](pulse.py) as $(R,B,T,M,a,b)$. In this note $T$ is a stress coefficient and $b$ is the angular flux coefficient. For a zonal harmonic $Y$ normalized to one at the north pole, let $G=\partial_\theta Y$. The spatial components are
$$
 j=(aY,bG,0,0)^t,\qquad
 P=\begin{pmatrix}
 RY&MG&0&0\\
 MG&A_1&0&0\\
 0&0&A_2&0\\
 0&0&0&A_2
 \end{pmatrix},
 \qquad
 A_1=BY+T Y'',\qquad A_2=BY+T\cot\theta\,Y'.
$$
Use limits at the poles.

The dominant energy condition (DEC) is equivalent to nonnegative contraction with every pair of future null vectors. This follows from duality of the future causal cone and its generation by null rays. Normalize their time components to one and call the two unit spatial directions $x,y$. Write $u=(x+y)/2$, $v=(x-y)/2$. Then $u\cdot v=0$ and $|u|^2+|v|^2=1$. Denote angular projections by the subscript $\perp$. The exact two-sign test is
$$
 \left|2j\cdot u+u^tPu-v^tPv\right|
 \le \rho\left[u_r^2+v_r^2+(1+p)|u_\perp|^2+(1-p)|v_\perp|^2\right]. \tag{1}
$$
The absolute value uses both signs. For a single sign the upper bounds still suffice, but the lower bounds can change.

## Finite harmonic identities

With $k=\ell(\ell+2)$, $\ell\ge2$, take the uniform mean over $j=-\ell,-\ell+2,\ldots,\ell$, using $j$ here as a frequency index. The geometric sum gives
$$
 Y=\frac{\sin((\ell+1)\theta)}{(\ell+1)\sin\theta}
   =\langle\cos(j\theta)\rangle,\qquad w=\langle j^2\rangle=k/3.
$$
Cauchy–Schwarz gives $G^2\le w\langle\sin^2(j\theta)\rangle\le w(1-Y^2)$. The sphere equation $Y''+2\cot\theta\,Y'=-kY$ gives
$$
 A_i=\langle Q_{ij}\cos(j\theta)\rangle,\qquad
 Q_{1j}=B-j^2T,\qquad Q_{2j}=B-(k-j^2)T/2.
$$
At a pole take $C=B-wT$, $d=|C|$. At the north pole $Y=1$, $G=0$, $A_1=A_2=C$. Two opposite angular directions, then two coincident radial directions, give the necessary bound
$$
 \rho\ge \max\{d/(1-p),\ |R|+2|a|\}. \tag{2}
$$
A tilt can increase this lower bound strictly even for tiny radial flux.

## Exact tilted solution when angular pressure dominates

Assume $p>0$ and $d/(1-p)>|R|+2|a|$. Define
$$
 \begin{aligned}
 s&={\rm sign}(C), &q&=\min(sB,s(B-\ell^2T)), &L&=d/(1-p)+sR,\\
 \alpha_*&=\frac{2a^2}{L+\sqrt{L^2+4pa^2/(1-p)}},
 &\rho_*&=\frac{d+\alpha_*}{1-p},&
 \bar\alpha&=\frac{2a^2}{\rho_*-|R|},\\
 \beta&=\frac{b^2}{p\rho_*}, &K&=\rho_*-|R|-\bar\alpha-w\beta .
 \end{aligned}
$$
If
$$
 K>0,\qquad
 d+\bar\alpha+wM^2/K\le\rho_*,\qquad
 q\ge\bar\alpha-\alpha_*+2w(\beta+M^2/K), \tag{3}
$$
then **the least density in (1) is $\rho_*$**. These easily evaluated sufficient conditions need only hold for the time rows on which this formula is used. A failure gives no verdict on the angular maximizer.

### A necessary tilt

The root obeys $\alpha_*(\rho_*-\alpha_*+sR)=a^2$. At the north pole take $u$ radial of magnitude
$$
 z=\frac{|a|}{\rho_*-\alpha_*+sR},
$$
and $v$ angular of magnitude $\sqrt{1-z^2}$. The denominator is at least $L>2|a|$. Choose the radial sign to make $-s a u_r\ge0$. The signed ratio for sign $-s$ inside the absolute-value test is
$$
 \frac{d+2|a|z-(d+sR)z^2}{1-p+p z^2}=\rho_* .
$$
This fixes a lower bound with a realizable null pair.

### Why no other angle or ray pair costs more

Use $\rho=\rho_*$ and take $Y\ge0$ by flipping the harmonic and the tested sign together if necessary. The same flip applies to both angular derivatives. All $s Q_{ij}\ge q$ since $0\le j^2,(k-j^2)/2\le\ell^2$. Consequently, for either sign of the cosine average,
$$
 \pm s A_i\le d-q(1\mp Y).
$$
Indeed the flipped or unflipped cosines have mean $Y$ and absolute values at most one.

Bound the left side of (1) separately with overall factor $\sigma=\pm1$. Choose $\alpha=\alpha_*$ for $\sigma=-s$ and $\alpha=\bar\alpha$ for $\sigma=s$. Since $\alpha_*\le |a|/2$ and $\rho_*-|R|>2|a|$, the denominator $\rho_*-\alpha_*+sR$ is at least $(\rho_*-|R|)/2$. The root equation therefore gives $\alpha_*\le\bar\alpha$. For either sign $Z=\rho-\alpha-\sigma R>0$ and $\alpha Z\ge a^2$. For $\bar\alpha$ this uses $\bar\alpha\le(\rho-|R|)/2$. Young's inequality gives
$$
 \begin{aligned}
 2|aYu_r|&\le\alpha+ZY^2u_r^2,&
 2|bGu_\theta|&\le\beta G^2+p\rho\,u_\theta^2,\\
 2|MG u_r u_\theta|&\le(K/w)G^2u_r^2+(wM^2/K)u_\theta^2,&
 2|MG v_r v_\theta|&\le K v_r^2+(M^2/K)G^2v_\theta^2.
 \end{aligned}
$$
Distribute $\alpha+\beta G^2$ over the unit sum of squares $|u|^2+|v|^2$.

* The $u_r^2$ coefficient is at most $\rho$. In fact $ZY^2+\sigma RY=(\rho-\alpha)Y^2+\sigma RY(1-Y)$, $Y(1-Y)\le 1-Y^2$, and $(\beta+K/w)G^2\le(\rho-|R|-\bar\alpha)(1-Y^2)$.
* The $v_r^2$ coefficient is at most $|R|+\bar\alpha+w\beta+K=\rho$.
* For $u_\perp$, $\sigma A_i+\beta G^2\le d$ by $G^2\le2w(1-Y)$ and (3). The remaining terms cost at most $\bar\alpha+p\rho+wM^2/K$, as allowed by (3).
* For $v_\perp$ the cost is at most $-\sigma A_i+\alpha+(\beta+M^2/K)G^2$. With $\sigma=-s$ this is at most $d+\alpha_*$. With $\sigma=s$ use $-sA_i\le d-q(1+Y)$ and (3) to get the same bound $d+\alpha_*=(1-p)\rho$.

This establishes sufficiency throughout the sphere.

## Bounds valid outside the exact regime

The general bracket in [envelope.py](envelope.py) uses (2) as its lower bound and two upper estimates. The first simply bounds $\|P\|_{\rm op}+2|j|$ and divides by $1-p$. It gives
$$
 H=\frac{\max(|R|,|B|,|B-kT|)+\sqrt w\,|M|+2\max(|a|,\sqrt w\,|b|)}{1-p}.
$$
For a sharper bound define for $c\ge0$
$$
 D_i(c)=\left\langle |Q_{ij}|+
 \mathbf 1_{j\ne0}\frac{(2cw-|Q_{ij}|)_+^2}{4cw}\right\rangle .
$$
Use zero for the correction at $c=0$. Then $|A_i|+cG^2\le D_i(c)$ by maximizing $|Q_{ij}|x+cw(1-x^2)$ separately over $0\le x\le1$, with $x=1$ for $j=0$.

Measure all six coefficients in units of a positive trial density and define fresh variables
$$
 L=(1-|R|)/2,\qquad
 \alpha=a^2/L,\qquad \beta=b^2/(2p),\qquad K=L-\alpha-w\beta .
$$
When $p,L,K>0$, the sufficient density in trial units is
$$
 \max\left\{1,\ \frac{\alpha+\max[D_1(\beta+M^2/K),D_2(\beta)]}{1-p}\right\}.
$$
Indeed the two flux terms cost at most $Lu_r^2+2p u_\theta^2+\alpha+\beta G^2$. Each mixed pressure term for $z=u,v$ costs at most $Kz_r^2+(M^2/K)G^2 z_\theta^2$. Distribute the constant terms as above. The radial coefficients are bounded by $|R|+L+K+\alpha+w\beta=1$. The extra $2p$ for $u_\theta^2$ fits inside the difference of angular allowances in (1) for any density at least one in these units.

For conditioning, the trial density is the larger of (2) maximized over the supplied block of times and $0.01H$ at that row. Zero stresses can use zero support. The code takes the smaller valid upper estimate in physical units, falling back to $H$ when a required positive denominator is negligible. Maximizing over all rows at a fixed radius gives bounds on the least common density. Blocking can change the sharpness of the upper bound.

## Reproduction

Run `python -B check_envelope.py` in this directory. The checker compares the bounds with independent Gegenbauer derivatives and 294,912 sampled null pairs across degrees 2, 3 and 20. It checks an angular shear for which pole data alone miss a positive cost. It also checks that the tilted pair attains the analytic result when (3) holds.

For each pulse, [the code](check_envelope.py) takes the maximum of the exact values whenever the sufficient test passes, then separately bounds the remaining rows using the general estimate. At 240 time intervals, the residual upper estimate lies below the exact maximum at **every occupied radius**. All other grid points require zero support.

| Switch duration | Tail | Occupied / total radii | Largest residual upper / exact maximum | Largest fractional width of general bracket |
| ---: | ---: | ---: | ---: | ---: |
| $2.4\times 10^{-5}$ | 0.16 | 2,422 / 2,430 | 0.6012114 | $5.50\times10^{-10}$ |
| $6.0\times 10^{-5}$ | 0.40 | 1,413 / 1,419 | 0.5882250 | $3.31\times10^{-9}$ |

These comparisons describe angular and observer maximization at sampled spacetime points. They do not estimate the discretization error of the pulse or its mass integral.
