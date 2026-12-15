# Which incoming scalar wave would give a specified expansion history?

Fix the spherical background, the initial material perturbation and a scalar harmonic of degree $\ell\ge2$. We work to **first order in amplitude**. On a vacuum triangle before any other moving boundary intervenes, one measured function of proper time determines one function of null position. In particular we can compute which independent gravitational disturbance would keep the local rate of expansion spatially uniform, even while material inhomogeneity is developing.

The inverse loses derivatives. Exact knowledge of all the material data and the angular mode matters. A wave reconstructed on the initial light ray need not extend to an admissible earlier pulse. An exact cancellation in the reduced equations can even require nonsmooth gravitational data at a constitutive join. See [the join test](JOINS.md).

## Evolution in proper time

Use the [master field conventions](../scalar/MASTER.md), including $x=\mu/a^2$, $k^2=\ell(\ell+2)$, $m=k^2-3$, $q=m+6x$, $K=k^2/a^2$, $g=a^{3/2}q$, $G=3/2-12x/q$ and $L=1/(2aq)$. Reserve $g_s$ for the material coupling. Work on a compact interval in the static exterior with $R>0$. Write $Y=g\Phi$ on the wall, $w=\dot Y$ and $z$ for the normal derivative of the rescaled field. Use a dot for a background proper time derivative.

To compare initially synchronized clocks, remove the barred lapse by a time shift $T$ with $\dot T=\bar A$ and $T(0)=0$. At first order the difference between material and normal clock rates due to relative speed is zero. The shifts of the momentum and of the material velocity potential are
$$
 J=\bar J+hT,\qquad v=\bar v+T,\qquad h_m v=J+u\chi,\qquad h_m=4R/3,\quad h=h_m+u^2 .
$$
Here $\chi$ is the scalar perturbation at equal proper time. Use $\beta=-(1+e)$, $\Delta=\delta e-3HJ$, $z=\beta Y-6a^3\Delta$, and define $C=T-HLY$. Then the **proper expansion perturbation** $\theta=\delta(\nabla_a U^a/3)$ and clock equation are
$$
 \boxed{\theta=\frac{q}{3a^2}C-3\beta J-\frac K3 v, \qquad
 \dot C=-\frac{k^2 m}{3a^3q^2}Y-6a^3L\left[3h+(1/2-G)\beta\right]\Delta .} \tag{1}
$$

Indeed the barred rate is $-HY/(6a^3)-3\beta\bar J-K\bar v/3$. Subtract $\dot H T$ and use $\dot H=(1-2x)/a^2+3\beta h$. Differentiating $C$ cancels $HLw$ from the lapse. Substituting $z$ and $\beta^2-H^2=1+(1-x)/a^2$ into the remaining coefficient gives (1). Both identities are regular at $H=0$. The [checker](check_inverse.py) also verifies the normal junction by differentiation.

Let $b$ denote the perturbation of the logarithmic spatial volume divided by three in Gaussian coordinates. At linear order $\dot b=\theta+Kv/3$. There are no linear products of shear and spatial field gradients on this homogeneous background. In the new time slicing the material equations include
$$
\begin{aligned}
 \dot J&=-3HJ-\delta p,\qquad
 \dot{(h_m v)}=-3Hh_m v-\delta R/3+F\chi,\\
 \dot{\delta e}&=-3H(\delta e+\delta p)-3h\dot b+KJ,\qquad \dot N=-3\theta,\\
 \dot\chi&=s,\qquad
 \dot s=-3Hs-(K+V'')\chi-3u\dot b+\delta F .
\end{aligned}
$$
Here $s=\delta u$, $N=\delta\log n$, $\delta R=\delta e-us-V'\chi$ and $\delta p=us-V'\chi+\delta R/3$. Use the [transfer equations](../pulse/TRANSFER.md) with zero lapse, and [finite oscillator variations](../memory/SOLVER.md) with local clock variation $\zeta'=N/3$ in conformal time. The momentum equations are redundant. Differentiating $J=h_m v-u\chi$ recovers the first from the second.

## Inverting the wall

Prescribe $\theta(t)$ and initial matter variables. The equations just given close on matter alone. With their solution one obtains $C$ algebraically from the first part of (1) and then $Y$ algebraically from the second. The coefficient of $Y$ is strictly negative for every allowed degree. Thus the wall value $y=Y/g$ is unique. Recover $T=C+HLY$ and impose the corner data for $C,Y,z$ and, if fixed, $w$. For the initially compensated states used here, $C(0)=Y(0)=z(0)=0$. Inverting a zero rate is compatible since the first derivative also vanishes. With initial shear fixed to zero we also need $w(0)=0$.

For smooth data these operations are sufficient on a single triangle. The reconstructed variables solve the barred lapse and expansion equations by (1). The transformation of the spatial metric potential is consistent by the identity for $\dot{\bar\Psi}+H\bar A$ in [the junction system](../scalar/MASTER.md). Conservation propagates the density relation, equivalently giving $\dot z=\beta w-6aq\bar J$. The master wave constructed below has exactly that normal trace. This uses the fixed-degree linearized junction problem, with no assumption that its inverse is stable on noisy data.

## Recovering the initial light ray without differentiating the wave

In the null coordinates $s,t$ of [the vacuum triangle](../scalar/MASTER.md), the wall is $s=t$ and $0\le t\le s\le T_1$. Here $s$ is a ray label. Write $p(t)=\Phi_s(t,t)$, $I(t)=\int_0^t p$ and $\mathcal V(s,t)=U_w'(s)V_w'(t)V_{\rm KI}(r)/4$. Since $\dot Y=2gp-z+G(H+\beta)Y$, at zero initial field
$$
 I(t)=\frac12\left[y(t)+\int_0^t (z-G\beta Y)/g\,d\tau\right].
$$
Integrating $\Phi_{st}=-\mathcal V\Phi$ from the diagonal gives
$$
 \boxed{\Phi(s,t)=y(t)+I(s)-I(t)+
 \int_t^s d\xi\int_t^\xi \mathcal V(\xi,\eta)\Phi(\xi,\eta)\,d\eta .} \tag{2}
$$
The desired initial profile is $f(s)=\Phi(s,0)$. On a subtriangle of side $d$, the $n$th power of the integral operator on bounded functions has norm at most $\|\mathcal V\|_\infty^n d^{2n}/(2n)!$, by integrating the previous bound in $\xi-\eta$. Iteration therefore gives a unique solution on the whole compact triangle. Differentiation verifies both traces and the wave equation. In the forward direction replace $I$ by $f$ in (2) and replace the inner integral by $-\int_0^t$. Thus
$$
 I(s)=f(s)-\int_0^s d\xi\int_0^\xi \mathcal V(\xi,\eta)\Phi(\xi,\eta)\,d\eta .
$$

Equation (1) takes one derivative of $\theta$ to get $Y$. A continuous profile $f$ on the ray can be recovered from a continuously differentiable compatible $\theta$ on each smooth branch. Recovering $p$ takes another derivative. Such regularity for integrated variables alone does not guarantee a classical reconstructed metric, which uses second derivatives of the master field.

## A causal test at activation

For two solutions with the same initial matter and vanishing gravitational corner data let the difference in $f$ be $d t^n+O(t^{n+1})$, $n\ge2$. The scattered integral first contributes two powers later, and $Y=2g_i d t^n+O(t^{n+1})$. Equation (1) gives
$$
 \theta_1-\theta_2=
 -\frac{2 k^2 m}{9a_i^{7/2}(n+1)}d\, t^{n+1}+O(t^{n+2}).                  \tag{3}
$$
Indeed the difference in the matter variables starts at order $n+2$ or later by integration. With the [direct coefficients](FRONT.md) denoted by $C_0,j$ (so $C_0$ is $C$ in that note) and $A_0=-3\beta_i+(j-4)K_i/(6h_{m,i})$, the unique profile that hides the rate begins with
$$
 f(t)=\frac{9a_i^{7/2}C_0 A_0}{2k^2m}\,t^{j-3}+O(t^{j-2}).
$$
This means a **quadratic** incident profile for the later compensated preparation or a **fifth-order** one at the actual trigger. On the original quiet launch the required independent input is absent. A later dust return cannot cancel the initial response retroactively. This statement concerns the whole initial rate history. It gives no exclusion of a zero at a single later instant.

For the compensated case $f''(0)$ also determines the initial scalar part of the [tidal tensor](../reach/TIDES.md). The barred shift potential is $-Lw$. After removing the lapse the shift is $-Lw+T$. The initial shear derivative is therefore $A=\sqrt{a_i}\,f''(0)(D^2 Q_\ell)_{\rm TF}$ with the physical Hessian and one index raised. Here $w(0)=\dot T(0)=0$ and $\dot w(0)=2g_i f''(0)$. Substitution in the linear part of the exact cubic correction $-D_iD_j A^{ij}/18$ gives (3) at $n=2$. For zero independent waves, the freely chosen initial scalar tide in that local model is thus fixed to zero at linear order.
