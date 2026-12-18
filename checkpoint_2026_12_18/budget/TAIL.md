# Why a sharp cutoff costs so much

**Halving a sufficiently short tail approximately doubles the supporting mass and multiplies the clock cost by sixteen.** These limits hold for a fixed switch duration in a particular family of launches. They also give a tradeoff between the two requirements when the shape of the tail is free.

## Setup and result

Use the [full preparation](COST.md), the $c=1$ representative of the [switched metric](../synchronization/DESIGN.md), $k=440$, $f=1+r^2$, $N=\sqrt f$, $x=\arctan r$, $u=1/(2r^{3/2})$ and $\kappa_5^2=1$. The fixed time switch $q$ rises on $[-b,0]$ with $q',q''$ zero at the ends and bounded third derivative. Keep the backward light cone inside $4.67<r<4.69$. Initial displacement $p$ at $T=0$ is fixed for $x\ge x_L$, with $p_*=p(x_L)>0$. It vanishes for $x\le x_L-\eta$ and matches through order six. The velocity everywhere is $-p'$. Take $\eta\downarrow0$ at fixed $b$.

Write $J_i=\|p^{(i)}\|_{\infty,\rm tail}$ for $i=1,2$, and set $d=1+4k/(3f)$, $\pi_t=r^2/(3f)$. On the swept interval $I=[x_L-b,x_L]$ define
$$
 C_1=\frac13\int_I r^{3/2}f\,\frac{d}{1-\pi_t}|q'(x-x_L)|\,dx,\qquad
 C_2=\frac4{3g^2}\int_I f\,3d^2\,q'(x-x_L)^2\,dx.
$$

Let $M_s$ denote the infimum of the mass coefficient for static spherical matter with zero radial pressure satisfying the dominant energy condition (DEC) with either sign of the source. Let $M_o$ be the separate infimum for the padded free oscillators of [the cost calculation](COST.md) at differential gain $g$, period $32b$ and independently programmable radial phases. Both are per absolute marker amplitude at first order. Then
$$
 M_s=C_1 J_1[1+O(\eta)],\qquad M_o=C_2 J_2^2[1+O(\eta)] .
$$
Smooth radial majorants are allowed with arbitrarily small integrated excess. The error constants may depend on the fixed band, switch and geometry. The estimates are uniform in the completion, even for overshooting tails.

## Transport of the rapid gradients

For $s=-T$ write $A=\Phi$, $C=\Phi_T+\Phi_x$. The vacuum equations are $A_s=A_x-C$, $C_s=-C_x+VA$, with data $(p,0)$. The potential and its needed derivatives are bounded on this compact cone. Characteristic integration and Gronwall give $\|A\|+\|C\|=O(\|p\|)$ in supremum norm. In
$$
 C(s,x)=\int_0^s (VA)(v,x-s+v)\,dv
$$
use $dA/dv=2A_x-C$ along the integration line. Integrating the $VA_x$ term of $C_x$ by parts gives $C_x=O(\|p\|)$. Thus $A_x=p'(x+s)+O(\|p\|)$. Applying the same step to $VA_{xx}$ using $dA_x/dv=2A_{xx}-C_x$ gives $C_{xx}=O(\|p\|+\|p'\|)$ and $A_{xx}=p''(x+s)+O(\|p\|+\|p'\|)$.

Since $J_1\ge p_*/\eta$ and $J_1\le\eta J_2$ from the zero end, global norms obey $\|p\|=O(\eta J_1)$ and $\|p'\|=O(\eta J_2)$. In the stress formulas use $U=u A$ and $U_T+U_x+fU/r=u(C-fA/(2r))$. The latter cancellation removes the apparent extra derivative. In the coefficient order of [pulse.py](pulse.py), including both fluxes,
$$
 h=(0,-1-2k/f,-2/f,1/N,0,-1/N),
$$
$$
 S=q' u\,p'(x-T)h+O(\eta J_1),\qquad
 S_T=-q' u\,p''(x-T)h+O(\eta J_2).
$$
For the second estimate use $A_T=C-A_x$ and $C_T=C_x-VA$ before substitution. All fixed-band terms are within these remainders.

At any fixed $x$ the moving tail samples times within $\eta$ of $x-x_L$. For $i=1,2$,
$$
 \sup_{-b\le T\le0}|q'(T)p^{(i)}(x-T)|
 =|q'(x-x_L)|J_i+O(\eta J_i)
$$
uniformly. Extend $q'$ by zero and use its Lipschitz bound. If the maximizing derivative is missed because its time is outside the cell, the displayed leading value is already of error size. The supremum is taken **before** integrating in radius. Its leading contribution occupies a region of width $b$, even as $\eta$ vanishes.

## Angular maxima and sharpness of the mass coefficients

For $h$ the [three squared norm bounds](../synchronization/DESIGN.md) are $3d^2,4k/(3f),8k(k-3)/(15f^2)$. The first dominates and is attained at a pole. The [tilted null test](DEC.md) reduces for $h$ to the exact two-sign density $\rho=d/(1-\pi_t)$. In detail the radial stress and radial flux vanish, the least signed Fourier coefficient is $1+80/f>4.47$, and $22.8<f<23$. With $w=k/3$, $\beta=1/(f\pi_t\rho)$ and $K_0=\rho-w\beta$, one has $\rho>38.8$, $K_0>38$, $d+w/(fK_0)<27$ and $2w(\beta+1/(fK_0))<1.40$. These imply the sufficient conditions implemented in `exact_pole`. The required density is Lipschitz in the six components because it is a maximum of bounded linear functionals with denominators at least $1-\pi_t$. The Frobenius norm also has this continuity. The supremum estimates therefore apply to both. Multiplying by $2r^3 f/3$ and integrating gives $C_1$ and the speed lower bound $C_2$.

To attain the latter to leading order, center each oscillator phase at $T_c(x)$ within $O(\eta)$ of $x-x_L$ clipped to $[-b,0]$. Smooth approximations suffice. In the [two oscillator construction](COST.md) replace $-b/2$ by $T_c$ and use $\cos(\Omega b)$ as the gate threshold. Choose the first amplitude from the supremum of $\|S_T\|/\cos(\Omega(T-T_c))$ divided by $\Omega g$. The cosine is positive throughout the cell and $1+O(\eta^2)$ on the moving tail. Other times contribute at most $O(\eta J_2)$ to this supremum. The second amplitude costs $O(J_1^2)$ in energy. The stress margin is $O(J_1)$. Hence both are subleading. This step allows spatially assigned phases. The finite numerical comparison uses a common phase.

## The optimal tradeoff between the two costs

Impose a cap $\eta J_1/p_*\le a$ with fixed $a>1$. Then
$$
 \boxed{\lim_{\eta\downarrow0}\frac{\eta^2}{p_*}\inf J_2=
 \begin{cases}
 a^2/(a-1),&1<a<2,\\
 4,&a\ge2 .
 \end{cases}}
$$
Indeed the scaled velocity $v(z)=\eta p'(x_L-\eta+\eta z)/p_*$ integrates to one, starts at zero and ends at $O(\eta)$. With $c=\eta^2J_2/p_*$ it is at most $\min(a,cz,c(1-z))+O(\eta)$. That trapezoid has area $c/4$ when $c\le2a$ and $a-a^2/c$ otherwise. This also proves the unrestricted lower bound $4$ from the triangle alone.

For attainability choose a slightly smaller cap above one. Compress the unit-area trapezoid (or triangle) into an interior subinterval, renormalize its area and smooth by positive convolution with still smaller support. The cap and slope increase arbitrarily little. Integrate to get the scaled displacement. Near $z=1$ add its required endpoint jets
$$
 \chi(z)\sum_{j=1}^6 \frac{p^{(j)}(x_L)}{p_* j!}\eta^j(z-1)^j
$$
with a fixed smooth cutoff equal to one there and zero near zero. This costs $O(\eta)$ in both derivative norms. Take $\eta$ small before exhausting the cap slack. No monotonicity is assumed since the fixed right derivative can be negative. The infimum of $\eta J_1/p_*$ alone tends to one by taking $a\downarrow1$. Exact saturation at finite width is excluded by the zero initial slope.

Thus the best clock coefficient is $16 C_2 p_*^2$ in front of $\eta^{-4}$. Constraining the support to approach its own best coefficient $C_1p_*$ forces the scaled clock cost to diverge. A cap of $1.5$ gives a clock penalty of $(4.5/4)^2$ compared with the unrestricted infimum. The statement concerns two different budgets for the same shape.

## Numerical test

At $b=2.4\times10^{-5}$, $g=1$, $p_*=0.00091365203336$, the separate optimal coefficients are about **2.7632** and **87,014.48**. The sampled beta continuation has limiting scaled derivative norms $2.9326171875$ and $13.17670578$. Its predicted coefficients are **8.10341** and **944,246.18**. The following ratios divide the scaled estimates by these latter predictions. The clock column uses the pole speed lower bound.

| Tail / reference width | Steps | Static DEC ratio | Clock ratio |
|---:|---:|---:|---:|
| 0.0200 | 160 / 200 | 1.687 | 1.177 |
| 0.0100 | 240 / 320 | 1.323 | 1.042 |
| 0.0050 | 480 | 1.147 | 1.015 |
| 0.0025 | 800 and 1200 | — | 1.006 |

At the smallest tail, doubling resolution from 400 would still leave few samples across the cutoff. Comparing 800 with 1200 gives a difference below $2\times10^{-6}$ in the clock ratio. The slower convergence of the static ratio illustrates why the asymptotic formulas cannot replace the finite calculation. Taking $b\downarrow0$ first with a fixed profile gives a different problem.

[Numerical controls](check_tail.py) · [Algebra checks](check_tradeoff.py) · [Full finite costs](COST.md)
