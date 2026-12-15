# Vanishing field contrast at a critical homogeneous shell

The [quiet sphere construction](FIELD.md) can approach an exactly homogeneous solution while keeping the angular shape at fixed low degrees. At the limit the homogeneous shell contracts on both sides of an instant of rest. In arbitrarily nearby analytic data, material at the pole briefly expands, then contracts just as the total rest volume begins to grow. The total volume subsequently turns back down. There is also a **boundary of the polar region with two turns**. Its angular radius can be calculated to leading order.

This concerns data near a degenerate homogeneous event with free local bulk data. The perturbations approach zero in every fixed spatial $C^m$ norm. The duration and the size of the effect also approach zero. There is no instability claim about the nondegenerate first minimum of the original launch.

## Limiting data and scaled preparation

Use [the local evolution](LOCAL.md), the same fixed spectrum, mass diagnostic and the two initial constraints (2) of [FIELD.md](FIELD.md). Keep $u_p=0.001$ and $\phi_p=0.006$. Now use a small parameter $\delta>0$ and set
$$
 a_1=10^{-5},\qquad A=a_1\delta,\qquad \epsilon=\delta^3,\qquad
 H=-h\epsilon^2,\qquad z=\sin^2\chi .
$$
The profile is $\phi=\phi_p+A(z-sz^2)$. Its angular polynomial has degree four for every $\delta$. The compensated $u$ remains analytic with positive square root. Write $e,p_p,r,R,M$ in the following constants for their limiting values at $\delta=0$. They are independent of $s$. Define
$$
\begin{aligned}
 J_* &=-6(1+e)u_p V_\phi(\phi_p),\qquad
 C_*=-6(1+e)a_1 V_\phi(\phi_p),\\
 k_{\rm off}&=6r a_1 u_p(2+5e+3p_p),\qquad
 k=k_{\rm off}+6r a_1 u_p M/(4R),\\
 b&=J_*+3k\delta/4 .
\end{aligned}
$$
In particular $0<J_*<0.000049$, $0<C_*<5\,10^{-7}$ and $k>0.0014$. Constraint (2) gives $r,R$ differing from their limiting values by $O(\delta^3)$.

At zero contrast, the initial expansion and its first derivative vanish everywhere and $\mathcal D^2\Theta=-J_*<0$. Thus the homogeneous scale has a stationary inflection, with negative expansion for sufficiently small nonzero proper times on either side. The homogeneous solution conserves $a^4[H^2+a^{-2}-e(2+e)]$ by $\dot e=-3H(e+p)$ and $\dot H=\mathcal L-a^{-2}-2H^2$. No division by $H$ is used. With the specified round reference metric and homogeneous starting data the evolution stays homogeneous by symmetry.

## Two exact root conditions still have a regular limit

Write $\mathcal B(\tau)=V_{\rm rest}'(\tau)/(3V_0)$ and $x=\tau/\epsilon$ as in the previous construction. Analytic dependence on the parameters lets us extend the scaled equations through $\delta=0$. First,
$$
 \Theta(\epsilon x,0)/\epsilon^2
 =-h+bx-(J_*+k\delta)x^2/2+O(\delta^3).                         \tag{1}
$$
Indeed the initial first derivative is exactly $b\epsilon$. For the initial second derivative the term in (4) of FIELD has a constant part and a part linear in the profile amplitude since $\Delta\phi|_p=6rA$. The shifts of $r,R$ cost $O(\delta^3)$ and $H=O(\delta^6)$ in the local derivative formula. All Taylor remainders here and below admit the corresponding derivatives in the bounded rescaled variables.

For the total we divide by an extra $\delta$, since the field amplitude now vanishes. Initially $\mathcal B(0)=-h\epsilon^2$ and $\mathcal B'(0)=b\epsilon+\langle D_0\rangle+3H^2$ by the exact acceleration and volume identities. Equation (1) of FIELD gives
$$
 \frac{\mathcal B(\epsilon)}{\epsilon\delta}
 =-C_*(3/4-5s/8)+O(\delta).
$$
The apparent denominators are removable by the analytic Taylor series. At $x=1$ the two scaled equations have a common zero at $\delta=0$ for $h=J_*/2$ and $s=6/5$. The derivative in these parameters is diagonal with entries $-1$ and $5C_*/8$. This gives analytic $h,s$ for which $\Theta(\epsilon,0)=\mathcal B(\epsilon)=0$ **exactly**, and
$$
 h=J_*/2+k\delta/4+O(\delta^3),\qquad s=6/5+O(\delta).
$$
The solution data approach the homogeneous data at fixed spatial regularity, including the initially quiet canonical positions. Local analytic dependence applies at $\delta=0$ on a common small time interval for the fixed spectrum. The same parameter argument applies to the analytic normal extension near the wall. No control away from this neighborhood is implied.

## Opposite signs in the shorter time interval

The average of the initial second derivative of expansion is $-J_*+O(\delta^2)$. To see this, the force divergence integrates to zero and the terms proportional to the spatially constant $H$ are $O(\delta^6)$. In $\partial_t\mathcal L$ all first-order spatial terms have constant coefficients multiplying $z-(6/5)z^2$ or its Laplacian. Both have zero mean. Indeed $w,\dot w=O(\delta^2)$ and at first order $\delta u=-V_\phi(\phi_p)\delta\phi/u_p$ from the density compensation. Thus also $\mathcal B''(0)=-J_*+O(\delta^2)$ since the extra volume factors cost at least one power of $H$. Eliminating the first derivative using the exact root at $\epsilon$ gives
$$
 \frac{\mathcal B(\epsilon x)}{\epsilon^2}
 =(x-1)\left[h+\frac{x}{2}\mathcal B''(0)+O(\delta^3)\right].
$$

Resolve the turns by setting
$$
 x=1+\delta y,\qquad z=\delta^4\zeta.
$$
For bounded $y,\zeta$ with $\zeta\ge0$,
$$
\boxed{\begin{aligned}
 \frac{\Theta(\epsilon x,\delta^4\zeta)}{\delta^8}
   &=-ky/4-J_* y^2/2-C_*\zeta+O(\delta),\\
 \frac{\mathcal B(\epsilon x)}{\delta^8}
   &=+ky/4-J_* y^2/2+O(\delta).
\end{aligned}}                                                        \tag{2}
$$
For the first equation use (1) and $D_0(z)=-C_*\delta z+O(\delta^2 z+\delta z^2)$ in the initial first derivative. This contributes $\epsilon xD_0(z)$ to $\Theta$. Higher time derivatives are regular in $z$ at the pole by radial analyticity, so replacing $z$ by zero in the second time derivative costs at most $O(\epsilon^2z)$ in $\Theta$. The two quotients are jointly analytic in the new variables through $\delta=0$. The synchronized slice volume rate has the same leading expression as the total rest volume rate because their normalized difference is $O(\epsilon^3)$.

At the pole the material volume has a minimum near $y=-k/(2J_*)$, then a maximum at $y=0$. The total rest volume has a minimum at $0$ and a maximum near $y=+k/(2J_*)$. Every one of these extrema is simple for sufficiently small positive $\delta$ by the limiting slopes. Each nonzero leading time in $y$ has an $O(\delta)$ correction. In the region $0\le\zeta\le1$, all the elements expand on $-2\le y\le-1$ and contract on $1\le y\le2$. Both totals do the reverse. For the decoupled comparison of FIELD with the same starting parameters, the first numerator in (2) instead has leading term $(k-k_{\rm off})\delta^7/2$, positive throughout these windows.

## Where the two polar turns meet

The limiting local polynomial in (2) reaches its maximum at $y_c=-k/(4J_*)$. There it vanishes at
$$
 \zeta_c=\frac{k^2}{32J_* C_*}.
$$
Solve the two equations given by the scaled local expansion and its $y$ derivative both vanishing. Their limiting Jacobian determinant in $(\zeta,y)$ is $C_*J_*>0$. Hence there is a fold of the turning times at $\zeta_c(\delta)=\zeta_c+O(\delta)$ and $y_c(\delta)=y_c+O(\delta)$. In any fixed interval $0\le\zeta\le\zeta_c+d$ with $d>0$, choose a bounded $y$ interval containing the vertex and both roots at $\zeta=0$ strictly inside. The local polynomial is negative at the time endpoints, has negative second derivative in $y$, and decreases strictly with $\zeta$. These properties persist for the rescaled solution. Thus two turns occur inside the cap, a double zero occurs at its edge and there are no turns just outside in this window. There could be other regions elsewhere on the sphere.

The initial angular radius of this cap around each pole is
$$
 \chi_c=\arcsin(\delta^2\sqrt{\zeta_c(\delta)})
       =\delta^2\sqrt{\zeta_c}+O(\delta^3).
$$
At the stated central mass diagnostic and $T=6$, $N=16384$, [the checker](check_near.py) gives $k/(2J_*)\simeq15.6530$ and $\sqrt{\zeta_c}\simeq55.3418$. The coefficients describe a limit and the proof supplies no numerical cutoff in $\delta$. The shrinking cap results from selecting a narrower range of field values around a smooth extremum. The initial field wavelength is fixed. Neither a prepared material history nor an increase in angular frequency is needed here. The original incoming pulse and a globally specified gravitational solution remain open.
