# The least initial master-field energy with a quiet front after cutoff

How much wave data must be stored inside the donor to deliver the required signal? Fix the scalar harmonic and the interior wave from [transmission through the dust](TRANSMISSION.md). We minimize a positive quadratic energy of the linear master equation on the initial interior slice. The result is a **flux integral plus one endpoint cost**. One can compute the infimum without reconstructing a complete earlier wave.

The class allows arbitrary compatible interior position and velocity at cutoff. It requires silence on the specified front only from cutoff onwards. Extending that silence into the past is a stricter preparation and generally raises the cost. Neither class imposes an emission mechanism. The functional here measures the master field in the adopted normalization. It has no established conversion to energy spent by a source.

## The initial triangle

Use $T_i=0$ at last emission by the donor, $\chi=\arctan r$, $U=T_i-\chi$, $V=T_i+\chi$. Take
$$
 U_0=U_i(0),\qquad U_1=U_i(S),\qquad V_0=V_i(0),\qquad
 \chi_0=-U_0,\qquad \chi_1=-U_1,\qquad V_c=\chi_0,
$$
where the arguments $0,S$ are **donor proper times from the first crossing** in the transmission calculation. Assume $0<\chi_1<\chi_0<\chi_{\rm dust}(T_i=0)$ and $V_0>V_c$ as in the [timing calculation](DELAY.md). The initial band $\chi_1\le\chi\le\chi_0$ lies beneath two null sides meeting at $\chi_c=(\chi_1+\chi_0)/2$.

Write $F(U)=f_i(\tau(U))$ for the required profile on $V_0$. Impose $\Phi(U_0,V)=0$ for $V_c\le V\le V_0$, with $F(U_0)=0$. On $[U_0,U_1]\times[V_c,V_0]$, integrate the wave equation
$$
 \Phi_{UV}=-\mathcal V\Phi/4,\qquad
 \Phi(U,V)=F(U)+\int_{U_0}^{U}\!d\xi\int_V^{V_0}\!
            \frac{\mathcal V}{4}\Phi(\xi,\eta)\,d\eta .
$$
The potential in the integral is evaluated at $(\eta-\xi)/2$. Iteration converges by the bounded-kernel rectangle estimate in the transmission calculation. This fixes $H(U)=\Phi(U,V_c)$, the top null side of the initial triangle. The other side, $G(V)=\Phi(U_1,V)$ on $\chi_1\le V\le V_c$, is **free** apart from $G(V_c)=H(U_1)$ in the finite-energy class.

Indeed given $G$, the triangle $U_0\le U\le U_1$, $-U\le V\le V_c$ is reconstructed by the same estimate with
$$
 \Phi(U,V)=H(U)+G(V)-H(U_1)
 -\int_U^{U_1}\!d\xi\int_V^{V_c}\!\frac{\mathcal V}{4}\Phi(\xi,\eta)\,d\eta .
$$
The rectangle of integration remains in the triangle. Evaluating the field and its $T_i$ derivative on the bottom slice supplies the band data. Trace agreement across $V_c$ ensures that adjoining the two wave solutions introduces no delta function in $\Phi_{UV}$. For instance a transverse derivative jump across $V_c$ is allowed at finite energy. The construction below also addresses smooth matching.

## Energy and the sharp answer

For a real mode put $k^2=\ell(\ell+2)$ and define
$$
 \mathcal V=(k^2+3/4)\csc^2\chi-\tfrac14\sec^2\chi,\qquad
 S_d=(2\sin\chi\cos\chi)^{-1},\qquad D=\partial_\chi+S_d,\qquad
 W=k^2\csc^2\chi.
$$
Here $\mathcal V=S_d^2-S_d'+W$ is the pure anti-de Sitter [scalar potential](../return_wave/GEOMETRY.md). The subscript $d$ distinguishes the deformation from the duration $S$. With $P=\Phi|_{T_i=0}$ and $Q=\partial_{T_i}\Phi|_{T_i=0}$ let
$$
 E=\frac12\int_0^{\chi_{\rm dust}(0)}
       \left[Q^2+(DP)^2+WP^2\right]\,d\chi .
$$
We may take the exterior of the band toward the dust to be silent at cutoff. Extra data there consistent with the same quiet front can only increase the initial energy. Require the regular center condition. The finite-energy class includes continuous, piecewise smooth $P$ with square integrable $DP,\sqrt W P$ and square integrable $Q$, and permits limits in this norm.

Let $u$ be the positive [regular static solution](STATIC.md) of $u''=\mathcal V u$ and $Z=u'/u+S_d$. The sharp value is
$$
 \boxed{\displaystyle
 E_{\min}=\int_{U_0}^{U_1}
 \left[\left(H'-\tfrac12 S_d H\right)^2+\frac W4H^2\right]_{\chi=(V_c-U)/2}dU
 +\frac12 Z(\chi_c)H(U_1)^2 .}
$$
It is positive for nonzero required data. Vanishing top flux would force $H=0$, and the wave equation with zero bottom and front data would then give $F=0$ on the upper rectangle. The energy is quadratic in the chosen perturbation amplitude. If the smoothed profiles converge with their first derivatives on a fixed segment, the energy converges by continuity of the rectangle integral and its first derivatives. Thus a divergent third derivative can coexist with a finite cost in this norm.

### Why the free side costs only an endpoint

Let $e$ be the integrand of $E$ including the half, at any time. The current $j=-\Phi_{T_i}D\Phi$ satisfies $\partial_{T_i}e+\partial_\chi j=0$. The outgoing fluxes from the initial triangle are $(e+j)dU/2$ on its top and $(e-j)dV/2$ on its other side. The first gives the integral in the box. The second is
$$
 \int_{\chi_1}^{V_c}
 \left[\left(G'+\tfrac12 S_d G\right)^2+\frac W4G^2\right]_{\chi=(V-U_1)/2}dV .
$$
The two add up to the initial band energy. Set $b(\chi)=P(\chi)$ for $0<\chi\le\chi_1$ and $b(\chi)=G(U_1+2\chi)$ for $\chi_1\le\chi\le\chi_c$. They agree at $\chi_1$. The second flux plus the energy inside $\chi_1$ equals
$$
 \frac12\int_0^{\chi_1} Q^2 d\chi+
 \frac12\int_0^{\chi_c}\left[(Db)^2+W b^2\right]\,d\chi .
$$
With $\lambda=u'/u$, the static equation gives
$$
 (Db)^2+W b^2=(b'-\lambda b)^2+(Z b^2)' .
$$
The center term vanishes. In particular $Z=O(1/\chi)$ and $b(0)=0$, with $|b(\chi)|^2/\chi\le\int_0^\chi |b'|^2\to0$ since the energy controls $b'$ there. The upper endpoint is fixed. Choose $Q=0$ below $\chi_1$ and $b=H(U_1)u/u(\chi_c)$ throughout. The two nonnegative remainders vanish and the reconstructed band gives equality in the finite-energy class. The flux identity extends to that class by approximation, or by applying the rectangle formulas with square integrable trace derivatives.

### Cost of imposing an earlier silent front

Continuing the upper rectangle formula down to $V=\chi_1$ with $\Phi(U_0,V)=0$ even **before** cutoff prescribes a particular side $G_q$. It also fixes the entire Cauchy band. Let $b_q(\chi)=G_q(U_1+2\chi)$ above $\chi_1$. Minimizing only over the remaining tail below the band now gives
$$
 E_{\rm band}+\tfrac12 Z(\chi_1)P(\chi_1)^2
 = E_{\min}+\frac12\int_{\chi_1}^{\chi_c}(b_q'-\lambda b_q)^2\,d\chi .
$$
The two optima agree exactly when the supplied side follows the regular static profile. The [numerical method](transport.py) evaluates the extra cost as the side flux plus the tail cost minus the endpoint at $\chi_c$.

### When smoothness raises the required cost

Differentiating the quiet continuation gives
$$
 G_q'(V_c)=-\int_{U_0}^{U_1}\frac{\mathcal V((V_c-U)/2)}{4}H(U)\,dU .
$$
The optimizing side instead has $G_*'(V_c)=\lambda(\chi_c)H(U_1)/2$. For a nonzero $H$ of one sign these derivatives **cannot agree**. The potential is strictly positive in this collar since $r<4.7$ and $k^2\ge8$. The static solution has $\lambda>0$ there. The integral term is therefore strictly opposite in sign to $H$, whereas the static slope has its sign or is zero. This proves a strict cost for the additional quiet past in this case. The test is sufficient and does not require a sign assumption elsewhere.

Smooth matching at $V_c$ fixes $G'(V_c)=G_q'(V_c)$ even if the earlier extension is left free. This follows by integrating $\Phi_{UV}$ along $V_c$ from the quiet front, where $\Phi_V=0$. Whenever the derivatives differ the finite-energy optimum cannot be attained with smooth data. The mismatch also forces a quantitative penalty. Set
$$
 q=b'-\lambda b,\qquad A=|2G_q'(V_c)-\lambda(\chi_c)H(U_1)|,\qquad L=\chi_c-\chi_1 .
$$
If $|q'|\le M$ on the side $\chi_1<\chi<\chi_c$, the endpoint $|q(\chi_c)|=A$ forces $|q(\chi_c-x)|\ge\max(A-Mx,0)$. The square in the energy identity then gives
$$
 \boxed{E-E_{\min}\ \ge\ \frac{A^3-\max(A-ML,0)^3}{6M}}
$$
for $M>0$, with limit $A^2L/2$ for $M=0$. The bound is on the radial derivative of the departure from the static relation along that null side. No numerical value of $M$ is imposed by the master equation alone.

## What smooth data can attain

For smooth $F$ flat at its start, the same value is an infimum among smooth data supported strictly inside the donor, with the required history held fixed. To see this, near $V_c$ replace the optimal $G$ by $G_q$ on a strip of width $\delta$, blending over another strip of width $\delta$ with cutoff derivative $O(1/\delta)$. The values agree at $V_c$, so the change is $O(\delta)$ with bounded first derivative. The energy excess tends to zero. By uniqueness on subrectangles, the two solutions join smoothly across $V_c$. Near the initial outer edge the prescribed flat start and the quiet continuation make the band data flat, allowing extension by zero.

At $\chi_1$, extend the smooth band data a short distance inward and blend to the static tail and zero velocity in a second strip. The position values match, so again the derivative stays bounded for each fixed first blend as the second width shrinks. This modifies no data on the band. The regular tail $u=O(\chi^{\ell+3/2})$ can also be cut off near zero with vanishing energy error. Taking the strip limits in this order proves sharpness without requiring exact smooth matching by the finite-energy minimizer. Finite-regularity gates and the clamped join need their own regularity conditions. The argument does not give a smooth realization of a nonsmooth target.

The [symbolic checker](check_minimum.py) tests the physical static equation, local conservation, both flux signs and the endpoint square. A separate manufactured wave $\Phi=T_i\chi^2$ with test potential $2/\chi^2$, $S_d=1/(2\chi)$ and $(\chi_1,\chi_0)=(1,3)$ checks the integrated identity exactly. For this test alone the band energy is $121/5$ and optimizing the free side and tail saves $31/10$.
