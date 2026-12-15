# A local bounce test and an obstruction to freezing bulk gravity

**Two results.** A density disturbance on the shell cannot in general be studied by holding the projected bulk gravity fixed. On the specified background, setting all three longitudinal-gauge perturbations of the projected Weyl tensor to zero around the bounce forces the scalar metric and total stress perturbations to vanish there. Separately, there is a finite bound on how much the combined driving of the local expansion can change while preserving a local minimum. That test requires control along the evolution. Whether initial perturbations satisfy it requires the coupled solution.

## Geometric input

Use the [outer shell junction conventions](JUNCTION.md) in a vacuum bulk with unit AdS radius. Let $g$ be the induced metric, $T$ the matter stress in tension units excluding the tension itself, $S=T-g$, and $K=-3S+(\operatorname{tr}S)g$. With $N$ the unit spacelike bulk normal set $W_{ab}=-C^{(5)}_{aN bN}$, minus the electric Weyl projection. The contracted Gauss equation reads
$$
R^{(4)}_{ab}=-3g_{ab}+(\operatorname{tr}K)K_{ab}-K_{ac}K^c{}_b+W_{ab}.
\tag{1}
$$
Here $W$ has zero trace. On the closed homogeneous background define
$$
r=1+e,\qquad w=e+p,\qquad \rho_W=3\mu/a^4 .
$$
Here $r$ abbreviates the density factor and $w$ is the enthalpy denoted by $h$ in the material calculation. The background has $W^0{}_0=-\rho_W$ and isotropic Weyl pressure $\rho_W/3$. The [material law](../../checkpoint_2026_12_13/bath/ACTION.md) gives $e=V+u^2/2+R$, $p=-V+u^2/2+R/3$, $u=\dot\phi$. We work after the shoulder with no further external loading. In particular
$$
\dot e=-3Hw,\qquad \dot H=a^{-2}-2\rho_W/3-3rw .
$$

## Scalar constraints and the missing datum

Use the longitudinal induced metric $-(1+2AY)dt^2+a^2(1-2\Psi Y)\gamma_{ij}dy^idy^j$ and the [harmonic convention](JUNCTION.md) $\widehat D^2 Y=-\lambda Y$, $\lambda=\ell(\ell+2)$, $\ell\ge2$. Write $h=-\dot\Psi-HA$, $d=(3-\lambda)/a^2$, and $\delta T^0{}_i=J\widehat D_iY$. Define
$$
\delta W^0{}_0=-\delta\rho_W Y,\quad
\delta W^0{}_i=J_W\widehat D_iY,\quad
\delta W^i{}_j=(\delta\rho_W/3)\delta^i{}_jY+a^{-2}\pi_W Q^i{}_j .
$$
Coefficients refer to this fully fixed scalar gauge. There is no linear matter anisotropic stress. In the Einstein tensor obtained from (1) the local part has density $3e(2+e)$, pressure $6rp+3e^2$ and linear momentum $6rJ$. The constraints and trace are
$$
\begin{aligned}
6Hh+2d\Psi &=6r\delta e+\delta\rho_W,\\
2h&=6rJ+J_W,\qquad \Psi-A=\pi_W,\\
\dot h+4Hh-\dot H A+\frac{2d\Psi+\lambda A/a^2}{3}
&=(1-2e-3p)\delta e-3r\delta p .
\end{aligned}\tag{2}
$$
The last line varies $R^{(4)}/6=e-3p-e^2-3ep$ at an isotropic rest background. For instance, the spatial Ricci scalar varies by $4d\Psi Y$ and the lapse Laplacian contributes $2\lambda AY/a^2$ to the four-dimensional scalar. The constraints imply $2d\Psi=6r(\delta e-3HJ)+\delta\rho_W-3HJ_W$. At $H=0$, the two density variations themselves are invariant under a time shift because both background densities have vanishing derivative.

Taking the divergence, or differentiating (2) and using [material conservation](MATERIAL.md), gives
$$
\begin{aligned}
\dot{\delta\rho_W}+4H\delta\rho_W-4\rho_W\dot\Psi-\lambda J_W/a^2&=0,\\
\dot J_W+3HJ_W+(\delta\rho_W+4\rho_W A+2d\pi_W)/3
&=-6w(\delta e-3HJ).
\end{aligned}\tag{3}
$$
The spatial divergence of $Q^i{}_j$ gives $2(3-\lambda)\widehat D_jY/3$. The quadratic stress term contributes the source in the second line. No evolution equation for $\pi_W$ follows from these two identities. A solution of the five-dimensional problem must supply the missing information.

### What fails if the Weyl perturbations are set to zero?

Suppose $\delta\rho_W=J_W=\pi_W=0$ on an open time interval containing the turn. Equation (3) requires $\dot\Psi=0$ because $\rho_W>0$. Now $A=\Psi$ and (2) gives $\delta e-3HJ=d\Psi/(3r)$. A nonzero $\Psi$ would require
$$
\lambda-3=\frac{2\mu r}{a^2 w}
\tag{4}
$$
throughout that interval. The right side has a strictly negative derivative at the turn. To see this, $w>0$ and $\dot w_b=\dot p_b$ there. For scalar force $F=-g Z_N/c^4$ on this branch with $c=a/4.7$ and coupling $g=\sqrt8$ (here a scalar coefficient),
$$
\dot p_b=2u_b(F_b/3-V'(\phi_b))>0 .
$$
The [pressure calculation](MATERIAL.md) gives this sign directly. Its key estimates are $u_b>0$, $-V'(\phi_b)>0.007925$ and $F_b>-0.0164$. The last inequality follows from $Z_{N,b}\le 4(0.001076/0.8868)+0.000162$ and $c_b>0.966$ for both the original spectrum and [the specified mixtures](../../checkpoint_2026_12_14/net/SPECTRA.md). Since $\dot r_b=\dot a_b=0$, (4) is impossible. Hence $\Psi=A=0$ and (2) implies $J=\delta e=\delta p=0$ throughout the interval. Internal variations whose total stress vanishes are outside this exclusion.

There is also an instantaneous diagnostic. If all three Weyl perturbations vanish **only at the turn**, the derivative demanded by (3) is
$$
\dot J_W=-\frac{2[2\mu r-a^2w(\lambda-3)]}{ra^4}\Psi .
$$
Since $w=u^2+4R/3\le2(e-V)<0.00102$, $\mu>9.391$, $a\le4.7$, $1\le r<1.016$, the positive coefficient after removing the minus sign exceeds $0.0048$ for $2\le\ell\le27$, and $0.075$ for $\ell=2$. This is a compatibility condition on any such instant, with no guarantee those data extend to a bulk solution. The obstruction concerns freezing **all** the longitudinal-gauge Weyl perturbations. It does not exclude a vanishing anisotropic part by itself.

## Which local event is a bounce?

Use the material number current $nU^a$, $\nabla_a(nU^a)=0$, and $D=U^a\nabla_a$. Put $\Theta=\nabla_a U^a/3$. Then $D\log(n^{-1/3})=\Theta$. A crossing from negative to positive $\Theta$ is a local minimum of this volume scale. It need not be simultaneous across the shell. For $U_i=v\widehat D_iY$,
$$
\Theta=H+h_vY,\qquad h_v=h-\lambda v/(3a^2).
$$
The energy frame has velocity potential $J/w$, in general different from the material $v$. Its expansion concerns another congruence.

The displayed expression for $h_v$ uses zero shift. With the [induced shift](MATERIAL.md) $B_4$, replace $v$ by $v-B_4$. Both $v$ and $B_4$ acquire the same time shift.

For a smooth family of solutions near a homogeneous turn $b$, $\dot H_b>0.00226$ implies a nearby simple zero by the implicit function theorem. The coordinate shift has coefficient $-h_v/\dot H$ there. A quantity $X$ evaluated at this shifted event has variation
$$
\delta X_*=\delta X-\dot X\,h_v/\dot H .
$$
This combination is invariant under a time shift since $\delta X\mapsto\delta X-\dot X\,T$ and $h_v\mapsto h_v-\dot H\,T$. Thus the scalar clock reads $\delta\phi_*=\delta\phi-u h_v/\dot H$. For $X=n,e,\rho_W$ the correction vanishes. None of these tests divides by $H$.

Differentiating $\Theta$ in proper time and shifting to the event gives $\delta(D\Theta)_*=\dot h_v-A\dot H-\ddot H h_v/\dot H$. At $b$, $\ddot H=-3r\dot p$. Equations (2) then give
$$
\delta(D\Theta)_*=-(1+4e+3p)\delta e-3r\delta p_*-\delta\rho_W/3
-\frac{\lambda}{3a^2}(A+\dot v).
\tag{5}
$$
For the material, $(4R/3)(A+\dot v)=F(\delta\phi+uv)-(\delta R+\dot R v)/3$. For the energy frame substitute $v=J/w$ and $w(A+\dot v)=-(\delta p+\dot p\,v)$. The lapse and velocity derivative enter through physical acceleration. The Weyl anisotropic part still affects the history even though it is absent explicitly from (5).

## Exact cross-check and a finite persistence criterion

For any smooth unit timelike wall congruence $U$, define $e=T_{UU}$, $p$ as one third of the spatial stress trace, and $q_i=-T_{Ui}$ in its orthonormal frame. Define $\mathfrak a^a=DU^a$ and use the full contractions $\sigma^2=\sigma_{ab}\sigma^{ab}$ and $\omega^2=\omega_{ab}\omega^{ab}$ for shear and vorticity. Equation (1) has $K_{UU}=1-2e-3p$, $K_{Ui}=3q_i$, spatial trace $-3(1+e)$. Thus $R^{(4)}_{UU}=3(e+3p+2e^2+3ep)-9q^2+W_{UU}$ even with spatial anisotropic stress. The timelike Raychaudhuri identity becomes
$$
D\Theta=\mathcal S-\Theta^2,\qquad
\mathcal S=-e-3p-2e^2-3ep+3q^2-W_{UU}/3+
\frac{\nabla_a\mathfrak a^a-\sigma^2+\omega^2}{3}.
\tag{6}
$$
Here $\nabla$ is the wall connection. The flux, shear and vorticity squares start at second order. The linearized acceleration divergence is $-\lambda(A+\dot v)Y/a^2$. Evaluating (6) at $\Theta=0$ reproduces (5).

**Finite comparison.** Match proper time along a smooth material worldline to a reference homogeneous clock at $s=-0.1$, with $s=0$ the reference minimum. Let $\mathcal S_0=\dot H+H^2$. Assume the solution exists on $[-0.1,5.5]$ and
$$
|\Theta(-0.1)-H(-0.1)|\le0.00002,\qquad
|\mathcal S-\mathcal S_0|\le0.00015\quad\text{throughout}.
$$
Then there is exactly one local volume minimum on this interval. It lies in $|s|<0.06$, and expansion lasts to the **reference** endpoint $s=5.5$. The test applies separately to every worldline obeying the bounds.

For example, sufficient source tolerances in the material frame are
$$
|e-e_0|\le0.00004,\quad |p-p_0|\le0.000015,\quad
|W_{UU}-\rho_{W,0}|\le0.00009,\quad
9q^2+|\nabla_a\mathfrak a^a|+\sigma^2+\omega^2\le0.00008.
$$
This follows by expanding (6) with $|p_0|\le e_0<0.016$. The subscript zero denotes the reference at the matched proper time.

To prove persistence put $x=\Theta-H$. Then $Dx=\mathcal S-\mathcal S_0-2Hx-x^2$. Before the minimum $|H|\le0.01332(0.1)$ from the geometric upper bound on $\dot H$. Use barriers $\pm[0.00002+0.000152(s+0.1)]$ on this interval. At contact the derivative of $x$ points inward relative to the barriers because
$$
0.00015+2(0.001332)(0.000036)+0.000036^2<0.000152 .
$$
For $0\le s\le5.5$, $H\ge0$ and the new barriers $\pm B(s)$ with $B(s)=0.000036+0.000152s$ suffice since $0.00015+B(5.5)^2<0.000152$.

Before the turn [the homogeneous bound](../../checkpoint_2026_12_13/bath/TURN.md) gives $\dot H>0.00226$ on this short window. The [expansion estimates](../../checkpoint_2026_12_14/tensor/ECHO.md) give $\dot H>0.001$ through $s=0.1$, $\dot H>0.00033$ through $0.48$, and $H>0.00027s$ thereafter through $5.5$. Hence $\Theta$ is negative at $-0.06$ and positive at $0.06$. At every possible zero through $0.48$ the derivative is positive by (6), precluding another crossing. After $0.48$ one has $H>B(s)$.

This is an inequality for histories of a regular solution. It supplies neither a bound on those histories from arbitrary initial data nor a proof of existence or stability of the full bulk and shell system. The [checker](check_intrinsic.py) independently varies the four-dimensional Ricci tensor in a stereographic chart, checks the Weyl identities and clock shifts, contracts the exact Gauss equation and tests the scalar inequalities in rational arithmetic.
