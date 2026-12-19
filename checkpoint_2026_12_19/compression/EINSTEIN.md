# From a change in compression to a gravitational wave

Consider two clouds with identical equilibrium, initial data and incident wave. The difference of their responses isolates the effect of a change in the matter law. At first order in the cloud mass and first order in the incident amplitude, **a conserved stress difference sources the scalar gravitational master wave on empty anti-de Sitter space**. A single sheet displacement cannot generally be identified with this wave.

## Which terms cancel?

Let $M$ scale a fixed density shape and let $\epsilon$ scale the angular perturbation. Assume smooth expansion in these parameters through the mixed term on the region of interest, at fixed angular degree. Here this means coefficient matching, with no claim of a bound on the finite-amplitude remainder. Keep the same spherical metric through order $M$, the same vacuum metric wave at order $\epsilon$ and the same comparison coordinates in both calculations. Their mixed-order Einstein equations include a term bilinear in these two lower-order fields. It cancels in the difference. Connection variations in the two stress conservation equations cancel for the same reason. The matter equations in the common vacuum wave determine the stress difference at this order. Feeding the resulting metric difference back into a stress proportional to $M$ costs one more power of $M$.

Below, metric and stress amplitudes denote differences at the mixed order, with the common factor $M\epsilon$ removed. Use unit curvature length and absorb $\kappa_5^2$ into all stresses. In particular, a density profile $\rho$ below is a **coefficient** per unit cloud mass. A change in the background, the incident wave or independent mixed-order launch data would require additional terms.

## Variables and constraints

Work in the empty core chart
$$
 ds^2=-f\,dT^2+dr^2/f+r^2d\Omega_3^2,\qquad f=1+r^2,\qquad x=\arctan r .
$$
Choose a harmonic $Y$ on the unit three-sphere with $\widehat\Delta Y=-kY$, $k=\ell(\ell+2)$, $m=k-3$ and $\ell\ge2$. Use the [longitudinal metric](../../checkpoint_2026_12_18/medium/SCALAR.md)
$$
 \delta g=Y(-2f A\,dT^2+2B\,dT\,dr+2C\,dr^2/f+2r^2H\,d\Omega_3^2).
$$
Primes denote radial derivatives at fixed $T$. Dots denote $\partial_T$. Write the mixed stress coefficients as
$$
 \begin{aligned}
 T^T{}_T&=-dY,& T^r{}_T&=-\dot S Y,& T^T{}_i&=\dot J\widehat D_iY,\\
 T^r{}_r&=p_rY,& T^r{}_i&=t\widehat D_iY,&
 T^i{}_j&=cY\delta^i{}_j+a\widehat D^i\widehat D_jY .
 \end{aligned}
$$
The remaining mixed components follow by lowering with the empty core metric and using symmetry. The angular Hessian includes its trace. The symbol $J$ is now the time primitive of the angular momentum coefficient. Its normalization differs from the inverse length called $J$ in the earlier displacement calculation.

Choose $S,J$ to vanish initially for a difference with common initial data. Energy conservation integrates to
$$
 d=-S'-3S/r+k fJ/r^2.
$$
The other two conservation equations are
$$
 \ddot S/f^2+p_r'+r(d+p_r)/f+(3p_r-3c+ka)/r-kt/(fr^2)=0,
 \qquad \ddot J+t'+3t/r+c+(2-k)a=0.
$$
The formulas require the integrated energy identity, hence would have to account for any nonzero initial energy difference.

Let $\mathcal E^a{}_b$ be the first variation of $G^a{}_b-6\delta^a{}_b$. Harmonic factors are suppressed when comparing coefficients. Direct computation gives
$$
 \begin{aligned}
 \mathcal E^r{}_T &=f[kB/(2r^2)+3(\dot C-\dot H/f)/r-3\dot H'],\\
 \mathcal E^T{}_i &=[\dot C+2\dot H-(rf B)'/(2r)]/f,\\
 a_{\mathcal E}&=-(A+C+H)/r^2 .
 \end{aligned}
$$
Set $\dot U=B$ and $U(0)=0$. Integrate the two momentum constraints from common initial data, so $C(0)=H(0)=0$. The $Ti$ equation gives $C+2H=(rfU)'/(2r)+fJ$. Define $\Omega=6r^3 H-3r^2 fU$. Inserting these two relations into the $rT$ equation after integration cancels $U'$. Thus the reconstruction takes the form
$$
 \boxed{\begin{aligned}
 U&=(\Omega'-r\Omega/f-6r^2 fJ-2r^3 S/f)/(r m),\\
 H&=\Omega/(6r^3)+fU/(2r),\qquad C=(rfU)'/(2r)+fJ-2H,\\
 B&=\dot U,\qquad A=-C-H-r^2 a .
 \end{aligned}}
$$
On substitution $-\mathcal E^T{}_T$ equals $-S'-3S/r+k fJ/r^2$ identically, which verifies the Hamiltonian constraint. No inverse time derivative of a numerical gravitational field is required.

## Wave equation and completeness check

Use the combination $\mathcal E^r{}_r+3\mathcal E^r{}_i/r$, meaning the radial coefficient plus $3/r$ times the tilt coefficient. Its mixed stress counterpart is $p_r+3t/r$. After multiplying their difference by $-2r^3 f$ the result is the left side minus the right side of
$$
 \boxed{\begin{aligned}
 \ddot\Omega-f[f\Omega''-(r+3/r)\Omega'+(1-m/r^2)\Omega]
 &=\mathcal P,\\
 \mathcal P &=-2r^3 f S'-6r^2 f(f^2J)'+2rk f^2J\\
 &\quad-6r^2 f t-2r^3 f p_r+2mr^3 f a .
 \end{aligned}}
$$
To see why this suffices, let $u,v,b$ be the remaining residuals in radial pressure, tilt and angular pressure. They obey $u=-3v/r$. All other residuals vanish by construction. Subtract stress conservation from the linear Bianchi identities to obtain
$$
 u'+ru/f+3(u-b)/r-kv/(fr^2)=0,\qquad v'+3v/r+b=0 .
$$
Adding $3/r$ times the second to the first yields $-mv/(fr^2)=0$. Thus $v=u=b=0$. The argument uses $m>0$ and a conserved source. It is local in a regular region at $r>0$.

Write $\Omega=m r^{3/2}\Phi$. Then
$$
 \Phi_{TT}-\Phi_{xx}+\frac f{r^2}(k+3/4-r^2/4)\Phi=\frac{\mathcal P}{m r^{3/2}}.
$$
In a vacuum collar with $S=J=0$ and zero stresses, the reconstructed metric coincides on solutions with the [vacuum reconstruction](../../checkpoint_2026_12_15/scalar/BULK_TEST.md) at zero core mass. For the paired sheet problem take $\Phi=\Phi_T=0$ initially, with $S,J,\dot S,\dot J$ initially zero. The spatial metric, its first time derivative and the shift then agree initially, even if the angular pressure laws already differ. No additional homogeneous scalar wave is supplied. Any nonzero free wave would need separate initial or boundary data.

## Dilute fluid sheets

For the [sheet equations](../../checkpoint_2026_12_18/medium/SCALAR.md) let $\Delta$ denote the second material minus the first, $w=r^2/(3f)$ and $p=w\rho$. Using the same lower-order metric in both sources gives
$$
 S=\rho\Delta\xi,\qquad J=(\rho+p)r^2\Delta\eta/f,\qquad
 t=wS,\qquad p_r=a=0.
$$
In particular all common metric terms in the energy and momenta cancel. The mixed radial-angular tilt survives and contributes $-2r^4 S$ to $\mathcal P$. A radial derivative can be moved off the density by using
$$
 m(\Phi_{TT}-\Phi_{xx}+V\Phi)=-Q_x+R,
 \qquad
 Q=2r^{3/2}S+6\sqrt r f^2 J,\qquad
 R=\sqrt r(3+r^2)S+(2k+3f) f^2J/\sqrt r .
$$
Equivalently, define $L=\Delta\xi+3rf(1+w)\Delta\eta$. Then the source in the $\Phi$ equation is $D_x+E$ with
$$
 D=-\frac{2r^{3/2}\rho}m L,\qquad
 E=\frac{2r^{3/2}\rho}m
 \left[\left(\frac{3f}{2r}-r\right)L+\frac{m}{3r}(L-\Delta\xi)\right].
$$
For $p_+=\Phi_T+\Phi_x+D$, the incident characteristic obeys
$(\partial_T-\partial_x)p_+=D_T+E-V\Phi$. This is the form used by the [numerical solver](coupling.py). For compact smooth density the source vanishes identically in a collar before the dust. The receiving shell still requires a separate transmission calculation.

[The exact algebra check](check_einstein.py) works in a zonal angular chart. It differentiates the five-dimensional connection before setting the two polar coordinates to their equators. There the unit harmonic Hessian is $\mathrm{diag}(-kY,0,0)$ and the gradient along the polar direction can be varied independently of the value. Rotational symmetry and the scalar, vector and Hessian decomposition let these projections test every coefficient. The script verifies all three Bianchi identities, constraint and wave substitutions, the vacuum normalization and the sheet divergence formula. These checks concern the field equations. The model retains the [fixed-degree limitation](../../checkpoint_2026_12_18/medium/SCALAR.md) of the prescribed sheet matter.
