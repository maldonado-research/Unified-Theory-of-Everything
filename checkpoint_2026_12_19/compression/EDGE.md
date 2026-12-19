# Common Einstein data, tidal forces and the cloud edge

**A change of compression law can change the radial tidal acceleration while preserving the initial geometry, the initial tensor response and even the initial angular tidal acceleration.** We give common initial data solving the scalar gravitational constraints throughout the cloud. We then exhibit elastic materials with a frequency-independent linear energy estimate, including local coupling to gravity. A separate trial shows that even these materials can have a growing degree-20 perturbation when the metric is held fixed.

The constraint formulas apply to the [fluid sheet comparison](EINSTEIN.md). The energy estimate concerns a different **elastic** family. Its members have radial stiffness, even though their equilibrium radial pressure is zero. Transferring the estimate to the independent sheets would change their equations.

## 1. Compact data with matter and velocity

Use the [spherical background](../../checkpoint_2026_12_18/budget/STATIC.md). In this section primes differentiate with respect to $r$ and dots with respect to $T$. Write $g=\kappa_5^2$, $k=\ell(\ell+2)$ for $\ell\ge2$ and
$$
 F=1+r^2-M(r)/r^2,\quad M'=2g r^3\rho/3,\quad
 p=p_t=\rho\frac{r^2+M/r^2}{3F}.
$$
Work on a regular static annulus, $F,N>0$. Use longitudinal gauge and the variables of [the previous scalar analysis](../../checkpoint_2026_12_18/medium/SCALAR.md). The metric variation is
$$
 Y\left(-2N^2 A\,dT^2+2B\,dT\,dr+2C\,dr^2/F+2r^2 H\,d\Omega_3^2\right).
$$
Here $Y$ is the angular harmonic. Use $K=-\mathcal L_n g_{\rm spatial}/2$ for future unit normal $n$. Let $a_K,b_K$ be the radial and angular diagonal amplitudes of $\delta K^i{}_j$, and $\delta K^r{}_i=t_K\widehat D_iY$ for angular $i$. In this gauge
$$
 t_K=\frac{F B}{2N},\quad
 N a_K=-\dot C+FB'+F'B/2,\quad N b_K=-\dot H+FB/r .
$$

For layer displacements $(\xi,\eta)$ the energy density and the two components of the normal momentum source in the constraints, with harmonic factors removed, are
$$
 \begin{aligned}
 d&=-\rho C-3(\rho+p)H+d_0,\\
 d_0&=\rho[-\xi'+F'\xi/(2F)]+(\rho+p)(k\eta-3\xi/r)-\rho'\xi,\\
 S_r&=S_0+2g\rho t_K/F,\qquad S_0=g\rho\dot\xi/(NF),\qquad
 S_A=g(\rho+p)r^2\dot\eta/N .
 \end{aligned}
$$
In particular the coordinate velocity $\dot\xi$ and the normal velocity differ by the shift. The formulas follow from the stress in the previous scalar analysis with momentum $-g\,\delta(T_{n i})$ including the normal variation. Both compression laws give identical sources for identical displacements and velocities.

Define
$$
 V=-6H'+6(C-H)/r,\quad
 \alpha=2k/r^2+6+6M/r^4,\quad
 D=k-3+6M/r^2+g\rho r^2,\qquad
 \gamma=3/r+(k+g\rho r^2)/(3rF).
$$
There are two freely specifiable radial functions
$$
 L=F V+r\alpha H,\qquad J=t_K-rb_K.
$$
They are initial data variables. They need not be propagated as master waves. The three constraints reduce to
$$
 \boxed{\begin{aligned}
 L'+\gamma L&=\frac{2kD}{3r^2 F}H+2g d_0,\\
 J'+2J/r&=\frac{D}{3Fr}t_K+\frac r3 S_0+S_A,\\
 a_K&=b_K+r b_K'+kt_K/(3Fr)+r S_r/3 .
 \end{aligned}} \tag{1}
$$
In the Hamiltonian row, moving the metric-dependent density to the left makes the coefficient of $C$ equal to $2k/r^2+3F'/r+2g\rho=\alpha$. Substitute $C=H+rH'+rV/6$, and combine the resulting $H'$ with the derivative of $FV$ to obtain the first line. For the second line, add $r/3$ times the radial momentum equation to the angular equation. The coefficient before accounting for the shift has $k-3+6M/r^2-g\rho r^2$ in place of $D$. The shift contribution in $S_r$ changes this to the **same positive $D$** as in the Hamiltonian row.

For $\rho\ge0$ and $M\ge0$, (1) determines $H,t_K$ without radial integration. Then use $V=(L-r\alpha H)/F$, $C=H+rH'+rV/6$, $b_K=(t_K-J)/r$ and the last line of (1). The gauge relations recover $B,\dot C,\dot H$. For the fluid sheets the angular trace-free stress is zero and $A=-C-H$. The script checks the factorization against the original equations before solving.

* Smooth compact $L,J$ and matter contributions give compact metric and momentum perturbations. This requires sufficient taper regularity for the displayed derivatives, including those of $d_0$. All fields can be taken identically zero near the center, dust and receiver. This statement concerns the initial perturbations.
* Given a compact vacuum pulse, first evaluate $L,J$ from it at zero cloud mass. Keep these two functions as the background mass increases. The formulas give the vacuum data back at zero mass and a common correction of order mass for a smooth scaled profile, at fixed degree and fixed width. Either zero coordinate displacement and velocity or the [prepared displacements](../../checkpoint_2026_12_18/medium/SCALAR.md) evaluated from the vacuum wave can be prescribed. In comparing two compression laws, these common corrections cancel at the mixed order. This does not establish that a specific physical source prepares those data.
* For a simple example with labels initially at rest relative to the normal use $J=0$, $\xi=\eta=\dot\xi=\dot\eta=0$ and any nonzero smooth $L$ supported strictly inside the matter. Then $K$ has zero perturbation. $H$ cannot vanish identically, since $L'+\gamma L=0$ has no nontrivial compact solution. This example works also for the elastic media below.

## 2. A tidal consequence on the common slice

In a common orthonormal frame suppose only the three angular principal stresses change, each by $q$. For the sheets, $q=(\rho+p)\Delta\sigma\, ZY$ with $Z=-3H-3\xi/r+k\eta$. For the elastic example with fixed labels below, $q=(\rho+p-G)\Delta c\, ZY$ and $Z=-3H$. All differences here are linear perturbation differences. The trace-reversed five-dimensional Einstein equation gives
$$
 \Delta R_{ab}=g q\,\mathrm{diag}(1,-1,0,0,0)_{ab}
$$
in the order normal, radial, three angular. The difference of the cosmological terms vanishes. The Gauss equation fixes the all-spatial spacetime curvature from the common intrinsic metric and extrinsic curvature. Thus $\Delta R_{ij}=-\Delta R_{injn}$ for spatial $i,j$, and
$$
 \boxed{\Delta R_{injn}=g q\,\mathrm{diag}(1,0,0,0),\qquad
 \Delta C_{injn}=g q\,\mathrm{diag}(1/2,-1/6,-1/6,-1/6).} \tag{2}
$$
Here $C_{abcd}$ denotes the Weyl curvature. Its electric part has zero trace. The scalar curvature change is $-2g q$, as in the earlier local calculation. A pair of initially comoving freely falling test particles separated radially therefore experiences a change $-g q$ in relative acceleration per unit separation. For initial angular separation the Ricci and Weyl terms cancel at this instant. Equation (2) is local. It gives neither the acceleration of pressure-supported particles nor the later expansion of the receiving wall.

## 3. A causal material with the same equilibrium and tensor law

Use the unprojected elastic invariants $b,Q,n=\sqrt{\det Q}$ and material coordinates $X,Y^i$ of [the elastic calculation](../../checkpoint_2026_12_18/medium/ELASTIC.md). In this section $n$ is an angular volume factor and $Y^i$ are labels. Set $a=1+p/\rho$, $\chi=G/\rho$, and
$$
 Z^i_\times=\frac{X}{\sqrt{F(X)}}g^{\mu\nu}\partial_\mu X\,\partial_\nu Y^i .
$$
All contractions on angular labels use the unit sphere metric. With action $-\int\sqrt{-\det g_{\mu\nu}}\,W\,d^5x$, take
$$
 \begin{aligned}
 W/\rho(X)={}&1+(b-1)/2+\chi(\operatorname{tr}Q-3)/2
 +(a-\chi)(n^{1+c}-1)/(1+c)\\
 &+(R-1)(b-1)^2/8+h(b-1)(n-1)/2+j|Z_\times|^2/2,\\
 R={}&15/16,\quad h=5/6,\quad j=-5/6,\quad
 \chi=1/4,\quad 3/5\le c\le14/15 .
 \end{aligned} \tag{3}
$$
Coefficients are reference functions of $X$ and the energy vanishes in vacuum. This is a local constitutive example near identity. There is no global positivity claim for large strains. The added terms have zero first variation at equilibrium and zero response for pure angular tensor shear. Thus $p_r=0$, $p_t=p$, the static solution and the tensor potential are unchanged. For an initially fixed label map and isotropic angular metric variation, put $Z=-3H$, $P=1+j$, $V=a+j$, $B=\chi+c(a-\chi)$. Here $V,B$ denote elastic coefficients, separate from section 1. Direct variation gives
$$
 (\delta\rho,\delta p_r,\delta p_t)/(\rho Y)
 =(-C+a Z,\ -R C-V Z,\ (B-4\chi/3) Z+P C).
$$
The endpoints of the interval for $c$ differ by $1/3$. They retain the curvature difference of the earlier example, since only the difference of $c$ enters (2).

Use proper distance $\lambda$ with $d\lambda=dr/\sqrt F$. Denote the derivative matrix of a spatial inverse displacement $(u,e)$ by
$$
 \begin{pmatrix} d&p_1^{\,t}\\ v&S\end{pmatrix}
 =\begin{pmatrix}\partial_\lambda u&(\widehat\nabla u/r)^t\\
             \partial_\lambda e&\widehat\nabla e/r\end{pmatrix},
 \qquad t=\operatorname{tr}S .
$$
In kinetic units $u_T^2+a|e_T|^2$ divided by $N^2$, the spatial Hessian at highest derivative order in the measure $\rho N r^3\,d\lambda\,d\Omega$ is
$$
 R d^2+P|p_1|^2+V|v|^2+\chi|S|^2+(B-\chi)t^2
 -2V(dt-p_1\cdot v)+(a-1+\chi)(\operatorname{tr}S^2-t^2). \tag{4}
$$
The terms added to the earlier derivative form are $(R-1)d^2+2hdt+j|p_1+v|^2$. The choice $h=-j$ puts the entire derivative coupling into a minor. Evaluating on a rank-one matrix removes both minors. The radial label has squared speeds $R,P$ along radial and tangential directions. The angular labels have squared radial speed $V/a$ and tangential speeds $\chi/a,B/a$ for the transverse and longitudinal modes. Other directions interpolate. All squared speeds are between $1/6$ and $19/20$ for $1\le a\le4/3$. The upper limit on $a$ follows if $2M\le r^2$. The pressure used to keep the equilibrium is unchanged.

## 4. An angular-frequency independent energy estimate

First hold the geometry fixed. Take a smooth finite layer with positive density in the interior and monotone tapers to vacuum at each end. The normalized material coefficients, metric and their needed derivatives are bounded, and $F,N,r$ are bounded away from zero. In inverse material coordinates the whole energy carries the density factor. Terms omitted in (4) are bounded in that measure by a constant times $|(u,e)|^2+|(u,e)||D(u,e)|$.

For a normalized harmonic $Y$ put $m=\sqrt{k}$, $Z_\Omega=-\widehat\nabla Y/m$ and $(u,e)=(U Y,E Z_\Omega)$. Primes from here through the energy estimate mean $\partial_\lambda$. Write $w=\rho N r^3$. The two diagonal derivative energies after angular integration are, up to zeroth order,
$$
 I_U=\int w(R U'^2+P m^2 U^2/r^2),\qquad
 I_E=\int w(V E'^2+B m^2 E^2/r^2).
$$
Indeed $\int|\widehat\nabla Z_\Omega|^2=m^2-2$. The last minor in (4) integrates to $-2\int|e|^2/r^2$ before multiplication by its coefficient. Divergence-free angular components have no coupling to $U$, and positive radial and angular stiffness. The remaining mixed term for scalar harmonics is $-2m\int \rho N r^2 V(UE)'$.

Pointwise positivity of the $(p_1,v)$ block fails, since $V>P$ wherever $a>1$. To estimate the integrated term, define
$$
 f_U=N r^2\sqrt{RP},\quad f_E=N r^2\sqrt{VB},\qquad
 \delta=\sup\left(\frac{V^3}{RPB}\right)^{1/4}\le(8/9)^{1/4}<1 .
$$
The ratio is largest at $c=3/5$, $a=4/3$ by differentiation. In particular $Nr^2V\le\delta\sqrt{f_U f_E}$. Monotonicity in each terminal collar gives
$$
 m\int|\rho'| f_U U^2\le I_U+C m\int w U^2,
 \qquad
 m\int|\rho'| f_E E^2\le I_E+C m\int w E^2 .
$$
For example, use a cutoff equal to one at an edge and supported in its monotone collar. Replace $|\rho'|$ by the proper sign times $\rho'$, integrate by parts and use $2m f_U|U U'|\le Nr^3(RU'^2+P m^2 U^2/r^2)$. Derivatives of the cutoff and $f_U$ give the displayed remainder. On the compact interior $|\rho'|\le C\rho$.

Integrate the mixed term by parts. Its part with $|\rho'|$ is bounded by Cauchy–Schwarz and twice the geometric mean by
$$
 \delta(I_U+I_E)+C m\int w(U^2+E^2).
$$
The derivative of $Nr^2 V$ adds only to the remainder. By Young's inequality the remainder can be absorbed with an arbitrarily small fraction of the derivative energy and a fixed multiple of the displacement norm. Adding a sufficiently large constant times that squared norm therefore makes the energy equivalent to the weighted first-derivative, displacement and velocity norm squared, uniformly in angular degree. This includes the radial sector separately at $m=0$. The original negative high-degree trial in [the earlier family](../../checkpoint_2026_12_18/medium/ELASTIC.md) is avoided without changing the optical map.

### Linear coupling to gravity in a static patch

Here is the scope of the estimate when the metric also evolves. Place the layer strictly inside a regular static annular patch with vacuum collars. Work in background harmonic gauge for a metric perturbation $s$ with the usual trace reversal. Use ordinary wave energy for its components and the shifted weighted energy above for the material displacement $u_4=(u,e)$. Assume smooth reference data with $|\nabla\rho|^2\le C\rho$, as holds for nonnegative smooth densities extended by zero with bounded second derivative by Taylor's inequality.

The gauge-reduced linearized Einstein equations have diagonal wave principal part, since the gauge removes the contracted-connection derivatives in the Ricci variation. Curvature and algebraic trace terms are bounded. The source from $u_4$ in the metric equation contains at most one derivative. Its size is bounded by
$$
 C\{\rho |\partial u_4|+(\rho+|\nabla\rho|)|u_4|\}.
$$
This follows by varying the algebraic stress in the labels, their gradients and the metric. Differentiating a reference coefficient can bring one derivative of $\rho$. The mixed quadratic action has terms of types $\rho\,s\,\partial u_4$, $\rho\,u_4\,\partial s$ and $\rho\,s\,u_4$ with smooth bounded factors in material coordinates. The second type comes from evaluating the perturbed metric at the displaced point. Varying in $u_4$ thus gives a material force density bounded by
$$
 C\{\rho |\partial s|+(\rho+|\nabla\rho|)|s|\}.
$$
The first bound is in ordinary $L^2$ with norm controlled by the material energy norm. The second, divided by $\rho$ on matter, is in $L^2_\rho$ with norm controlled by the metric energy norm. Neither estimate differentiates a velocity in time. Multiplying the two equations by the respective velocities and adding energies now gives $\partial_T\mathcal E\le C\mathcal E$ for smooth solutions with no entering flux. The constant can depend on the density profile and geometry.

For a linear energy realization, close the shifted material form on smooth displacements up to the vacuum endpoints. The derivative norm is closable by restriction to compact positive-density intervals. The coercivity just proved gives a closed positive form and the associated wave evolution in the kinetic Hilbert space, undoing the constant shift as a bounded force. The ordinary metric wave can be given auxiliary homogeneous Dirichlet conditions in vacuum. The two source estimates give a bounded perturbation on the product of the first-order-in-time energy spaces. Equivalently, iterate Duhamel's formula on a sufficiently short time interval and concatenate. This gives frequency-independent finite-time control of the **linear reduced equations**. For smooth constrained solutions the material equations enforce stress conservation by the label identity. The linear Bianchi identity then gives the homogeneous gauge-constraint wave equation. Initial harmonic conditions and the Einstein constraints set its data to zero. Interpret this argument only in the region unaffected by artificial boundaries. It gives no treatment of nonlinear free boundaries or of the coupled moving dust and receiver.

The estimate permits finite growth. The next test shows why this distinction matters even at the degree used in the wave calculation.

## 5. A negative degree-20 trial even after regularizing the edge

Return to **fixed geometry**. Use $\pi=p/\rho$, $s=\sqrt F/r$, primes in proper distance, and the same normalized scalar harmonic pair. The spatial Hessian on the following trial is remarkably insensitive to the constitutive law,
$$
 U=1,\qquad y=m E/r,\qquad y'=m^2/r^2 .
$$
The trial is smooth up to both material endpoints and no displacement is pinned there. In the derivative matrix of the inverse label map the physical blocks are
$$
 d=0,\quad p_1=-m Z_\Omega/r,\quad v=(E'-s E)Z_\Omega=-p_1,\qquad
 S=E\widehat\nabla Z_\Omega/r+s Y I .
$$
The first-order changes of $b$ and $Z_\times$ vanish. Thus the radial, mixed compression and radial-angular shear moduli drop out. For a smooth first-gradient energy depending on $X,b,Q,Z_\times$, rotationally invariant in the angular material frame with the same equilibrium, the remaining angular moduli can always be represented to this order by $\chi,B$. Indeed the first variation in $Q$ is fixed by $a$, and the two invariant quadratic forms on symmetric angular variations are the squared trace and trace of the square. The terms $\chi(\operatorname{tr}Q-3)/2+(a-\chi)(n-1)+(B-\chi)(n-1)^2/2$ span this freedom at fixed $a$. Nonnegative causal squared speeds in tangential directions require $0\le\chi,B\le a$.

Including all lower-order terms, the angular integral of the spatial Hessian per unit weight $w$ is
$$
 \boxed{Q_{\rm tr}=-\pi m^2/r^2+(B-4\chi/m^2)y^2
 +3s(2y+3s)(B-\pi-4\chi/3-\pi^2)+3\pi' s .} \tag{5}
$$
To see this, displace the radial coordinate by $\epsilon Y$ in proper distance and use the unit sphere geodesic with initial angular tangent $E Z_\Omega/r$. In the final transported orthonormal frame, the first Jacobian variation has the blocks just given. In (4) use $\int t^2=(y+3s)^2$ and
$\int |S|^2=\int\operatorname{tr}S^2=(1-2/m^2)y^2+2sy+3s^2$.
The first variation of the static spatial energy divided by its reference weight, with lapse held fixed, is $-\pi t$. The integrated angular trace of the **second** Jacobian derivative is $3r''/r+2s y-2 y^2/m^2$ from varying the radius and the sphere Jacobi fields. The terms to add to (4) are therefore
$$
 -\pi(3r''/r+2s y-2y^2/m^2)-2(N'/N)\pi(y+3s)+N''/N .
$$
Equation (5) follows using $N'/N=3\pi s$. In particular the negative term proportional to $m^2$ comes from a rotation against the equilibrium tangential pressure. The trial requires a changing $y$, so the other terms cannot in general be neglected at high degree.

For a direct bound assume $4.67\le r\le4.69$, $0\le M\le0.1$ and $0\le dM/dr\le9.375$. Set $m^2=440$ and $y(4.68)=-1.53$, extending the background into vacuum if needed. On this interval
$$
 4.77<\sqrt F<4.8,\quad 1.02<s<1.03,\quad
 0.31<\pi<1/3,\quad \pi'<0.1,\quad |y|<1.58,\quad |2y+3s|<0.12 .
$$
For the derivative use $x=M/r^2$ and $\pi'=\sqrt F[2r(1-2x)+(1+2r^2)dx/dr]/(3F^2)$. The change of $y$ from the midpoint is at most $440(0.01)/(4.67^2\,4.77)$. The absolute value of the final modulus combination in parentheses in (5) is at most $20/9$. Hence
$$
 Q_{\rm tr}\le -0.31(440)/4.69^2+(4/3)1.58^2
 +3(1.03)(0.12)(20/9)+3(1.03)(0.1)<-1.7 .
$$
This is a negative direction for the class just specified. For (3) the closed spatial form therefore has negative spectrum in this sector. In a negative spectral interval bounded away from zero, zero initial velocity and a nonzero displacement give growth at least as a hyperbolic cosine. There is no conflict with section 4, which allows exponential growth at a fixed rate independent of angular degree. This does **not** prove growth of an Einstein-coupled mode. The fixed-metric trial need not satisfy the gravitational constraints, and it does not show that any particular initial wave excites that mode.

## 6. Checks and numerical scale

Run [check_edge.py](check_edge.py) with the pinned environment. It checks (1) algebraically, the curvature split, the full constitutive Hessian, and rational bounds for the sign in (5). In the [quintic mass profile](../../checkpoint_2026_12_18/medium/ELASTIC.md) with total $9.39599058433817/100$, the quotients
$$
 \mathcal R_{\rm tr}=\frac{\int w Q_{\rm tr}\,d\lambda}
 {\int w(1+a E^2)N^{-2}\,d\lambda}
$$
are about $-81.4932$ and $-64.7743$ for the two endpoints of $c$ in (3). The mass slope obeys the analytic bound since $30z^2(1-z)^2\le15/8$ on the unit interval. As a separate check the script varies the actual energy of a zonal displacement in polar coordinates and integrates over the polar angle at three radii. Moving $r$ by $\epsilon\sqrt F Y$ gives the same second variation as moving proper distance, by radial equilibrium. Centered differences extrapolated from steps $24$ and $12$ in units of $10^{-6}$ agree with (5) within $8\times10^{-6}$ absolutely.

For the four [earlier profiles](../../checkpoint_2026_12_18/medium/PROPAGATION.md) the maximum density gradients of the mass function can exceed the slope bound, so we evaluate (5) separately. For a conservative numerical comparison maximize the integrand over the independent box $0\le B,\chi\le a$ at every radius. Here $B$ has coefficient $(y+3s)^2$, and the sign of the coefficient of $\chi$ selects its endpoint. The integration constant sets $y=-1.53$ at the midpoint of each radial range.

| Mass profile | Estimated upper value of the trial quotient |
|---|---:|
| A static | −45.033 |
| A clock | −33.283 |
| B static | −49.593 |
| B clock | −40.896 |
| [Middle profile](coupling.py), dilute limit | −63.509 |

The last case uses the normalized shape for the integration weight and the zero-mass geometry for the other factors. The slope bound applies to that shape for sufficiently small positive mass. The script compares one, two and four subintervals per original radial interval, or 400, 800 and 1600 steps in fractional depth for the middle profile. Last-step changes are below 0.02 in these units. These numerical comparisons are neither enclosures nor eigenvalues. They test candidate elastic materials at the same equilibrium as the wave studies, leaving the separate fluid-sheet evolution unchanged.

## 7. Two consequences of the negative trial

### Growth from the trial itself on the fixed geometry

For the energy realization of (3), let $\mathcal A$ be the unshifted self-adjoint spatial operator in the kinetic inner product, with equation $\ddot u+\mathcal A u=0$. Take the **actual trial** $u_0$ of section 5 with zero initial velocity. Normalize its spectral measure to a probability measure. The form domain guarantees a finite first moment, precisely $\mathcal R_{\rm tr}$, since the operator is bounded below. For a negative quotient,
$$
 \frac{\langle u_0,u(T)\rangle}{\|u_0\|^2}
 \ \ge\ \cosh(T\sqrt{-\mathcal R_{\rm tr}}).
$$
Indeed the propagator on $\lambda\le0$ is $\cosh(T\sqrt{-\lambda})$, convex by the series. Its tangent at $\mathcal R_{\rm tr}$ lies below this function, has intercept at most one and slope at most $-T^2/2$. For $\lambda\ge0$ the propagator is $\cos(T\sqrt\lambda)\ge 1-T^2\lambda/2$, still above that same tangent. Integrating the affine lower bound proves the claim. This tests initial data different from the driven sheet experiment. The time variable is the background coordinate $T$.

### A second-order constraint obstruction with gravity

A weaker conclusion survives the gravitational constraint repair. Scale a fixed, smooth, nonzero compact density shape by a small parameter $\epsilon>0$ in the layer of section 5. Keep the shape, thickness and harmonic fixed in the limit. Assume a smooth static background on an annulus containing vacuum collars on both sides, with the equilibrium lapse normalized in the outer collar. Use (3) at each equilibrium, extending the normalized coefficients smoothly across the edges and freezing the reference functions when perturbing that equilibrium. For sufficiently small $\epsilon$ the mass and slope bounds in section 5 hold.

Let $h$ denote the four-dimensional spatial metric and $\varphi$ the four labels. At zero extrinsic curvature and zero normal label velocities the lapse-weighted Hamiltonian constraint, in energy units, is
$$
 \mathscr H[h,\varphi]=\int N\sqrt{\det h}\,
 \left[-\frac{\mathcal R[h]+12}{2g}+W(h,\varphi,d\varphi)\right]d^4x .
$$
Here $N$ is the **fixed background** lapse and $g=\kappa_5^2>0$. Its first variation vanishes on arbitrary compact variations of the spatial metric and labels at equilibrium. Indeed up to sign and a spatial divergence this is the static Einstein and matter action per unit time. The static curvature is $\mathcal R[h]-2N^{-1}\Delta_h N$. Varying at fixed lapse uses the spatial Einstein equations and equilibrium label equations. No surface term is needed for compact variations.

Prescribe the displacement trial, i.e. $\xi=\sqrt F\,U$, $\eta=-E/(mr)$, cutting it off smoothly **in vacuum**. Keep all normal velocities and extrinsic curvature zero. The energy source $d_0$ in (1) is the same for (3) because projecting angular gradients orthogonally to the radial gradient changes their Gram block only at second order about the identity. Take $L=J=0$ in (1). The spatial metric correction is compact and $O(\epsilon)$ in every required fixed differentiability norm, since $d_0$ is of that order, $D\ge k-3$ and the geometry is regular. The pair is thus an exact tangent satisfying the linearized constraints.

Evaluate the Hessian of $\mathscr H$ on this pair. The purely metric term is $O(\epsilon^2)$ by compactness and smoothness. The mixed term is also $O(\epsilon^2)$ since each material coefficient and its label derivatives are $O(\epsilon)$ and the metric variation contributes a further $\epsilon$. The pure displacement term is exactly $\int w Q_{\rm tr}\,d\lambda$ of (5). Using the inverse-label path to compute this Hessian causes no extra term because the first variation vanishes. Since the density shape is nonzero, the last integral is bounded above by $-C\epsilon$ for some fixed $C>0$. The total Hessian is negative for sufficiently small positive $\epsilon$. This sign is analytic and supplies no numerical threshold for the four finite-mass profiles.

In particular this tangent cannot be completed to a twice differentiable family of exact constraint data **with all changes confined to a fixed compact subset of the annulus**. Otherwise the weighted constraint would vanish throughout the family. Its second derivative would be the negative Hessian just computed, since the compact second-order variations multiply the vanishing first derivative. Even allowing extrinsic curvature and normal velocities to start at second order cannot help, since these enter the Hamiltonian constraint quadratically near rest. Permitting a change of gravitational data at the boundaries can contribute an additional term. This obstruction concerns the specific trial and the compactness requirement. It neither excludes the linear data of (1) nor proves a growing eigenmode of the coupled gravitational system.
