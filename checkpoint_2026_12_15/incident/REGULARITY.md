# A step in tidal curvature is required for perfect hiding

For the original clamped trigger, hiding the expansion contrast requires a **finite step in a component of curvature**. This gives a geometric meaning to the [jump in the second derivative of the master field](../causal/JOINS.md). A detector on the receiver with access to its intrinsic tidal tensor could in principle distinguish the two sides even when the local expansion is exactly compensated. No detector sensitivity or finite-amplitude realization is assumed.

Take the same linearized problem, one scalar harmonic $S$ of degree $2\le\ell\le48$, and the same initial material variation per unit positive marker contrast. Use $k^2=\ell(\ell+2)$ and $Q^i{}_j=(\widehat D^i\widehat D_j S)_{\rm TF}$ on the unit three-sphere. Let $t_b$ be saturation, $a_b=a(t_b)$ and
$$
 J=[f_*'']=\frac{[Y'']}{2g_b}>0.
$$
Here $f_*$ is the [piecewise inverse](../causal/INVERSE.md) labeled by **receiver arrival time**, $Y=g\Phi$ on the wall, $g=r^{3/2}q$, $L=1/(2rq)$ and the brackets give right minus left limits. All times and curvatures below use the model units.

## What the receiver must feel

Take the angular trace-free part of $-C^{(5)i}{}_{N j N}$, with $N$ the unit normal on the retained vacuum side, and that of $C^{(4)i}{}_{U j U}$ intrinsic to the receiver, with $U$ the material time direction. Denote their linear coefficients multiplying $Q^i{}_j$ by $\mathcal W,\mathcal E$, respectively. Both trace-free tensors vanish in the background. Small changes of coordinates leave their variations invariant. The [junction condition](../scalar/JUNCTION.md) has zero normal displacement in longitudinal gauge. In the [induced metric conventions](../scalar/INTRINSIC.md),
$$
 \mathcal W=\frac{\Psi-A}{a^2},\qquad
 \mathcal E=\frac{\Psi+A}{2a^2}.
$$
The first is the angular trace-free Gauss equation with isotropic matter. For the second, the trace-free parts of $R^{(4)i}{}_{t j t}$ and $R^{(4)i}{}_j$ have coefficients $A/a^2$ and $(\Psi-A)/a^2$ from the angular Hessians. The electric Weyl coefficient adds half the latter to the former.

Use the [master reconstruction](../scalar/MASTER.md). The normal derivative $z$, $Y$ and $\dot Y$ are continuous. Thus $[\Psi]=0$ and $[A]=-L_b[Y'']$. It follows that
$$
 \boxed{[\mathcal W]=J/a_b^{3/2},\qquad
 [\mathcal E]=-\tfrac12[\mathcal W].}                            \tag{1}
$$
In particular a classical $C^2$ induced metric through this event cannot realize the piecewise inverse on the whole sphere. This test is local in time. At a node of $Q$ the step in this component vanishes. For piecewise smooth profiles with continuous tides and exact hiding up to the event, the [positive cubic coefficient](../causal/JOINS.md) of the returning expansion contrast equals
$$
 A_3=\frac{k^2(k^2-3)}{27a_b^2}\,[\mathcal W]_{\rm required}.
$$
This follows by eliminating the force bracket from the two jump formulas there. The bracket on the right is the hypothetical step needed to continue hiding.

A discontinuous lapse in longitudinal coordinates alone would be insufficient evidence. In fact a synchronous representation of the induced perturbation can have a continuous first derivative. Subtract the linear coordinate variation with time shift $T S$ and spatial shift $B\widehat D^iS$, where $\dot T=A$ and $a^2\dot B=T$. The spatial perturbation becomes
$$
 -2a^2\left[(\Psi+HT)S\gamma_{ij}+B\widehat D_i\widehat D_j S\right].
$$
The identity $[\dot\Psi]=H_b L_b[Y'']$ cancels $H_b[A]$. With bounded one-sided higher derivatives the resulting metric is $C^{1,1}$, meaning that its first derivatives are Lipschitz. This is a linear reconstruction from the two sides with matched integration constants. The generator itself has a derivative jump. We do not assume a smooth coordinate transformation at the join.

For the exponential example, using $a_b\simeq4.699375$ and normalizing $S$ to unit angular RMS gives the following jumps per unit initial marker coefficient. The norm column uses $\langle |Q|^2\rangle=2k^2(k^2-3)/3$.

| Degree | Required $[\mathcal W]$ | RMS of $[\mathcal W]Q$ | $A_3$ if the tide stays continuous |
|---:|---:|---:|---:|
| 2 | 91,360.4 | 471,783 | 6,128.78 |
| 20 | 854.702 | 306,010 | 275,616 |
| 48 | 155.296 | 304,126 | 1,498,288 |

These numbers are **derivatives with respect to perturbation amplitude**. The [small-amplitude restriction](../causal/NUMERICS.md) matters. A large coefficient does not imply a large physical effect.

## Follow the step back through the gap

Let $s$ be the outgoing null label defined by $T_{\rm static}-r_*=U_w(s)$ so the ray moving from the donor to the receiver arrives at time $s$. On a smooth vacuum segment of the front $s=t_b$, away from other wavefronts and interfaces, $\Phi$ is $C^1$ and piecewise smooth with bounded one-sided derivatives. The equation $\Phi_{st}=-\mathcal V\Phi$ implies
$$
 [\Phi_{ss}]=J,\qquad [\nabla_a\nabla_b(g\Phi)]=gJ\,\partial_a s\,\partial_b s .
$$
Indeed the derivative of $\Phi_{ss}$ along the front is continuous across it, and the mixed and tangential second derivatives are continuous. Since $ds$ is null the jump of the orbit trace vanishes. The [longitudinal orbit metric perturbation](../scalar/MASTER.md) has jump $[F_{ab}]=2LgJ\,\partial_a s\,\partial_b s$.

In an open vacuum patch the angular trace-free part of $\delta C^{(5)i}{}_{a j b}$ is $-F_{ab} Q^i{}_j/(2r^2)$. To see this, $\delta\Gamma^i_{ab}=-F_{ab}\widehat D^iS/(2r^2)$ and $\Gamma^i_{aj}$ is angularly isotropic. Only the angular covariant derivative of the first expression contributes to this trace-free Riemann component. The Einstein-space correction to form Weyl is isotropic here. The mixed angular indices ensure that an angular coordinate change of the isotropic background cancels between the two indices. Components with an odd number of angular indices vanish in the background. Thus the trace-free projection is invariant at this order.

For a radial observer with proper time $\tau$ and velocity $V$, the **incident** jump is
$$
 \boxed{[\delta C^{(5)i}{}_{V j V}]_{\rm TF}
 =-\frac{J}{2r^{3/2}}\left(\frac{ds}{d\tau}\right)^2 Q^i{}_j .}   \tag{2}
$$
At the exterior face of the moving donor use $ds/d\tau=U'_d/U'_w$ at the retarded events. This is a necessary feature of the vacuum wave reaching the receiver. At the receiver, (2) alone gives only half the magnitude of (1). There the reflected characteristic also contributes. Equivalently, the normal derivative condition makes the mixed time-normal Hessian continuous while the time-time and normal-normal entries both jump by $[Y'']=2g_b J$.

### No curvature delta is required in open vacuum

The linear equations in a smooth vacuum patch also make sense distributionally. The [vacuum residual identities](../scalar/BULK_TEST.md) are linear differential identities with smooth coefficients. The $C^1$ master field has zero distributional wave residual. To check the singular part of the curvature, set $\Omega=g\Phi$ and subtract the Lie derivative generated by
$$
 \xi_a=(L\nabla_a\Omega-\Omega\nabla_a L)S,\qquad
 \xi^i=-L\Omega\,\widehat D^i S/r^2 .
$$
This removes the Hessian from the orbit block. In the mixed block the two first-derivative terms cancel. In the angular block subtracting the radial shift cancels $L T_r$, where $T_r=\nabla r\cdot\nabla\Omega/r$. Apart from smooth coefficients times $\Omega$, only the orbit block retains a first derivative, in the conformal term
$$
 -L(2G+1)T_r\,g_{ab} S.
$$
Here we used $\Box\Omega=2G T_r+U\Omega$ with $G,U$ from the master reconstruction. Hence the resulting perturbation is Lipschitz. A delta in the linearized Riemann tensor could come only from two orbit derivatives of this conformal term. In two dimensions its singular scalar curvature is proportional to $g^{ab}\partial_a s\,\partial_b s=0$ and determines the entire singular orbit curvature. Equivalently insert this null dyad directly into the linear Riemann formula. The change in curvature under the linear gauge subtraction is a Lie derivative of the smooth background curvature, involving only bounded first derivatives of $\xi$. This distributional argument uses no products of singular perturbations. It establishes neither nonlinear matching nor a weak solution across the source or receiver interfaces.

## How fast must the tide change?

For the [smoothed material law](../causal/GATE.md), on its saturation layer in the notation of that calculation, the cancellation solution satisfies
$$
 \epsilon\,\dot{\mathcal W}_\epsilon(t_\epsilon(z))
 \ \longrightarrow\ \frac{J\nu}{a_b^{3/2}}\rho(z),\qquad
 \epsilon\,\dot{\mathcal E}_\epsilon(t_\epsilon(z))
 \ \longrightarrow\ -\frac{J\nu}{2a_b^{3/2}}\rho(z).
$$
Indeed $Y'''=2g f_\epsilon'''+O(1)$ there and the derivatives of all lower terms stay bounded. The curvature remains bounded in this limit, while its rate of change grows.

There is a separate sharp scaling **with the clamped law fixed**. Work on the short interval of the [approximation estimates](../causal/SMOOTH.md) with the same fixed background and compensated matter. Take smooth incident profiles with $f(0)=f'(0)=f''(0)=0$ so the initial tide is quiet. Allow any such profile in the vacuum problem. Let $r_p(M)$ be the infimum of the maximum absolute expansion contrast subject to $\|\dot{\mathcal W}\|_{L^p(dt)}\le M$ in receiver proper time. The same result holds with $\mathcal E$. These coefficients describe changes in the trace-free curvature in a comoving orthonormal frame, up to the fixed harmonic tensor. The time-independent angular basis is parallel in the background along the receiver.
$$
 \boxed{r_p(M)\asymp M^{-3p/(p-1)}\quad(1<p<\infty),\qquad
 r_\infty(M)\asymp M^{-3}.}                                     \tag{3}
$$
Here $\asymp$ means upper and lower bounds by positive constant multiples for sufficiently large $M$. In particular the exponent is $-6$ for a bound on the $L^2$ norm. With $p=1$ the infimum is zero for all sufficiently large budgets, although no smooth input attains perfect hiding. None of these norms is a gravitational energy flux.

**Change from master data to curvature.** On each smooth piece the reconstruction gives
$$
 \mathcal W=\frac L{a^2}\left[
 \ddot Y+(G-\tfrac12)(-H\dot Y+\beta z)-\alpha z+(U-D)Y/2\right].
$$
In the forward problem $Y=2gf$ plus terms containing an extra integral, for the fixed zero corner field. More precisely for $0\le t\le T$,
$$
 |\dot{\mathcal W}(t)-a(t)^{-3/2} f'''(t)|
 \le C\left(1+\sum_{j=0}^2\|f^{(j)}\|_{\infty,[0,t]}\right).
$$
For $\mathcal E$ the principal multiplier is $-a^{-3/2}/2$. To verify the estimate, use the [forward triangle formula](../causal/INVERSE.md). The integral in $I-f$ differentiated three times uses at most $\Phi_{ss}$ and the first derivative of the diagonal trace. In $\Phi_s=f'(s)-\int_0^t\mathcal V\Phi$ one further $s$ derivative needs only $f''$ and $\Phi_s$. The equation for $Y/g-2I$ differentiated three times needs at most $\ddot Y$ and second derivatives of the clock and matter states. The latter follow by differentiating their first-order system once, using bounded one-sided coefficient derivatives. Applying the integral estimate for the forward problem and then these identities successively through order two bounds the lower terms by the displayed right hand side. These bounds also hold uniformly for the smoothed gates above since the first two gate derivatives stay bounded. Only fixed degree and fixed finite material systems are considered.

With zero initial jets up to order two, the sum on the right is bounded by a constant times $\int_0^t|f'''|$. The multiplier is bounded away from zero. Integration and Gronwall therefore give
$\|f'''\|_p\le C_p(1+\|\dot{\mathcal W}\|_p)$ and the converse bound with the two norms exchanged. Smooth profiles give continuous curvature, so no extra distributional derivative occurs at the join.

**Two-sided estimate.** Put $M'=C_p(1+M)$. The centered fourth difference of a primitive of $f$ with step $h$ has magnitude at most $M'h^{4-1/p}$. Integrate $f'''$ over four intervals of length $h$, using Hölder on the first one. The same difference for the ideal inverse is $2Jh^3/3+O(h^4)$. With $h=(J/(3M'))^{p/(p-1)}$ (exponent one for $p=\infty$), their difference has magnitude at least $Jh^3/4$ for large $M$. The primitive error is bounded by a constant times the peak rate contrast by the [first continuity estimate](../causal/SMOOTH.md), giving the lower bound.

Conversely blend the two one-sided smooth extensions of the exact inverse on $|t-t_b|\le h$ with a fixed smooth cutoff. Their value and slope agree at the join. Thus the profile error is $O(h^2)$ on a length $2h$, and $\|f'''\|_p=O(1+h^{1/p-1})$. The [second continuity estimate](../causal/SMOOTH.md) gives a peak rate at most $O(h^3)$. Choose $h$ a sufficiently large constant times $M^{-p/(p-1)}$ for $p>1$. For $p=1$ the cost is bounded independently of $h$. This proves (3) for freely selectable waves. Any actual source class contained in the admissible set inherits the lower bound. Its upper bound requires a separate construction.

### An explicit asymptotic lower bound

The constant for the maximum tidal rate can be bounded without the unknown global continuity constants. Write $J_W=J/a_b^{3/2}$ for the required step in $\mathcal W$. With this observable in the budget,
$$
 \boxed{\liminf_{M\to\infty} M^3 r_\infty(M)
 \ \ge\ \frac{A_3 J_W^3}{128}.}                                  \tag{4}
$$
For the degree-20 example this right hand side is about $1.34\times10^{12}$ in model units. This is an asymptotic bound. It supplies no finite threshold of applicability.

For a candidate with expansion contrast $\theta$ of peak magnitude $R$, denote differences from the hiding solution by $\Delta$. The first step in the [inverse estimate](../causal/SMOOTH.md) gives
$$
 \Delta Y=b(t)\dot\theta+O(R),\qquad b=-\frac{9a^5q}{k^2(k^2-3)} .
$$
Indeed the matter state differences and their first derivatives are $O(R)$ and only differentiating the rate in the formula for the clock contributes $\dot\theta$. Eliminate the normal derivative $z$ by the density constraint. Then
$$
 \Delta\mathcal W=c(t)\Delta Y''+c_1(t)\Delta Y'+c_0(t)\Delta Y+O(R),
 \qquad c=L/a^2,\qquad -cb=\frac{9a^2}{2k^2(k^2-3)}=:P .
$$
All error constants here are independent of the candidate. The background $a$ is $C^3$ and the coefficients $c,c_1,c_0$ have bounded derivatives through orders three, two and one, respectively.

Convolve the indicator of $[-1/2,1/2]$ with itself four times to obtain $\chi$. It is nonnegative, of unit integral, supported on $[-2,2]$, with $\chi(0)=2/3$. Its fourth derivative as a measure has weights $(1,-4,6,-4,1)$ at the five integers, of total variation 16. Test the tide with $\varphi_h=-\chi'((t-t_b)/h)/h$ at small $h$. The exact hiding solution gives integral $2J_W/3+O(h)$ by its one-sided slopes. A candidate with continuous tide and $|\dot{\mathcal W}|\le M$ gives absolute integral at most $Mh$ by parts. On the other hand
$$
 \left|\int \varphi_h\Delta\mathcal W\,dt\right|
 \le R\left(16P_b h^{-3}+O(h^{-2})\right).
$$
To see this, integrate by parts onto the test and coefficients first, leaving $\Delta Y$ undifferentiated. Substitute its expression above and transfer the derivative of $\theta$ once more. Only $\int cb\,\theta\,\varphi_h'''$ up to sign uses three derivatives on the test. Its absolute bound uses the five weights with $P=P_b+O(h)$. All terms with at most two derivatives on the test are bounded by its scaled integral norms. The value and first derivative of $\Delta Y$ are continuous so no boundary terms occur at saturation. Taking $h=J_W/(2M)$ and $J_W/P_b=6A_3$ gives (4). This local lower bound even allows a nonzero initial tide with the same initial matter and compatible corner data.

The [checker](check_regularity.py) tests the angular Hessian coefficients, gauge cancellations, null curvature calculation, cubic normalization, derivative stencil and a transition polynomial. It compares the three jump predictions with one-sided estimates from the inverse solution to within three parts per million. These checks do not certify source availability or empirical detectability.
