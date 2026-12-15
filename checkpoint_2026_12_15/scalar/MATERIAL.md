# Why pressure cannot be inferred from density at the bounce

**The total density reaches a maximum while the pressure is still increasing.** Each density just below that maximum occurs twice, with different pressures. Thus a single function of density cannot give the pressure even locally across the turn. The commonly used ratio $\dot p/\dot e$ diverges. The linearized material equations themselves remain regular there.

These claims concern the [current and oscillator model](../../checkpoint_2026_12_13/bath/ACTION.md) on the smooth branch after the scalar clears the shoulder. The quantitative estimates use the [specified two-mode launches](../../checkpoint_2026_12_13/bath/TURN.md) and include the [finite mixtures with independent small errors](../../checkpoint_2026_12_14/net/SPECTRA.md). The perturbations evolve on a **supplied** induced metric. Coupling this response to gravity requires the bulk equations and matching conditions.

## What carries the stress

Use wall proper time $t$ on the background, $H=\dot a/a$, number density $n$, $c=n^{-1/3}=a/4.7$ on the background, and $u=\dot\phi$. From shoulder exit onward $g=\sqrt8$, $V''=0.0025$, and the scalar no longer couples to the transfer store. There is no incident flux. Primes on $V$ denote field derivatives. Use $\mathcal D=U^\mu\nabla_\mu$ along the single material velocity. Write $X=c^2x$, $d=c^4D$, $r_0=c^4\rho$ in the notation of the current model. Since $\mathcal D X=-0.01X$, $\mathcal Dd=0.01X^2$ and $\mathcal D r_0=0$, the combination $Q=X^2/2+d+r_0$ is advected exactly. The separate labels need not be evolved to recover stress in this regime.

Let $W_i=(Y_i,\pi_i)$ denote each internal pair in displaced coordinates, $I(Y,\pi)=(-\pi,Y)$, and $b_1=(1,0)$. In this section $Z_N$ denotes the actual force sum, with the subscript counting internal modes. Set
$$
\begin{aligned}
\mathcal D W_i &= \Omega_i IW_i/c+\lambda_i g\,\mathcal D\phi\, b_1,
& E_b&=\tfrac12\sum_i |W_i|^2,\qquad Z_N=\sum_i\lambda_iY_i,\\
R&=c^{-4}(Q+E_b),& F&=-g c^{-4}Z_N,\\
e&=u^2/2+V+R,& p&=u^2/2-V+R/3,\\
h_m&=4R/3,& h&=e+p=u^2+h_m.
\end{aligned}
$$
Here $e,p$ exclude constant tension. The background obeys $\dot u=F-V'-3Hu$, $\dot R=-4HR-uF$ and $\dot e=-3Hh$. The form of $F$ follows from the interaction energy already included in $R$.

On all these backgrounds the [density trigger](../../checkpoint_2026_12_12/autonomous/TRIGGER.md) required $d\ge2.4\times10^{-6}$ before the climb, and $d$ never decreases. The [expansion bound](../../checkpoint_2026_12_14/tensor/ECHO.md) and its [mixture extension](../../checkpoint_2026_12_14/net/SPECTRA.md) give $0.966<c<1.224$ from shoulder exit through 5.5 proper time units after the minimum. Hence
$$
h_m\ge \frac{4(2.4\times10^{-6})}{3(1.224)^4}>1.4\times10^{-6}.
$$
In particular the velocity variable below can be recovered without division by $H$.

## A two-valued pressure law

Use subscript $\mathrm{turn}$ for the first radius minimum. There $\dot H>0.00226$, $\dot e=0$, $\ddot e=-3\dot Hh<0$, and
$$
\dot p_{\rm turn}=2u_{\rm turn}(F_{\rm turn}/3-V'_{\rm turn})>3.2\times10^{-6}.
$$
The last sign needs control of the oscillator force. Here are the details.

* During contraction $\dot H\le 4.7^{-2}-2(9.391)4.7^{-4}<0.0068$ by the [radius estimate](../../checkpoint_2026_12_14/tensor/PATHS.md). From $H(0)<-0.0134$, the turn occurs later than 1.97 proper time units from cutoff and earlier than 4.824. Its conformal time $\eta$ is below $4.824/0.966<5.5$ with $d\eta=dt/c$.
* Let $P=c^3 u$, $F_s=-V'$ and $Z$ be the exponential filter of the actual drive $gcu$, initialized to zero at cutoff, retaining the earlier variable $g$. The [kernel estimates](../../checkpoint_2026_12_14/net/SPECTRA.md) give $|\delta|=|Z_N-Z|\le0.000162$ until the turn. From the [turn proof](../../checkpoint_2026_12_13/bath/TURN.md), $0.007925<F_s<0.008$ from shoulder exit to the turn and $0\le z=Z/P\le22$. On $4\le z\le22$,
$$
\frac{dz}{d\eta}=100(g/c^2-z)+gz^2-\frac{z}{P}(c^4 F_s-g\delta)<-50.
$$
  This follows by convexity of the first two terms and the two endpoint tests. Shoulder exit is before $\eta=0.046$. Hence $z\le4$ by $\eta=0.41$ and thereafter.
* Set $L=P-gZ/100$. From shoulder exit $0<L\le u$ and $\dot L=c^3 F_s-g\delta/c-8u\le0.0086-8L$. Initially $L<0.028$. Once $z\le4$, $L\ge0.8868P$ and $\dot L\ge0.0066-10.1L$. Since $t\le\eta$ during contraction, the upper inequality applies for at least $1.97-0.044$ time units and the lower for at least $1.97-0.41$. Both transient exponential factors are below $2^{-15}$. Thus $0.00065<L_{\rm turn}<0.001076$ and $P_{\rm turn}<0.001214$.
* It follows that $|Z_{N,\rm turn}|<4(0.001214)+0.000162<0.00502$, so $|F_{\rm turn}|<0.01631$. Using $u_{\rm turn}>0.00065$ yields the claimed pressure slope.

For a small density deficit $\epsilon=e_{\rm turn}-e>0$, Taylor expansion gives
$$
p_{\rm expanding,contracting}(e)=p_{\rm turn}\pm
\dot p_{\rm turn}\sqrt{\frac{2\epsilon}{3\dot H_{\rm turn}h_{\rm turn}}}+O(\epsilon).
$$
The coefficient of $\sqrt\epsilon$ exceeds $0.00099$ in model units, since $h_{\rm turn}\le2(e-V)_{\rm turn}<0.00102$. Correspondingly
$$
\frac{\dot p}{\dot e}=-\frac{\dot p_{\rm turn}}{3\dot H_{\rm turn}h_{\rm turn}}\frac1{t-t_{\rm turn}}+O(1).
$$
The magnitude of the residue exceeds 0.15. The negative value just after the turn gives no evidence of a negative squared propagation speed. This ratio measures the slope along the homogeneous history. The underlying material has several independently perturbable states.

## Linear response including the clock perturbation

Let $\mathbb S$ be a scalar harmonic on the unit three-sphere with $-D^2\mathbb S=\ell(\ell+2)\mathbb S$ and $\kappa^2=\ell(\ell+2)/a^2$. Use $\ell\ge2$ and write
$$
ds^2=-(1+2A\mathbb S)dt^2+2B_4D_i\mathbb S\,dt\,dx^i
+a^2(1-2\Psi\mathbb S)\gamma_{ij}dx^i dx^j .
$$
The spatial shear potential in the spatial metric is set to zero. Newtonian gauge also sets $B_4=0$. Use the covariant velocity $U_i=vD_i\mathbb S$ so $U^i=a^{-2}(v-B_4)D^i\mathbb S$. Suppress the harmonic in the perturbation amplitudes. Define
$$
\chi=\delta\phi,\quad s=\delta(\mathcal D\phi)=\dot\chi-Au,\quad
N=\delta\log n,\quad r=\delta R,\quad m=h_m v,\quad J=m-u\chi .
$$
Then
$$
\begin{aligned}
\delta e&=us+V'\chi+r,& \delta p&=us-V'\chi+r/3,& \delta T^t{}_i&=J D_i\mathbb S,\\
r&=h_mN+c^{-4}(\delta Q+\sum_i W_i\cdot\delta W_i),&
\delta F&=\tfrac43 FN-g c^{-4}\sum_i\lambda_i\delta Y_i .
\end{aligned}
$$
There is no linear anisotropic stress. The local conformal clock advances at rate $c^{-1}[1+(A+N/3)\mathbb S]$ in coordinate time. The number equation and internal evolution give
$$
\begin{aligned}
\dot N&=3\dot\Psi+\kappa^2(v-B_4),\qquad \dot{\delta Q}=0,\\
\dot{\delta W_i}&=\frac{\Omega_i}{c}I\big[\delta W_i+(A+N/3)W_i\big]
+\lambda_i g(s+Au)b_1 .
\end{aligned}
$$
The scalar and material momentum equations are
$$
\begin{aligned}
\dot\chi&=s+Au,\\
\dot s&=-3Hs-(\kappa^2+V'')\chi+3u\dot\Psi+(F-V')A+\delta F-\kappa^2 u B_4,\\
\dot m&=-3Hm-r/3-h_m A+F\chi.
\end{aligned}
$$
For the shift sign, the spatial gradient flux of the scalar wave equation is proportional to $\chi+uB_4$. For the sign of $F\chi$, the material divergence is $F\nabla_\nu\phi$ with the opposite source for the scalar. Differentiating $r$ and adding the stresses gives
$$
\begin{aligned}
\dot r&=-4Hr+h_m\dot N-F(s+Au)-u\delta F,\\
\dot{\delta e}&=-3H(\delta e+\delta p)+3h\dot\Psi+\kappa^2(J-h B_4),\\
\dot J&=-3HJ-\delta p-hA .
\end{aligned}
$$
Use the algebraic $r$ or evolve it in place of $N$ with $N$ recovered from the algebraic equation. Counting both as independent without that initial constraint would introduce spurious data. One can prepare perturbations of $Q$ from $X\delta X+\delta d+\delta r_0$. Label variations leaving this sum fixed have no further effect on stress in this regime.

Under $t\mapsto t+T(t)\mathbb S$ the changes are $A\mapsto A-\dot T$, $B_4\mapsto B_4+T$, $\Psi\mapsto\Psi+HT$, $v\mapsto v+T$, $J\mapsto J+hT$ and $\delta b\mapsto\delta b-\dot b T$ for every background scalar $b$. The comoving combinations $\delta e+\dot e J/h$ and $\delta p+\dot p J/h$ remain well-defined at $H=0$. Uniform-density slicing fails there because a time shift cannot change $\delta e$ at that instant.

**Exponential comparison.** For the [reduced model](../../checkpoint_2026_12_13/bath/ACTION.md) with no freely prepared internal motion, use $Z$ with $\dot Z=100(gu-Z/c)$, $F=-g c^{-4}Z$. Keep $r,N$ and evolve
$$
\dot z=100\left[g(s+Au)-\frac{z+Z(A+N/3)}{c}\right],\qquad
z=\delta Z,\qquad \delta F=\tfrac43 FN-g c^{-4}z .
$$
The same equation for $\dot r$ applies. Match $r$ initially to $h_mN+c^{-4}(\delta Q+\delta E_b)$ with the reservoir energy and $z$ consistent with the chosen preparation. This model has a different response from the finite spectra at their first return.

## A perturbation invisible in the initial stress

At the turn compare two solutions with identical prescribed metric perturbations. Use their differences, so $A=B_4=\Psi=0$. Let $\Lambda=(\sum_i\lambda_i^2)^{1/2}$. One may choose
$$
\chi=s=v=\delta Q=\delta\pi_i=0,\quad
\delta Y_i=\varepsilon\lambda_i/\Lambda,\qquad
N=-\varepsilon Z_N/(\Lambda c^4 h_m).
$$
Then $r=\delta e=\delta p=J=0$ at that instant. All components of the linear stress agree. However,
$$
\delta F=-\frac{\varepsilon g}{c^4}
\left[\Lambda-\frac{Z_N^2}{\Lambda(Q+E_b)}\right].
$$
By the [series estimates](../../checkpoint_2026_12_14/net/SPECTRA.md) at zero lag, $9.9<\Lambda<\sqrt{101}$. The infinite sum for any one group with unit fraction is at least $100(1-2\cdot2^{-599})$. Truncation costs less than $0.373$ and relative weight errors at most $10^{-8}$. With $Q\ge2.4\times10^{-6}$ and $|Z_N|<0.00502$ the bracket is strictly positive. For nonzero $\varepsilon$ the response at the turn satisfies
$$
|\dot{\delta p}|=\tfrac23 u|\delta F|>0.010|\varepsilon|,
\quad \ddot J=-\dot{\delta p},
\quad \frac{d^3\delta e}{dt^3}=-(6\dot H+\kappa^2)\dot{\delta p}.
$$
Indeed $\dot J=\dot{\delta e}=\ddot{\delta e}=0$ there by conservation. Initial stress alone misses a pressure difference at first order in elapsed time and a density difference at third order. This tests freely specified material data at the turn. It does not demonstrate that the displacement can be produced from a quiet initial reservoir by the original launch, or that a chosen bulk state is compatible with both sets of boundary data.

## The same ambiguity with gravity included locally

The [local analytic construction](BULK.md) permits a stronger comparison. At the homogeneous minimum use its round initial slice, zero time derivative of the spatial metric, unit lapse and zero shift. Keep the velocity normal to the slice, the scalar and its proper derivative unchanged, and all material labels and $\pi_i$ fixed. For a real harmonic set
$$
Y_i(x)=Y_{i,0}+\varepsilon\mathbb S(x)\lambda_i/\Lambda,\qquad
n(x)=n_0\left[\frac{Q+E_{b,0}}{Q+E_b(x)}\right]^{3/4},
$$
where subscript $0$ denotes unperturbed values. This is positive analytic data for the marker, and $R$ stays exactly constant on the initial slice. The full initial stress and the Israel curvature agree exactly with the homogeneous data. The local material expansion and its first proper derivative agree too, by the [local sign formula](BULK.md) at zero density contrast. The new initial data need not have the same integrated marker number or past history.

Compare the linear terms of the two analytic solutions, with $A=B_4=0$ throughout. At the slice $\Psi=\dot\Psi=0$ and the variations are precisely those of the invisible displacement above. In particular $|\dot{\delta p}|>0.010|\varepsilon|$ still holds, since it requires only the initial geometry and first time derivatives. The [scalar Gauss equation](INTRINSIC.md) reads
$$
-\ddot\Psi-4H\dot\Psi+\frac{2(3-\ell(\ell+2))}{3a^2}\Psi
=(1-2e-3p)\delta e-3(1+e)\delta p .
$$
At the slice it implies $\ddot\Psi=0$, then $\dddot\Psi=3(1+e)\dot{\delta p}$. As a result
$$
\delta(\mathcal D\,{}^{(4)}\!R)=-18(1+e)\dot{\delta p},\qquad
\frac{d^3\delta e}{dt^3}=[9h(1+e)-6\dot H-\kappa^2]\dot{\delta p}.
$$
The density formula now includes $3h\dddot\Psi$ from conservation. Its bracket is negative even at degree two. The first formula is a change in the proper derivative of the intrinsic scalar curvature, obtained from $R^{(4)}/6=e-e^2-3p-3ep$ to linear order.

There is also a direct effect on material volumes. For $\Theta=\nabla_a U^a/3$, the variation is $-\dot\Psi-\kappa^2 v/3$ here. At the initial slice $v=\dot v=0$ and $\ddot v=\dot{\delta p}/(2h_m)$ by differentiating the material momentum equation. Hence
$$
\delta(\mathcal D^2\Theta)=-\left[3(1+e)+\frac{\kappa^2}{6h_m}\right]\dot{\delta p}.
$$
These proper derivatives compare the same material minimum event because $\delta\Theta=0$ there. The two solutions have the same initial acceleration of the volume scale but differ at the next derivative. The construction allows the surrounding vacuum geometries to differ. It gives no nonuniqueness for complete initial data including the internal variables and bulk gravity, and no estimate uniform in degree for the size of the analytic neighborhood.

## A finite-time estimate uniform in both mode counts

For the finite oscillator groups use $\omega^2=\kappa^2+0.0025$ and
$$
\mathcal U^2=|s|^2+\omega^2|\chi|^2+|r|^2+3\kappa^2|m|^2+
|\delta Q|^2+\sum_i|\delta W_i|^2.
$$
There is a common finite constant $C$ over the specified background family such that, from any time $t_0$ on the smooth branch to the end of the proved expansion interval,
$$
\mathcal U(t)\le e^{C(t-t_0)}\mathcal U(t_0)+
C\int_{t_0}^t e^{C(t-\tau)}
\left[(1+\kappa)|A|+|\dot\Psi|+\kappa^2 |B_4|\right]\,d\tau .
$$
The constant does not depend on $\ell\ge2$, the number of oscillator groups, the number of internal modes or their largest frequency.

There is a possible difficulty in the oscillator equation. The forcing by the clock variation contains $\Omega_i IW_i$ evaluated on the background. To control it, let $f=gcu$ along the entire background history from cutoff. The drive is continuous and piecewise differentiable with uniformly bounded total variation. Indeed $|W|^2=\sum_i |W_i|^2\le 2c^4 e$, so $|Z_N|\le\Lambda |W|$ is uniformly bounded. The background scalar equation including the earlier bounded store force therefore bounds $\dot u$. The function $g(\phi)$ is Lipschitz on the traversed field range, $u,H,c$ are bounded and the interval has bounded duration. This argument uses the initially quiet reservoir, the fixed trigger parameters and the bounds in the [turn](../../checkpoint_2026_12_13/bath/TURN.md) and [expansion](../../checkpoint_2026_12_14/tensor/ECHO.md) proofs.

In conformal time $W_i(\eta)=\lambda_i\int_0^\eta e^{\Omega_i I(\eta-x)} b_1 f(x)\,dx$. Orthogonality and one integration by parts give
$$
\left(\sum_i|\Omega_i I W_i|^2\right)^{1/2}
\le\Lambda\left(|f(0)|+|f(\eta)|+\operatorname{Var}_{[0,\eta]} f\right).
$$
This avoids estimating the forcing by the largest frequency.

Since $h_m$ has a uniform positive lower bound, the algebraic relation for $r$ bounds $|N|$ by a constant times $\mathcal U$. The same holds for $|\delta F|$. In the time derivative of $\mathcal U^2$ the pairs $(\dot\chi,\dot s)=(s,-\omega^2\chi)$ and $(\dot r,\dot m)=(\kappa^2m,-r/3)$ cancel exactly, as do the internal rotations. The varying spatial weights have derivatives controlled by $|H|$ since $\dot\kappa=-H\kappa$. In the momentum equation $\kappa|\chi|\le\mathcal U$ handles the force. The remaining terms are bounded by a constant times $\mathcal U$ times the sum of $\mathcal U$ and the three metric inputs displayed above. Integration gives the estimate, using a regularized norm at zero if needed.

The estimate controls finite-time response to a given geometry. It supplies no small amplification factor, no bound on the metric inputs, and no stability theorem for the coupled gravitational problem. The [checker](check_material.py) tests the stress and clock identities, time shifts, conservation, the pressure bounds, the invisible displacement, the local curvature and expansion derivatives and the principal cancellations. The functional estimate also requires the analytic arguments above.
