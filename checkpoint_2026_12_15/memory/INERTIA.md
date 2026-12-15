# Leading effect of removing high frequencies

Fix the quiet marker experiment, launch, harmonic and regularity assumptions of [the continuity estimate](CONTINUITY.md). Use finitely many [groups](../../checkpoint_2026_12_14/net/SPECTRA.md) with fixed weights $\alpha_i$ and fixed periods $T_i$, no detuning, and take all cutoffs $N_i$ to infinity. The comparison $*$ is the **infinite train** of these same groups, with its small image correction. Use $N$ as a subscript for the vector of cutoffs. Define
$$
 J=K_*-K_N,\qquad
 M_p=\sum_{i,n\ge N_i}\frac{w_{in}}{\Omega_{in}^p},\qquad
 m=M_2\sim\frac{100^2}{12\pi^4}\sum_i\frac{\alpha_i T_i^3}{N_i^3}.
$$
Here $J$ is the omitted tail, unrelated to the momentum perturbation. The asymptotic follows by inserting $\Omega_{in}=2\pi(n+1/2)/T_i$ and $w_{in}=4\alpha_i100^2/[T_i(\Omega_{in}^2+100^2)]$, then summing the leading inverse fourth powers by integral comparison.

For the homogeneous first-turn time and each of the four marker responses **evaluated at the corresponding background turn**,
$$
 \boxed{\mathcal O_N=\mathcal O_*+m\,\mathcal O^\sharp+o(m)}.            \tag{1}
$$
The coefficient is a sensitivity of the coupled equations. The rule below determines its source and jump conditions. Its sign and whether it vanishes depend on the observable. Doubling every cutoff gives $m_{2N}/m_N\to1/8$. Thus $(8\mathcal O_{2N}-\mathcal O_N)/7=\mathcal O_*+o(m)$, and consecutive differences have limiting ratio $1/8$ if the coefficient is nonzero. This extrapolation has no specified accuracy at a particular cutoff. Fixed frequency errors, image corrections relative to a lone exponential, and numerical integration errors need their own analysis.

## The source from the omitted modes

Keep the histories fixed for now and use the notation of [the clock calculation](KERNEL.md). The additional source per unit $m$ for the finite bath relative to the train is
$$
 \boxed{Z_{\rm src}=-f',\qquad
 (\delta Z)_{\rm src}\,d\eta=-dv+b f'\,d\eta.}                       \tag{2}
$$
The second expression acts under integration against continuous piecewise smooth multipliers. At a shoulder join it includes an atom $-[v]=-cu\chi[g_\phi]$, with jumps taken right minus left. Keeping only classical derivatives on smooth pieces would miss it. For fixed drives the stored energy changes per unit $m$ approach $-f^2/2$ and $-fv$ away from joins, by integrating the two work equations. In the scalar equation $u'=\dots-g Z/c^3$, substituting the local source gives a factor $1-mg^2/c^2$ on the left multiplying $u'$, plus the term from differentiating $cg$. This explains the inertial interpretation. The other state changes enter (1) as well.

To prove (2), put $C_2(t)=\sum_{\rm tail}w\cos(\Omega t)/\Omega^2$. Then $|C_2|\le m$, $C_2(0)=m$ and $C_2/m\to0$ locally uniformly on $0<t\le4.2$. Indeed for a fixed group the geometric partial sums are bounded away from return at $t=T_i$, so summation by parts gives $O(N_i^{-4})$ on every such compact interval. For right-continuous $h$ of bounded variation extend by zero to the left and include the atom at zero in $dh$. The second primitive of $J$ is $m-C_2$. Consequently
$$
 \frac1m\int_0^t (J*h)(x)\,dx
 = h(t)-\int_{[0,t]}\frac{C_2(t-r)}m\,dh(r)
 \ \longrightarrow\ h(t-).
$$
The left side is uniformly bounded by $2B(h)$ with $B$ from the clock calculation. Dominated convergence gives convergence in $L^1$. Integrating by parts against a Lipschitz $a$ gives the weighted limit $\int_{[0,t)}a\,dh$ with the terminal atom excluded. For $h=f'$ this proves $(J*f)/m\to f'$ in $L^1$ and at smooth endpoints since $f(0)=0$. For the tangent use $h=v-\zeta f'$ and $h=f'$ with the external multiplier $\zeta$ in the second term. The two contributions combine to $d(v-\zeta f')+\zeta\,df'=dv-bf'\,d\eta$. Negating both limits gives (2). The pointwise tangent force has no corresponding convergence assertion.

A stronger test estimate holds if $a(t)=0$ and $a'$ has bounded variation. The error in replacing $\int_0^t a(J*h)$ by $m\int_{[0,t]}a\,dh$ is at most $M_3 B(h)(\|a'\|_\infty+\operatorname{Var}a')$. Interchange the integrals of $a'$ and $C_2\,dh$ after integration by parts and use the bound $M_3$ on the primitive of $C_2$ starting at zero. The full event maps in (1) need no such vanishing multiplier.

## Procedure and proof with feedback

Apply the following differentiation to the train equations. The superscript $\sharp$ denotes change per unit $m$ and $\delta$ remains the separate marker variation. All independent initial changes with superscript $\sharp$ are zero. Differentiate the smooth local terms, clocks, work equations, moving boundaries and event evaluation as well as the convolutions. The two extra terms (2) use only reference histories.

### First solve for background shifts

Work initially at equal conformal times, extending slightly beyond the reference turn. By [continuity](CONTINUITY.md), since the second primitive of $J$ is bounded by $2m$, the background difference divided by $m$ is uniformly bounded along with its first derivative. Use
$$
 Z^\sharp=K_* * f^\sharp-f_*',\qquad f^\sharp=(cgu)^\sharp .
$$
Indeed $\|J\|_\infty\to0$, so $J*(f_N-f_*)=o(m)$ uniformly. The remaining tail term has the bounded $L^1$ limit just proved and converges pointwise away from joins. The local background functions are Lipschitz and smooth on each traversed branch. Their first-order Taylor remainders divided by $m$ are bounded and tend to zero off the finitely many reference joins. The common inactive branch is unchanged. Thus in the integrated equations the remainders tend to zero by dominated convergence. Grönwall gives uniform convergence of the state quotients to the linearized solution and $L^1$ convergence of their derivatives. No jump in the background sensitivity is needed because the background rates are continuous.

For a transverse event $h_j(B)=0$ in the background state $B$, the conformal time shift is
$$
 d_j=-\frac{Dh_j(B_*) B^\sharp}{(h_j(B_*))'}\bigg|_{\eta_j}.
$$
Include the turn $H=0$ and all moving coefficient joins. Pass to aligned labels $z$ equal to **reference** conformal time. Use the increasing piecewise affine map $\eta_N(z)$ interpolating corresponding joins and endpoints. It has the expansion $\eta_N(z)=z+m d(z)+o(m)$ also in first derivative on each piece, where $d$ interpolates the $d_j$ and $d(0)=0$. The aligned state quotient now tends uniformly to $B^\sharp+d B_*'$. The aligned $Z$ quotient tends to $Z^\sharp+d Z_*'$ in $L^1$ and at the turn, since the tail limit for $f'$ is locally uniform away from its jumps. For the latter observation split $df_*'$ into its finite jumps and bounded densities and use $\|C_2/m\|_1\to0$. The aligned quotient for $f_N'(\eta_N(z))$ is bounded and converges in $L^1$ by the branch formulas. Here $f_N'$ denotes differentiation in the bath's own conformal time. The same bounded convergence on the branches holds for $g_\phi$, $V''$ and derivatives of the guarded transfer profile by their piecewise smooth definitions.

### Then differentiate the marker response

Use aligned labels on the wall and on both null triangles in [the continuity proof](CONTINUITY.md). Hereafter $\sharp$ on a state denotes its aligned quotient limit. For a source $h$ with aligned quotient $h^\sharp$, the train contribution to the convolution variation is
$$
 \int_0^z K_*(z-r)(h^\sharp(r)+d'(r)h_*(r))\,dr
 +\int_0^z K_*'(z-r)(d(z)-d(r))h_*(r)\,dr .
$$
The train is smooth from the right through the whole lag interval. Use the product rule for the external $\zeta$ in the tangent kernel. Include $\eta_N'$ when transforming all integrated rates to the label $z$.

For the tail terms one can set every argument and multiplier equal to the reference at a cost $o(m)$ **before** applying (2). The continuity bound and the Lipschitz reference give $O(m)$ differences at aligned labels. This includes sources with jumps because both histories now use the same branches and only the reference has to be Lipschitz within each branch. Differences in the sources and external factors cost $O(m)\|J\|_\infty$. For lag changes use
$$
 \int_0^z |J(\eta_N(z)-\eta_N(r))-J(z-r)|\,dr
 \le C m\|J'\|_{L^1[0,4.2]}=o(m).
$$
Interpolate between the two lag maps, whose slopes in $r$ have magnitude bounded below. For each group the squared $L^2$ norm of its weak derivative tail on $[0,T_i]$ is $(T_i/2)\sum_{n\ge N_i}w_{in}^2\Omega_{in}^2=O(N_i^{-1})$ by sine orthogonality. This proves the needed $L^1$ decay for the fixed finite mixture.

Equation (2) now contributes explicitly to the integrated $s$ and optional $\delta E$ equations, with multipliers $-g/c^3$ and $f$. In particular the aligned limiting solutions have the additional jumps
$$
 [s^\sharp]=\frac{g}{c^3}[v_*],\qquad [(\delta E)^\sharp]=-f[v_*].
$$
These are jumps of the **cutoff sensitivity**. The underlying marker states remain continuous at each finite cutoff. The jumps are consistent with the material identity $-u[s^\sharp]=c^{-4}[(\delta E)^\sharp]$. The alignment already incorporates the displacement of each coefficient join.

### Why the wave and surface limits exist

For clarity, the limiting operation for the coupled problem can be justified by compactness. All aligned quotients in the continuity proof are bounded. Subtract from each surface quotient the explicit cumulative reference tail terms just isolated for $s$ and $\delta E$. The remaining rates are bounded uniformly, since the other terms are piecewise smooth with bounded quotients and the lag and source replacement errors above are uniformly $o(m)$ before division. Therefore these remainders are equi-Lipschitz. Along a subsequence the surface quotients converge in $L^1$ and at the turn by the weighted limit in (2). The dust states and the receiver master trace and normal derivative converge uniformly at quotient level.

Use (2) of [the wave comparison](CONTINUITY.md) for the fields $\Phi_j,P_j,Q_j$.

* The $P_j$ quotients have bounded $z$ derivatives on each column. In the first line, integrating them in the column label gives equicontinuity in both variables by boundedness, the row derivative bound and Lipschitz limits of integration. The quotients of the null coordinate derivatives converge in $L^1$ and are bounded. The moving exterior cut contributes the ordinary lower-limit term $-P_{o,*}(z,p_*)V_{o,*}'(p_*)p^\sharp$. On the positive branch obtain $p^\sharp$ by differentiating $V_o(p)=V_{o,d}(z)$, and on the inactive branch set it to zero. This product converges uniformly through initial clipping because the reference integrand vanishes at the clipping corner by quiet data. The same holds with $\Phi_{o,*}$ in place of $P_{o,*}$. Thus the $\Phi_j$ quotients have a uniformly convergent subsequence.
* The two incident $Q$ integrals then converge at quotient level uniformly, including the exterior dust output since it depends only on the dust state, trajectory and interior incident $Q$. The algebraic wall output uses the incident $Q_w$, wall master states and background factors in proper time. Hence the exterior diagonal $P_o$ quotient converges uniformly and so does the full exterior $P_o$ quotient by the column equation.
* The shifted dust input $P_{o,N}(z,p_N(z))$ additionally needs the reference derivative in its second argument. In the column equation $P_{o,*}(r,r)$ is Lipschitz, differentiable for almost every $r$. The integral term is differentiable in $r$ in the interior by $\partial_r\Phi_{o,*}=P_{o,*} V_{o,*}'$. On the positive cut the map $z\mapsto p_*(z)$ has derivative bounded below, so the exceptional labels have a null preimage. This gives almost everywhere and $L^1$ convergence of the shifted input quotient. It suffices for the dust equations and the transmitted interior diagonal $P_i$. The latter enters the field through integration in the column label.

Passing to the limit now gives precisely the differentiated integral equations with sources (2). Their solution is unique in the bounded integral class with the indicated traces. Subtract two limits and all prescribed shift, moving-cut and tail terms cancel. The homogeneous Grönwall estimate of the continuity proof, using essential bounds where needed, gives zero. Hence the full sequence has the same limits. In the vacuum control simply omit the dust map and moving cut.

Finally apply the ordinary derivative of the [turn outputs](../pulse/TRANSFER.md) at the aligned endpoint, including the proper clock integral, the marker's own event shift and the background force. The endpoint is away from the coefficient joins and no instantaneous $\delta Z$ is required. This proves (1) for the stated first variations. The argument leaves open the sign and magnitude of the sensitivity for any particular launch, high-degree uniformity and nonlinear evolution.

[The checker](check_inertia.py) verifies the cumulative single-tone integrals, work and jump signs, and leading mass factor. It also tests a prescribed ramp with a kink and a discontinuous tangent against a finite band of omitted tones, including shifts in join and evaluation times proportional to the band mass. These tests exercise the sources in (2). Solving for the coupled sensitivity in (1) would require the differentiated wall and wave evolution.
