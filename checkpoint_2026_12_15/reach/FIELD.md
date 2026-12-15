# A polar region turns twice from quiet oscillators

**A local existence result.** There are contracting initial spheres on which the material density, total energy density, expansion and marker density are each spatially uniform. Every oscillator starts at its instantaneous equilibrium with zero velocity. With no supplied drive, the material near a pole changes from contracting to expanding and then back to contracting. During a subsequent interval both total volumes increase while the polar region shrinks. On the same initial data with the coupling removed, that region is expanding during the interval.

The mechanism uses a nonuniform scalar field, initially rolling downhill. Kinetic energy compensates its potential and spatial gradient energies. Even with zero initial oscillator force, its **first derivative** enters the second proper derivative of the material expansion. We tune the initial sphere near a double zero of expansion so that this effect can change the sign. We obtain analytic solutions for sufficiently short times by an implicit function argument. No numerical time interval of validity follows.

The initial data are freely chosen **after the shoulder**. The calculation uses the conformally round class of [local wall and bulk solutions](LOCAL.md) with free gravitational data. It does not produce these initial states from the incoming pulse or match the remote donor. In particular, the initial pressure, momentum flux and anisotropic stress vary across the sphere. The result concerns the local, nonlinear field equations. The leading mechanism depends only on the summed squared coupling, with no demonstrated need for a delayed return of the reservoir.

## Initial data and two geometric constraints

Use the notation of [the local evolution](LOCAL.md). The initial metric is round of radius $a$, with $r=a^{-2}$. The Gaussian expansion is spatially constant $H$, the material is normal to the slice, and the prescribed $\widehat h$ is the unit round metric throughout. Hence the shear of the Gaussian slices vanishes. Take any fixed finite [allowed spectrum](../../checkpoint_2026_12_14/net/SPECTRA.md), with squared couplings summing to $98<B=\sum_j\lambda_j^2<101$ by [the spectral bounds](../scalar/MATERIAL.md). Set
$$
 c=a/4.7,\quad n=c^{-3},\quad X=d=0,\quad r_0=c^4R,\quad
 Q_j^{\rm osc}=\lambda_j G(\phi)/\Omega_j,\quad \pi_j=0.
$$
Here $R$ is a positive spatial constant to be chosen. The total count equals $2\pi^2(4.7)^3$. The displaced coordinates $Y_j$ vanish, giving $E=F=0$ and no initial material acceleration. The initial current potentials exist by the quiet construction in [LOCAL.md](LOCAL.md). Subsequent clocks, internal motion and scalar evolution follow the equations there.

Let $\chi$ be polar angle and $z=\sin^2\chi$. Subscript $p$ denotes the pole, and $\langle\cdot\rangle$ denotes the initial volume average. On the quadratic branch of the [potential](../../checkpoint_2026_12_12/autonomous/MODEL.md) put
$$
\begin{aligned}
 V(\phi)&=0.00125(\phi-\phi_*)^2,\qquad
 \phi_*=0.001215+\sqrt{2(0.01272)/0.0025},\\
 \phi&=\phi_p+A(z-sz^2),\quad \phi_p=0.006,\quad A=10^{-5},\quad 1\le s\le1.5,\\
 w&=|D\phi|^2=4r A^2 z(1-z)(1-2sz)^2,\quad
 \delta V=V(\phi)-V(\phi_p),\\
 u&=\sqrt{u_p^2-2\delta V-w},\qquad u_p=0.001.
\end{aligned}
$$
Thus $e=V(\phi_p)+u_p^2/2+R$ throughout. Write $p_p=-V(\phi_p)+u_p^2/2+R/3$. The spatial trace pressure is $p=p_p-2\delta V-2w/3$. With $\mathcal L={}^{(4)}R/6$ we have the exact initial identities
$$
\begin{aligned}
 \ell(R)&=\mathcal L_p=e-e^2-3(1+e)p_p,\qquad \ell_R=-3u_p^2-4R,\\
 D_0(z)&=\mathcal L-\ell
 =6(1+e)\delta V+[2(1+e)+3u_p^2-6\delta V]w-4w^2 .
\end{aligned}                                                    \tag{1}
$$
The last two contributions to the [stress contraction](../memory/NONLINEAR.md) are $3u^2w-w^2$ before substituting $u$. In particular it is insufficient to use just $e,p$ at nonzero gradient.

Let $\epsilon>0$ denote a short proper duration in model units. Choose a scalar coefficient $h>0$ to be determined and set $H=-h\epsilon^2$. With a fixed $\mu\in[9.391,9.401]$, impose
$$
 \ell(R)-r-2H^2=b\epsilon,\qquad
 \frac{r+H^2-e(2+e)}{r^2}=\mu.                                      \tag{2}
$$
We set $b$ below. The first equation fixes $(\mathcal D\Theta)_p$ initially for $\Theta=\nabla_a U^a/3$. The second matches the homogeneous mass diagnostic at the pole. Indeed the time component of the [Gauss constraint](LOCAL.md) gives $W_{UU}=3\mu r^2+3w^2$ on this slice. The correction follows from $|\Pi|^2=2w^2/3$. Matching this one number at the pole and the total marker count leaves other data open, including the Weyl momentum flux.

At $\epsilon=0$ put $r=\ell(R)$. For $0.0005\le R\le0.00053$ we have $0.051<r<0.052$. The mass on the left of (2) decreases strictly from above 9.401 to below 9.391. Its derivative is
$$
 -2(1+e)/r^2+\ell_R[2e(2+e)-r]/r^3<0 .
$$
Consequently (2) fixes $R,r$ analytically near this solution for bounded $b,h$ in neighborhoods of the values used below. Subscript $0$ on parameters henceforth means the limiting data at $\epsilon=0$. For the [central mass](../../checkpoint_2026_12_12/autonomous/AUTONOMOUS.json) $\mu=9.39599058433817$, the limiting radius is about 4.42601 and $R$ about 0.000512079. This radius already differs from the range of homogeneous minima in the earlier launch calculation.

## Tuning the mean and the pole

First set $\epsilon=0$. There is a simple root $s_0$ in $(1,1.5)$ of $\langle D_0\rangle=0$. In fact $\langle z\rangle=3/4$, $\langle z^2\rangle=5/8$ on the three-sphere. Hence
$$
 \langle D_0\rangle
 =6(1+e)V_\phi(\phi_p)A(3/4-5s/8)+\text{error},
 \qquad |\text{error}|<8\,10^{-11}.
$$
Here $|z-sz^2|\le1/2$, $0\le w<2.4\,10^{-11}$, and the potential remainder after the linear term is $0.00125 A^2(z-sz^2)^2$. The mean is negative at $1$ and positive at $1.5$. Its derivative has leading term $-6(1+e)A\langle V_\phi z^2\rangle>0$, with the remaining terms bounded by $1.6\,10^{-10}$ using $|\partial_s w|<4.8\,10^{-11}$. These inequalities use $-0.008<V_\phi<-0.0079$ over the profile. Also
$$
 \partial_zD_0(0)=6(1+e)V_\phi(\phi_p)A
                 +4rA^2[2(1+e)+3u_p^2]= -C,\qquad 0<C<5\,10^{-7}.     \tag{3}
$$

At these limiting data define $J=\mathcal D^2\Theta$ on the initial slice and $M=8B(4.7^2 r)^2$. The [second derivative formula](LOCAL.md) gives
$$
 J=\partial_t\mathcal L-\frac{M}{4R}D_i(uD^i\phi).
$$
The oscillator equation yields $\partial_tF=-Mu$ even though $F=0$. At the pole $\Delta\phi=6r A$, $\dot e=u_p\Delta\phi$ and $\dot p=u_p(\Delta\phi-2V_\phi)$. Therefore
$$
\begin{aligned}
 K_{\rm off}&=u_p[(2+5e+3p_p)6r A-6(1+e)V_\phi(\phi_p)],\\
 \boxed{K=-J_p=K_{\rm off}+M u_p\,6rA/(4R).}
\end{aligned}                                                    \tag{4}
$$
In particular $0<K_{\rm off}<0.000049$ and $K>0.0014$. $K$ is independent of $s$ at the pole.

On the whole initial sphere $\bar J=\langle J\rangle=\langle\partial_t\mathcal L\rangle$ because the divergence integrates to zero. We use $|\bar J|<0.000052$. To check this, at $\epsilon=0$ use $\dot R=0$, $\dot u=\Delta\phi-V_\phi$ and $\dot w=2D_i\phi D^iu$ on the initial slice. Then
$$
\begin{aligned}
 \dot e &=u\Delta\phi+\dot w/2,\quad
 \dot p=u(\Delta\phi-2V_\phi)-\dot w/6,\\
 \partial_t\mathcal L
 &=(1-2e-3p)\dot e-3(1+e)\dot p+6uw\dot u+(3u^2-2w)\dot w .
\end{aligned}
$$
Indeed $0.00095<u<0.00105$, $|\partial_\chi u|<0.00017$ by differentiating its square, and $|\dot w|<4.1\,10^{-10}$. From $\Delta z=r(6-8z)$ and $|Dz|^2=4rz(1-z)$ we have $|\Delta\phi|\le15rA<0.000009$. Substitution gives the bound on the mean.

## Exact simultaneous extrema

Set $b=3K/4$ using the limiting data. Synchronize proper time $\tau=0$ initially and use $x=\tau/\epsilon$. Analytic dependence in [the local construction](LOCAL.md) gives a common small time interval at fixed spectrum. At the pole the expansion has the rescaled form
$$
 \frac{\Theta(\epsilon x,0)}{\epsilon^2}
 =-h+bx-K x^2/2+O(\epsilon).                                         \tag{5}
$$
The second argument labels a material trajectory by its initial $z$. The pole is fixed by symmetry. The numerator and its first $\epsilon$ derivative vanish at zero by the exact initial expansion and (2). The quotient therefore extends analytically. The same holds for $V_{\rm rest}'(\epsilon)/(3V_0\epsilon)$, whose limit is $\langle D_0\rangle$ by the [two volume formulas](LOCAL.md). Here $V_{\rm rest}$ is the sum of rest volumes, primes use $\tau$, and $V_0$ is the initial volume.

Impose **two exact equations** on the solution,
$$
 \Theta(\epsilon,0)/\epsilon^2=0,\qquad V_{\rm rest}'(\epsilon)/(3V_0\epsilon)=0.
$$
At zero they hold for $h_0=K/4$ and $s=s_0$. The Jacobian in $(h,s)$ is diagonal there with entries $-1$ and $\partial_s\langle D_0\rangle>0$. The implicit function theorem thus gives analytic initial parameters $h(\epsilon),s(\epsilon)$ satisfying both equations for all sufficiently small $\epsilon>0$. This chooses only the starting data. In particular no force function is imposed during evolution. All clocks used below are material clocks.

The limiting polar polynomial is $K(2x-1)(1-x)/4$. It has simple zeros at $1/2$ and $1$. Thus there is a local material minimum at $\tau=\epsilon/2+O(\epsilon^2)$ followed by a local maximum at $\tau=\epsilon$, with $\mathcal D\Theta=-K\epsilon/4+O(\epsilon^2)$ at the maximum. The remainder is differentiable in rescaled time on bounded intervals by analyticity.

The minimum of $V_{\rm rest}$ follows from another expansion. Put $\mathcal B=V_{\rm rest}'/(3V_0)$. At the limiting initial slice $\mathcal B''=\bar J$ since $\Theta=0$ everywhere. At positive $\epsilon$ we have $\mathcal B(0)=-h\epsilon^2$ and $\mathcal B(\epsilon)=0$. Taylor expansion and elimination of $\mathcal B'(0)$ give
$$
 \mathcal B(\epsilon x)/\epsilon^2=(x-1)(K/4+\bar J x/2)+O(\epsilon).
$$
Its derivative in $x$ is strictly positive on $[0,2]$ for small $\epsilon$ by the bounds on $K,\bar J$. The synchronized slice volume $V_{\rm slice}$ has the same leading behavior. More precisely in comoving proper time the metric shift covector $\beta_i$ starts at zero with $\partial_\tau\beta_i=\mathfrak a_i$, initially zero. Write $A_i=\partial_\tau\mathfrak a_i|_{\tau=\epsilon=0}=-3MuD_i\phi/(4R)$ using the limiting initial data. The ratio of rest to slice volume elements is $\sqrt{1+|\beta|^2}$, giving
$$
 \frac{V_{\rm rest}'-V_{\rm slice}'}{3V_0}
 =\frac{\tau^3}{6}\langle|A_i|^2\rangle+O(\epsilon^4),\qquad \tau=O(\epsilon).
$$
Thus the slice minimum occurs slightly later at
$$
 \tau_{\rm slice}=\epsilon+
 \frac{\langle|A_i|^2\rangle}{6(K/4+\bar J/2)}\epsilon^2+O(\epsilon^3).
$$
The coefficient is positive because the initial field is nonconstant.

## A contracting cap and the control

For the polar cap $0\le z\le\epsilon$ take $z=\epsilon y$ with $0\le y\le1$. Equations (1)–(5) and rotational symmetry give uniformly
$$
 \Theta(\epsilon x,\epsilon y)/\epsilon^2
 =K(2x-1)(1-x)/4-Cyx+O(\epsilon).
$$
Indeed the initial first derivative shifts by $-C\epsilon y+O(\epsilon^2)$, and the initial second derivative changes by $O(\epsilon)$ since analytic radial scalars at the pole are analytic in $z$. This cap starts contracting, is expanding at $x=3/4$, and contracts throughout $5/4\le x\le3/2$ while **both total volumes grow**. Each element has a minimum followed by a maximum, since the rescaled expansion is strictly concave on this interval of evolution from $0$ to $3/2$.

For comparison set $\lambda_j=0$ in every mode and reset its equilibrium position accordingly. Leave the initial gravitational, scalar and fluid data and the choice of $\widehat h$ unchanged. The initial stress and both expansion and its first derivative agree. The limiting cap polynomial becomes
$$
 -K/4+3Kx/4-K_{\rm off}x^2/2-Cyx .
$$
It is positive throughout $5/4\le x\le3/2$ by the same bounds. The comparison therefore resolves a sign change due to coupling in this particular preparation. It does not single out a detailed spectrum or exclude a reduced response law with the same initial force derivative.

[The checker](check_field.py) tests the contractions, rational estimates and rescaled polynomials. For $\mu=9.39599058433817$ and one unshifted group with 16,384 modes at $T=6$, it evaluates $s_0\simeq1.19999106$, $K\simeq0.001563885$, $K_{\rm off}\simeq0.000048415$, $\bar J\simeq-0.000048405$ and $(\tau_{\rm slice}-\epsilon)/\epsilon^2\to0.00132804$ numerically. These values describe the limiting coefficients. The proof gives neither an explicit upper endpoint of the allowed durations nor a bound uniform in spectrum size. The cap shrinks with $\epsilon$ and the excursions become small. A finite-duration trajectory from the original donor remains a separate question.
