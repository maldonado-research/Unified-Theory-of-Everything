# A material action for the oscillator reservoir

The reservoir can carry radiation pressure even though its degrees of freedom are oscillators attached to material elements. The key assumption is that the internal energy **per element** scales with the cube root of the local number density. It fixes both the pressure and the time scale of the response. In particular the rapid-response limit gives a drag coefficient proportional to the number density.

## A reversible model

Use the [guarded volume law](../../checkpoint_2026_12_12/autonomous/MODEL.md), initially without its writing and leakage terms. The metric on the four-dimensional wall has signature $(-+++)$ and determinant $g_m$. Let $J^\mu$ be an independent timelike vector **density** and define
$$
n=\frac{\sqrt{-g_{\mu\nu}J^\mu J^\nu}}{\sqrt{-g_m}},\quad
U^\mu=\frac{J^\mu}{n\sqrt{-g_m}},\quad
\mathcal D=U^\mu\nabla_\mu,\quad
\theta=\nabla_\mu U^\mu .
$$
Normalize $n=1$ at $a=4.7$. Write $c=n^{-1/3}$ and $M=c^{-2}$. With the conserved current below, $c=a/4.7$ in the homogeneous geometry.

Use the [earlier material labels](../../checkpoint_2026_12_12/autonomous/THERMO.md) $\alpha=(A,d,r)$, with $d=D/M^2$, $r=\rho/M^2$. The primitive $I(\phi,d)$ has $I_\phi=b/M$, where $b$ is the guarded transfer rate. Set $X=A-I$, $x=MX$. Define a different primitive $G(0)=0$, $G_\phi=g(\phi)=\sqrt{\gamma(\phi)}$, using the same staged function $\gamma$ as before. Take a finite set of internal canonical pairs $(q_i,p_i)$ with $\Omega_i>0$, fixed coefficients $\lambda_i$, and
$$
Y_i=\lambda_iG-\Omega_iq_i,\quad E_b=\tfrac12\sum_i(p_i^2+Y_i^2),\quad
Z=\sum_i\lambda_iY_i,\quad R=n^{4/3}(X^2/2+d+r+E_b).
$$
Here $R$ includes the interaction energy. In particular the square includes the $G^2$ term. Dropping it would add a static force at displaced equilibrium.

A local first-order action extends the [conserved-current construction](../../checkpoint_2026_12_12/autonomous/SOURCES.md) of [Brown, Eqs. (2.5)–(2.8)](https://arxiv.org/pdf/gr-qc/9304026v1).
$$
S=\int d^4x\left\{
\sqrt{-g_m}\left[-\tfrac12\nabla_\mu\phi\nabla^\mu\phi-V(\phi)-R\right]
+J^\mu\left(\partial_\mu\ell+\sum_j\beta_j\partial_\mu\alpha_j+
\sum_i p_i\partial_\mu q_i\right)\right\}.
$$
Additional passive label pairs may be included to describe vorticity. The action describes the reversible matter sector on a prescribed wall metric. The gravitational junction law remains a separate assumption.

Varying $\ell$ gives $\nabla_\mu(nU^\mu)=0$. Varying $\beta_j,\alpha_j$ gives $\mathcal D\alpha_j=0$, $n\mathcal D\beta_j=-R_{\alpha_j}$. Thus every advected label also gives a conserved current $nU^\mu\alpha_j$. Varying $J^\mu$ equates the one-form in parentheses to $-R_n U_\mu$. The oscillator equations follow from $n\mathcal D q_i=R_{p_i}$, $n\mathcal D p_i=-R_{q_i}$. In proper time and local conformal time $d\eta=dt/c$ along a material worldline they give
$$
\mathcal D q_i=p_i/c,\qquad \mathcal D p_i=\Omega_iY_i/c,\qquad
Y_i'=\lambda_i g\phi'-\Omega_i p_i,\qquad p_i'=\Omega_i Y_i .
$$
Primes here mean $d/d\eta$. No global choice of conformal time is needed for the local action.

## Stress and source terms

At fixed $J^\mu$, $\delta n=\tfrac n2(g_{\mu\nu}+U_\mu U_\nu)\delta g^{\mu\nu}$. The term linear in $J^\mu$ is metric independent. Variation gives the canonical scalar stress and
$$
T^\mu{}_{\nu,\mathrm{mat}}=(R+P)U^\mu U_\nu+P\delta^\mu{}_\nu,\qquad
P=nR_n-R=R/3.
$$
The scalar equation is $\Box\phi-V'=-\mathcal F$ with
$$
\mathcal F=-R_\phi=bx-c^{-4}gZ .
$$
The derivative holds all labels and canonical pairs fixed. The scalar and material stress divergences are respectively $-\mathcal F\nabla_\nu\phi$ and $+\mathcal F\nabla_\nu\phi$ on reversible solutions. Therefore their sum vanishes. For a homogeneous wall, $u=\dot\phi$ and $\dot u+3Hu+V'=\mathcal F$.

Now restore the external loading and the storage leakage $\lambda_s=0.01$ as **additional** material equations, with $f,j$ as in the earlier launch. Put $C=2fj-f^2 x-\lambda_s x$. Instead of conserving the three labels separately, take
$$
\mathcal D A=C/M+I_d\mathcal D d,\qquad
\mathcal D d=\lambda_s X^2,\qquad
\mathcal D r=(j-fx)^2/M^2 .
$$
The $I_d$ term accounts for changes in the density trigger. The same number current remains conserved. Impose the [rest-frame loading momentum law](../../checkpoint_2026_12_12/autonomous/SPATIAL.md) with this $\mathcal F$, giving total divergence $j^2U_\nu$. Direct differentiation verifies the energy projection
$$
\mathcal D R+\tfrac43\theta R=j^2-u\mathcal F,\qquad
\mathcal D E_b=gZu .
$$
In particular, $\rho_b=E_b/c^4$ satisfies $\dot\rho_b+4H\rho_b=gZu/c^4$ in homogeneous flow. The scalar work appears only once. The earlier $\gamma u^2$ heating term is removed. These oscillators can return work. Their energy is not automatically thermal entropy.

## From normal modes to a causal response

For unexcited modes, $Y_i=p_i=0$ initially. Then
$$
Z(\eta)=\int_{\eta_0}^\eta K(\eta-s)g(\phi(s))\phi'(s)\,ds,
\qquad K(t)=\sum_i\lambda_i^2\cos(\Omega_i t).
$$
Initial free motion would supply a homogeneous forcing term. A finite collection generally has recurrences. An atom at zero frequency gives a constant kernel component and a static restoring term after an excursion. We exclude such an atom.

Use the positive continuum measure $d\nu=2\Lambda^2\,d\Omega/[\pi(\Omega^2+\Lambda^2)]$ on $\Omega>0$ in place of the weighted sum. Its mass is $\Lambda$. For bounded integrable driving on a finite interval, the unitary rotations of $(Y,p)$ give a finite energy norm bounded by $\sqrt{\Lambda}\int|g\phi'|\,d\eta$. One can take the continuum limit in the kernel and work identities without differentiating a high-frequency mode sum term by term. For $s>0$ the one-sided Laplace transform is
$$
\int_0^\infty\frac{s}{s^2+\Omega^2}d\nu=\frac{\Lambda}{s+\Lambda}.
$$
This uses partial fractions and $\int_0^\infty d\Omega/(a^2+\Omega^2)=\pi/(2a)$, with $s=\Lambda$ by continuity. Consequently $K(t)=\Lambda e^{-\Lambda t}$ for $t\ge0$, and in wall time
$$
\dot Z=\Lambda(g u-Z/c),\qquad
E_b(t)=\frac{Z(t)^2}{2\Lambda}+\int_{t_0}^t Z^2/c\,dt .
$$
This representation is passive for the stated initial preparation. No microscopic source of this spectral measure or of the function $G$ has been assumed beyond the effective action. The continuum is in the internal frequencies of each element. It need not coincide with the spatial harmonics of a closed three-sphere.

## Why the original friction law changes

Within this current action, requiring $P=R/3$ at every state forces $R=n^{4/3}F$ by the equation $nR_n=4R/3$. The oscillator clock then scales as $n^{1/3}$ for fixed canonical labels. At fixed density and constant $g$, the Laplace multiplier from $u$ to the opposing force $g Z/c^4$ is
$$
\frac{g^2}{c^3}\frac{1}{1+s c/\Lambda}.
$$
The low-frequency coefficient is $n\gamma$. At radius 4.6 it exceeds the earlier fixed coefficient by more than 6.6%. An exactly density-independent positive low-frequency drag at all volumes is incompatible with the specified fixed oscillator spectrum and coupling under these assumptions. Inserting an explicit density dependence in $G$ would require recomputing the pressure.

More generally write $h=cgu$. On an interval starting with $Z=h=0$, the causal solution obeys $|Z-h|\le\sup|dh/d\eta|/\Lambda$ for Lipschitz $h$. This is a bound along a given history. Comparing two coupled trajectories would also require control of their different histories. Even for rapid response, the volume factor remains.

## Signal speeds and an equilibrium test

On a prescribed metric with one material velocity, the internal variables $A,d,r,q_i,p_i$ have only material derivatives. Scalar derivatives enter as state variables in a first-order wave formulation. At a rest point with $K_m=4R/3>0$, the material principal part comprises transported internal variables and
$$
\partial_t\delta R+K_m\operatorname{div}v=0,\qquad
K_m\partial_t v+\nabla\delta R/3=0 .
$$
Using $R$ in place of $n$ is regular because $R_n=K_m/n>0$. The quadratic form $(\delta R)^2/K_m+3K_m|v|^2$ plus squares of the transported variations symmetrizes the frozen system. For finitely many modes the speeds are $0,\pm1/\sqrt3$ and the scalar speeds $\pm1$. The reduced exponential law has the same principal part with $Z,E_b$ as transported internal variables. This argument does not prove well-posedness for arbitrary infinite-dimensional initial data, regularity at first light where $R=0$, or stability of the gravitating shell.

For a separate flat-space test take $n=1$, $j=x=u=Z=0$, $V'=0$ on a twice differentiable branch and positive background radiation. Write $W=|k|^2+V''$ for a spatial Fourier mode. With coefficients evaluated at the stationary state, the perturbations $(\psi,v_s,\xi,z)=(\delta\phi,\delta u,\delta x,\delta Z)$ satisfy
$$
\dot\psi=v_s,\quad \dot v_s=-W\psi+b\xi-gz,\quad
\dot\xi=-b v_s-\lambda_s\xi,\quad \dot z=\Lambda(g v_s-z).
$$
Their quadratic energy $(W|\psi|^2+|v_s|^2+|\xi|^2+|z|^2/\Lambda)/2$ has derivative $-\lambda_s|\xi|^2-|z|^2$. For $W>0$, $g>0$ and positive rates the four modes decay. An imaginary-axis eigenmode would need $\xi=z=0$, then $v_s=\psi=0$. For $W<0$ the monic characteristic polynomial has constant term $\lambda_s\Lambda W<0$ and hence a positive real root. This test is conditional on a smooth equilibrium and cannot be used at a join with discontinuous $V''$.

[Symbolic checks](check_action.py) cover the rest-frame metric variation, current energy, pressure and force, source work, exponential transform, sound block and equilibrium polynomial.
