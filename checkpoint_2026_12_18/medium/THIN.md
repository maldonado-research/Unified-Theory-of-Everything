# What survives when the supporting layer becomes thin?

**Shear response can cancel the concentrated part of the radial wave potential.** Even then, the potential on one side differs from that on the other. A local scattering calculation distinguishes the two effects. It also shows why a power measurement alone can miss the sign of the combined jump.

This calculation treats a linear tensor harmonic meeting one static shell. It does not model the earlier scalar expansion contrast, repeated reflections from the center or delays at a moving receiver.

## One clock across the layer

Use the [static geometry](../budget/STATIC.md) with $\kappa_5^2=1$, AdS length one, enclosed mass $m$, $F=1+r^2-m/r^2$, lapse $N$ and optical distance $dX=dr/(N\sqrt F)$. The metric on the two radial coordinates is $N^2(-dT^2+dX^2)$. Time $T$ is normalized to the outer vacuum clock. With $L=\ell(\ell+2)$ and the [tensor conventions](../../checkpoint_2026_12_14/tensor/JUNCTION.md), take
$$
 \delta g_{ij}=2r^2 h\,Q_{ij},\qquad
 \delta T^i{}_j\big|_{\rm TT}=-2\chi\rho h\,Q^i{}_j .
$$
The modulus is $\chi\rho$ with real constant $\chi\ge0$. This is a prescribed, instantaneous, nondissipative response. A background angular pressure alone does not determine $\chi$. The equations in the two field normalizations are
$$
 h_{TT}-r^{-3}(r^3h_X)_X+N^2(L/r^2+2\chi\rho)h=0,
 \qquad
 \Psi=r^{3/2}h,\qquad \Psi_{TT}-\Psi_{XX}+V\Psi=0 .
$$
From $m'=2r^3\rho/3$, $(\log N)'=(r+m/r^3+rp_r/3)/F$ and $r_X=N\sqrt F$,
$$
 \begin{aligned}
 V&=N^2(L/r^2+2\chi\rho)+\frac{3r_{XX}}{2r}
       +\frac{3r_X^2}{4r^2}\\
  &=N^2\left[\frac{15}4+\frac{L+3/4}{r^2}
       +\frac{9m}{4r^4}+\left(2\chi-\frac12\right)\rho+\frac{p_r}2\right].
 \end{aligned}
$$
Here primes denote radial derivatives. The negative density term comes from the geometry of the rescaling. In the remainder take $p_r=0$ unless specified.

## Two routes to the same matching conditions

Place a shell at $R$, with vacuum mass $0$ inside and $M>0$ outside. Define
$$
 A=\sqrt{1+R^2},\quad D=\sqrt{1+R^2-M/R^2}>0,\quad
 \Sigma=3(A-D)/R .
$$
The lapse is $\sqrt F$ outside and $(D/A)\sqrt F$ inside. In particular $N(R)=D$ on both sides. Use $[u]=u_+-u_-$ and a normal pointing toward increasing radius. The surface density $\Sigma$ is the [proper density integral](../budget/RELATED.md). At finite mass it differs from $3M/(2R^3)$ divided by either endpoint value of $\sqrt F$.

**Junction calculation.** Continuity of the induced metric gives $[h]=0$. A scalar displacement of the shell has no tensor projection. In the mixed angular extrinsic curvature the inverse metric variation cancels the term proportional to the background curvature times $h$. Hence $\delta K^i{}_j|_{\rm TT}=(\partial_n h)Q^i{}_j$. The Israel jump is the negative of the mixed surface stress variation, whose tensor part has zero trace. For surface modulus $\chi\Sigma$, this gives $[\partial_n h]=2\chi\Sigma h$. Since $\partial_n=D^{-1}\partial_X$ there and $[r_X]=D(D-A)$,
$$
 \boxed{[h_X]=2\chi D\Sigma h,\qquad [\Psi]=0,\qquad
 [\Psi_X]=\lambda\Psi,\qquad \lambda=D\Sigma(2\chi-1/2).}
$$

**Smooth-layer calculation.** Let $m$ increase from zero to $M$ in $R-w/2\le r\le R+w/2$ with $w\downarrow0$. For fixed $D>0$, the lapse equation gives $N=D+O(w)$ uniformly throughout. With $d(m)=\sqrt{1+R^2-m/R^2}$,
$$
 \int N^2\rho\,dX=\frac32\int_0^M\frac{N}{r^3\sqrt F}\,dm
 \ \longrightarrow\ D\int_0^M\frac{3}{2R^3 d(m)}\,dm=D\Sigma .
$$
At fixed frequency and bounded incident Cauchy data the system for $(\Psi,\Psi_X)$ has uniformly bounded integrated matrix norm, since the potential has bounded absolute integral. Gronwall then bounds both components and $\Psi$ varies by $O(w)$. Integrating the wave equation gives the boxed jump. A uniformly bounded $p_r$ leaves this limit unchanged if the same modulus law is imposed. This argument controls transfer at fixed frequency. It requires no product of discontinuous fields and distributions.

**Energy.** For real fields, add $\chi D\Sigma R^3 h(R)^2$ to the sum of the two vacuum energies
$$
 \frac12\int r^3(h_T^2+h_X^2+N^2L h^2/r^2)\,dX.
$$
The interface contribution to the time derivative is then zero by $[h_X]$. In particular a negative $\lambda$ need not imply negative elastic energy. The canonical vacuum potential is still different on the two sides at $\chi=1/4$,
$$
 \Delta V=V_+-V_-=\frac{9D^2 M}{4R^4}>0 .
$$

## What a local scattering measurement can distinguish

Specify the experiment precisely. At each face expand $(\Psi,\Psi_X)$ into local traveling states $(1,\pm i k_\pm)$, using the outward or inward sign and the corresponding face's vacuum $k_\pm=\sqrt{\omega^2-V_\pm}>0$. Use time dependence $e^{-i\omega T}$. This is equivalent to adjoining constant-potential leads at the faces. It isolates the interface. The full curved vacuum on each side can itself scatter a wave, and regularity at the center would forbid an isolated one-way stationary input there.

With outward input one from the inner side and no input from the outer side, let $\mathcal R$ and $\mathcal T$ be reflected and transmitted amplitudes. At zero thickness the boxed equations give
$$
 \mathcal R=\frac{\lambda+i(k_--k_+)}{i(k_-+k_+)-\lambda},
 \qquad
 \mathcal T=1+\mathcal R=\frac{2k_-}{k_-+k_++i\lambda}.
$$
The Wronskian gives $|\mathcal R|^2+(k_+/k_-)|\mathcal T|^2=1$. In particular,
$$
 |\mathcal R|^2=\frac{\lambda^2+(k_--k_+)^2}{\lambda^2+(k_-+k_+)^2}.
$$
Both powers are unchanged by $\chi\mapsto 1/2-\chi$ when both responses are allowed. Phase distinguishes the pair. For known geometry, $\lambda=-(k_-+k_+)\tan(\arg\mathcal T)$ in this convention. At fixed $M,R,\ell$, high-frequency reflected power is asymptotic to $\lambda^2/(4\omega^2)$ for $\chi\ne 1/4$, and to $(\Delta V)^2/(16\omega^4)$ at $\chi=1/4$. There is no complete transparency for $M>0$ in this local comparison.

For $R=4.686$, $\ell=20$ and $\omega=100$ in collar time, the [check](check_thin.py) gives the following. The small mass is 1% of the reference exterior mass. The large mass is a static stress test and can be [radially unstable](../budget/STATIC.md) under a circular stream dynamics.

| $M$ | Reflected fraction at $\chi=0$ or $1/2$ | At $\chi=1/4$ | Transmission phase at $\chi=0$ |
|---:|---:|---:|---:|
| 0.09395990584 | $1.2474\times10^{-11}$ | $7.0841\times10^{-14}$ | $3.5217\times10^{-6}$ rad |
| 9 | $1.1330\times10^{-7}$ | $6.2597\times10^{-10}$ | $3.3567\times10^{-4}$ rad |

## Resolving the layer changes the radial weighting

A pulse can resolve even a narrow layer if its period is short enough. Put $s=(r-R)/w+1/2$, $m=M P(s)$ for a fixed nondecreasing piecewise smooth continuous profile with $P(0)=0$, $P(1)=1$. Here require $p_r=0$. Measure optical distance from the inner face so
$$
 X(s)=w\tau(s)+O(w^2),\quad
 \tau(s)=\int_0^s\frac{du}{D\,d(MP(u))}.
$$
Let $z=\omega w>0$ remain fixed as $\omega\to\infty$. Define two probability measures
$$
 d\mu_\Sigma=\frac{3\,dm}{2R^3 d(m)\Sigma},
 \qquad d\mu_M=\frac{dm}{M}.
$$
Then the **amplitude**, in the same local scattering convention, obeys
$$
 \begin{aligned}
 \mathcal R&=\frac{\lambda}{2i\omega}\int_0^1 e^{2iz\tau(s)}\,d\mu_\Sigma
                     +O(\omega^{-2}), && \chi\ne 1/4,\\
 \mathcal R&=\frac{\Delta V}{4\omega^2}\int_0^1 e^{2iz\tau(s)}\,d\mu_M
                     +O(\omega^{-3}), && \chi=1/4.
 \end{aligned}
$$
The first term weighs **proper surface energy**. Once it cancels, the leading term instead weighs **increments of the mass parameter**. These weights agree in the limit of weak gravity. A bounded radial pressure with nontrivial shape can change the second line because its contribution has the same order in this limit.

### Derivation

Use exact variation of constants,
$$
 \Psi=\alpha e^{i\omega X}+\beta e^{-i\omega X},\quad
 \Psi_X=i\omega(\alpha e^{i\omega X}-\beta e^{-i\omega X}),\quad
 \alpha_X=\frac{V}{2i\omega}(\alpha+\beta e^{-2i\omega X}),
 \quad \beta_X=-e^{2i\omega X}\alpha_X .
$$
The mixing between the carrier basis and either vacuum face basis is $O(\omega^{-2})$. The integrated evolution matrix is $O(\omega^{-1})$ in absolute norm, or $O(\omega^{-2})$ when $\lambda=0$ and $V$ stays bounded. Thus $\alpha=1+O(\omega^{-1})$, $\beta=O(\omega^{-1})$ throughout for the prescribed scattering data, with both errors one order smaller at cancellation. This follows also by shooting a unit transmitted wave inward and dividing by its incident amplitude, which has modulus approaching one.

In the first case the integral of $V e^{2i\omega X}/(2i\omega)$ gives the leading reflection. The bounded potential terms have integral $O(w)$, and the concentrated term has measure $\lambda\,d\mu_\Sigma+O(w)$ in total variation. Substitution gives the first formula.

At cancellation let $l$ be the optical length and let $v_0,v_l$ be the two vacuum face potentials. Then $\beta(0)=\mathcal R+v_0/(4\omega^2)+O(\omega^{-4})$ and $\beta(l)=v_l e^{2i\omega l}/(4\omega^2)+O(\omega^{-4})$. The integral of $V e^{2i\omega X}/(2i\omega)$ must now retain both endpoints. Integration by parts cancels these face terms, leaving
$$
 \mathcal R=\frac{1}{4\omega^2}\int_0^l e^{2i\omega X}\,dV+O(\omega^{-4}).
$$
The potential is continuous even at a bounded density jump at this value of $\chi$. Its differential is $\Delta V\,dP+O(w)$ in total variation because the lapse and radius vary by $O(w)$ with bounded radial derivatives. Finally $e^{2i\omega X}=e^{2iz\tau}+O(w)$. This gives the second formula. The remainders here are for fixed $z$ and fixed harmonic degree.

### Example and controls

For the idealized linear mass ramp $P=s$, let $y=\tau(s)/\tau(1)$. Then $\tau(1)=2/[D(A+D)]$, $d=A-(A-D)y$, $d\mu_\Sigma=dy$ and $d\mu_M=2d\,dy/(A+D)$. At $z\tau(1)=\pi n$ for positive integer $n$, the first integral vanishes but the second equals $i(A-D)/[\pi n(A+D)]$. A zero of the first integral only removes the leading term. The next term at generic $\chi$ may still be present.

[Reproduce the tests](check_thin.py) with the pinned Python environment. For the quintic $P=10s^3-15s^4+6s^5$, integration of $(h,r^3h_X)$ and of the rescaled carrier equations agrees to within $2\times10^{-12}$ in both amplitudes at $\omega=100$ for the three moduli, both masses and widths $10^{-3}$ through $10^{-6}$ in steps of ten. The absolute reflection discrepancy from the zero-width limit is below $2.3\times10^{-9}$ at the smallest width. For the simultaneous limit at $M=9$, the two normalized amplitudes at $\omega=10^7$ agree with the predicted integrals within $7.1\times10^{-5}$ for the quintic at $z=40$, and within $9\times10^{-6}$ for the linear ramp at $n=1$. These are numerical diagnostics for the specified interface problem.
