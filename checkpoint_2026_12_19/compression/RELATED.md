# How does compression affect a growing bend?

**For the static, infinitely thin perfect fluid below, gravity on both sides allows a growing scalar ripple at every sufficiently high angular degree.** The local pressure ratio fixes the leading growth. The pressure slope first affects the growth rate two orders later, even though it changes the leading density response. This separates the roles of compression and bending.

We use two HDblast calculations. The [static shell study][vac] supplied exact vacuum equations and a numerical trend. Its [local calculation][local] suggested the first gravitational correction. We derive that correction and the next term from the boundary conditions at both ends. Independently, the [tidal analysis of a radiating surface][tide] identifies the physical variables behind the [earlier dilute fluid equations](../../checkpoint_2026_12_18/medium/SCALAR.md). The result here concerns the **nonradiating equilibrium**. The launch, discharge, adjustable marker states and expanding receiver in HDblast require separate treatment.

## Result

Use five-dimensional Einstein gravity with unit anti-de Sitter radius. At a fixed radius $e>0$ join an empty AdS core to a Schwarzschild–AdS exterior of mass parameter $\mu>0$ with $f_+(e)>0$. The two functions are $f_\pm(r)=1+r^2-\mu_\pm/r^2$ with $\mu_-=0$ and $\mu_+=\mu$. Orient the normal toward increasing radius. The extrinsic curvature eigenvalues are
$$
 c_\pm=\frac{\sqrt{f_\pm(e)}}{e},\qquad
 a_\pm=\frac{e+\mu_\pm/e^3}{\sqrt{f_\pm(e)}} .
$$
Let $[u]=u_+-u_-$ and $\bar u=(u_++u_-)/2$. We use $c=\bar c$, $\alpha=c_--c_+>0$. Surface density $\Sigma$, pressure $p$ and linear sound speed squared $\sigma$ obey
$$
 \alpha=\frac{\kappa_5^2\Sigma}3,\qquad
 w=\frac p\Sigma=\frac{a_-+\alpha}{3c_+}>0,\qquad
 \delta p=\sigma\,\delta\Sigma,\qquad 0\le\sigma\le1 .
$$
In particular $[a]=(2+3w)\alpha$ and $\bar a=3wc$. The shell has no shear modulus, bending energy or radiation. One may restrict to $w\le1$ for the dominant energy condition. This proof only needs positive $w$. The core is regular at zero and the conformal metric at infinity is fixed.

For a scalar harmonic of degree $\ell\ge2$ on the unit three-sphere write $L=\ell(\ell+2)$, $k=\sqrt{L}/e$. At each fixed equilibrium there is a growing mode with real positive exponent in shell proper time, proportional to $\exp(s\tau)$, for all sufficiently large $\ell$. With unit proper normal graph displacement in longitudinal gauge its asymptotic form is
$$
 \boxed{
 s=k\sqrt{w}-\frac{\alpha}{2}\sqrt{\frac{1+w}{w}}
       +\frac{S}{2k\sqrt{w}}+O(k^{-2}),\qquad
 \frac{\delta\Sigma}{\Sigma+p}=-\frac{6wc}{w+\sigma}+O(k^{-1}) .
 }
$$
Here and below perturbations denote harmonic coefficients. The coefficient
$$
 S=4\alpha c-\frac{\alpha^2(1+3w)}{4w}
       +12wc^2\frac{w(1+3w)-2\sigma}{w+\sigma}
$$
has derivative $-36w^2c^2(1+w)/(w+\sigma)^2$ with respect to $\sigma$. Hence of any two **fixed** slopes the larger gives slower growth on this branch at sufficiently large $k$. The errors are uniform over $0\le\sigma\le1$ for fixed geometry. No uniformity is claimed as $e$ approaches the exterior horizon or $\alpha$ goes to zero. We prove existence, without counting other roots.

The nonzero displacement gives nonzero trace-free spatial extrinsic curvature through the trace-free Hessian of the harmonic. This is a physical instability. Eigenvalues unbounded to the right obstruct any estimate for the full linear solution operator bounded on one fixed norm containing those modes. A theory with a finite thickness cutoff or additional derivative stresses need not share this conclusion.

## Two gravitational drives of a layer

To see what is coupled, let $K$ be the second fundamental form on the inner face, $U$ the material four-velocity, $P$ the spatial projector, and $n$ the outward unit normal. Use dots for proper time and write
$$
 D=k^2-3/e^2,\quad d=c_--a_-,\quad
 X=\delta(P^{ab}K_{ab})/D,\qquad Z=\delta\Sigma/(\Sigma+p).
$$
Define $E,M$ by the linear core Weyl components $C_{nUnU}=E Y$ and $C_{UnUi}=M D_iY$ with $D_i$ the intrinsic spatial derivative. All three background scalars $P^{ab}K_{ab},\Sigma,p$ are constant. The background core Weyl tensor vanishes. These facts give invariant perturbations.

The [Israel jump and normal balance][local] with zero normal flux give
$$
 K_{UU}+(p/\Sigma) P^{ab}K_{ab}=\alpha(1+3p/\Sigma).
$$
Indeed the contraction of the surface stress with its trace adjustment is $2\Sigma^2/3+2\Sigma p$. Vary the relation to get
$$
 \delta K_{UU}=-wDX+hZ,\qquad
 h=(1+w)\left[\alpha(1+3w)-3c_+(\sigma-w)\right].
$$
Use the geometric identities of [the tidal study][tide] with energy conservation $\theta=-\dot Z$ and acceleration potential $-\sigma Z$, where $\theta$ is the expansion perturbation. With $\delta K_{Ui}=b_K D_iY$, Raychaudhuri and the two Codazzi projections read
$$
 \dot\theta=k^2\sigma Z+E-3c_-\delta K_{UU}+a_-DX,\qquad
 D\dot X=-k^2 b_K-d\theta,\qquad
 \dot b_K=\delta K_{UU}-d\sigma Z+M .
$$
Eliminate $\theta,b_K$ to obtain
$$
 \begin{aligned}
 \ddot X+(1/f_-(e)-wD)X+hZ&=-(d E+k^2 M)/D,\\
 \ddot Z+(3c_-w+a_-)D X+(k^2\sigma-3c_-h)Z&=-E .
 \end{aligned} \tag{1}
$$
The drives must be compatible with a single vacuum core and with the exterior. Setting them freely to zero would discard gravitational matching.

**Dilute limit.** Write $r=e$, $f=1+r^2$, $m=L-3$ and take $\alpha\to0$. In [the earlier notation](../../checkpoint_2026_12_18/medium/SCALAR.md) the master field is $\Omega$, $\xi$ is an areal displacement, and the transformed radial displacement is $\zeta$. The metric contribution to the angular curvature on a fixed sphere is $V=\sqrt f(H'-C/r)$ with this prime denoting $d/dr$. Direct substitution of the vacuum reconstruction gives
$$
 V=\frac{\sqrt f}{6r^3}(\Omega'-\Omega/r),\qquad
 X=\frac{\xi}{\sqrt f}+\frac{3V}{D}=\frac{\zeta}{\sqrt f},
 \qquad E=6c_-V-2DH=-\frac{L\Omega}{3r^5},\qquad M=-2V .
$$
Here the identities for $E,M$ are the spatial Gauss and Codazzi formulas from [HDblast][tide]. In particular $k^2 M=(\sqrt f\,\partial_r+4c_-)E$. With $w=r^2/(3f)$ and $\tau=\sqrt f\,T$, (1) agrees exactly with equation (3) of the [dilute sheet calculation](../../checkpoint_2026_12_18/medium/SCALAR.md). The fractional density change $Z$ for an individual sheet is its compression. The bulk volume density of a continuum also depends on radial spacing. This identification explains why the previous radial variable removes derivatives of the incident field. It measures an extrinsic curvature. It does not supply the outgoing signal from a finite cloud.

## Proof of the growth expansion

### The vacuum solutions seen from the surface

The following derivation uses [the radial Einstein equations][vac] and the [two-variable change of basis][sign] on each side. The latter is algebraic for general $L$. The low-degree sign estimates in that source are unnecessary. Put $t=s^2/k^2$ and keep $t$ in a compact positive neighborhood of $w$. In either vacuum define
$$
 P_0=t f(e)/e^2,\quad R=P_0r^2/f,\quad F=1+R,\quad
 H_0=(r^2+\mu_\pm/r^2)/f,\quad
 \gamma=\frac{4\mu_\pm}{(1+3P_0)r^4+\mu_\pm}.
$$
Write $\phi,\psi$ for the lapse and angular metric amplitudes in longitudinal gauge, $V$ for the angular curvature variation at fixed radius and $\mathcal U$ for its time counterpart. In terms of
$$
 z=\frac{r\sqrt f V+f\gamma\psi}{L+3(2\mu_\pm/r^2-1)},\qquad W=\psi-3z,
$$
the equations with $\partial=\partial_{\log r}$ are
$$
 \partial z=\gamma z+F W,\qquad
 \partial W=(L/f-6\gamma)z-(2+\gamma)W .
$$
Take $\epsilon=+1$ inside and $-1$ outside. The variable $x=\epsilon\log(r/e)$ increases toward the shell on each side. The regular central solution has $W/z\to\ell$ and the exterior solution fixing the boundary has $W/z\to-2/(1+P_0)$ at infinity. These follow from the leading powers $\psi\sim r^\ell,r^{-2}$, respectively, in the radial system. In each case the Frobenius series with the larger exponent selects a continuous direction in $t$.

For large $L$ the coefficient $L/f-6\gamma$ is positive everywhere. Inside this is immediate. Outside, $f\gamma$ is bounded uniformly since $e>0$ and $\gamma=O(r^{-4})$. The system for $(z,\epsilon W)$ in $x$ has positive off-diagonal terms. Choose both initial signs positive near each endpoint. The positive quadrant is invariant up to the shell. Consequently $q=\epsilon W/z>0$ satisfies
$$
 q_x=k^2 e^2/f-6\gamma-\epsilon(2+2\gamma)q-Fq^2 .
$$
On fixed compact collars reaching the shell,
$$
 q(0)=\left.k b+\epsilon q_0\right|_{r=e}+O(k^{-1}),\qquad
 b=\frac e{\sqrt{fF}},\qquad q_0=\frac{H_0+R}{2F^2}-\frac{1+\gamma}F .
$$
To justify this expansion, insert $p=kb+\epsilon q_0$ in the equation, using $\partial b/b=-(H_0+R)/F$. The $k^2$ and $k$ terms cancel, leaving uniformly bounded residual. On the first half of a fixed collar $q$ becomes $O(k)$ independently of its positive incoming value. Indeed above a sufficiently large multiple of $k$ its derivative is at most $-q^2/2$ and the threshold points inward. On the second half, the equation for $q-p$ has damping $F(q+p)+\epsilon(2+2\gamma)$ bounded below by a positive multiple of $k$, since $p$ has that lower bound and $q>0$. Integrating the bounded residual gives the claimed error.

Set $\Delta_i=a_i-c_i$ and $\nu_i=\mu_i/e^4$ for $i=-,+$. At the shell $\psi=(3+\epsilon q)z\ne0$ for large $k$. Inverting the ratio, using $R(e)=t$, gives
$$
 \frac{V_i}{\psi_i}=\epsilon_i k\sqrt{1+t}+v_i+O(k^{-1}),\qquad
 v_i=-(2+3t)c_i-\frac{a_i+t c_i}{2(1+t)}.
$$
The other two exact boundary relations are
$$
 \begin{aligned}
 \phi_i+(2+3t)\psi_i
 &=3\frac{(a_i+3tc_i)V_i+4\nu_i\psi_i}{k^2+3c_i\Delta_i},\\
 \mathcal U_i&=3t(V_i-\Delta_i\psi_i)-2V_i-\Delta_i\phi_i .
 \end{aligned} \tag{2}
$$

### Matching the three scalar conditions

The angular trace-free jump fixes equal proper displacements on the two faces. Seek a solution with this common displacement normalized to one. The other [junction conditions][vac] read
$$
 [\psi]=\alpha,\qquad [\phi]=-(2+3w)\alpha,\qquad
 [\mathcal U+G V]+[a'+G c']=0,\qquad G=2+3\sigma .
$$
The last primes here mean outward proper radial derivatives on each face, $a_i'=1-3\nu_i-a_i^2$ and $c_i'=c_i\Delta_i$. The remaining junctions determine density and velocity, with conservation following from the two vacuum Codazzi equations.

First solve the spatial and pressure conditions. Write $\psi_\pm=\pm\alpha/2+y/k$. The pressure condition is linear since each radial field has a fixed ratio to its angular amplitude. Equation (2) gives
$$
 \mathcal U_i+G V_i=3(t+\sigma)V_i+2\Delta_i\psi_i+O(k^{-1})\psi_i .
$$
The coefficient of $y$ tends uniformly to $-6(t+\sigma)\sqrt{1+t}$, away from zero. The constant part is bounded, so the two conditions have a unique bounded $y$ continuous in $t$. In particular
$$
 [V]=\alpha B(t)+O(k^{-1}),\qquad
 B(t)=-\frac{[a'+G c']+2\alpha\bar\Delta}{3\alpha(t+\sigma)}
     =\frac{2c\,[w(1+3w)-2\sigma]}{t+\sigma}.
$$
This uses $[\nu]=2\alpha c$ and $[c']=4\alpha c$. The estimate also implies
$$
 y=\frac{\alpha(\bar v-B(t))}{2\sqrt{1+t}}+O(k^{-1}).
$$

Now use the lapse jump. Write $A_i=a_i+3tc_i$. The first line of (2) yields
$$
 \begin{aligned}
 t-w&=\frac1\alpha\left[\frac{A V+4\nu\psi}{k^2+3c_i\Delta_i}\right]\\
 &=\frac{b_1(t)}k+\frac{b_2(t)}{k^2}+O(k^{-3}),\\
 b_1(t)&=-\tfrac12\sqrt{1+t}\,[A],\\
 b_2(t)&=\bar A B(t)+\tfrac14[A][v]+4\bar\nu .
 \end{aligned}
$$
In the fraction each denominator uses its own face. To see the second line, $[AV]=\bar A[V]+[A]\bar V$, with $\bar V=-\alpha k\sqrt{1+t}/2+\alpha[v]/4+O(k^{-1})$. Also $[4\nu\psi]=4\alpha\bar\nu+O(k^{-1})$. Replacing the denominators by $k^2$ costs $O(k^{-3})$.

The exact difference of the left and right sides of the first line is continuous in $t$. At $t=w\pm C/k$ with any fixed $C>|b_1(w)|$ it has opposite signs for large enough $k$. Thus a positive root exists. Substituting $t=w+O(k^{-1})$ back twice gives
$$
 t=w+\frac{b_1(w)}k+
 \frac{b_2(w)+b_1'(w)b_1(w)}{k^2}+O(k^{-3}).
$$
Only the displayed smooth functions $b_j$ need Taylor expansion. At $t=w$, $[A]=2\alpha$, $\bar A=6wc$ and $[v]=\alpha(1+3w)$. Taking $s=k\sqrt t$ gives the stated result. Finally the density jump gives
$$
 Z=-\frac{[V+c']}{\alpha(1+w)}
   =-\frac{B(w)+4c}{1+w}+O(k^{-1}),
$$
which proves the compression formula.

## Numerical cross-check at radius 1.8

Take $\mu=8$ and $e=1.8$ as in [HDblast][vac]. Here $w\simeq0.57658997$ and the constant correction to $s$ is approximately $-0.33456924$. To expose the next term set
$$
 H_k=k\left(s-k\sqrt w+\frac{\alpha}{2}\sqrt{\frac{1+w}{w}}\right).
$$

| Pressure slope | $H_k$ at $\ell=80$ | $\ell=160$ | $\ell=320$ | Predicted limit | $Z$ at $\ell=320$ | Limit of $Z$ |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 12.3069 | 12.1341 | 12.0255 | 11.9033 | −5.6665 | −5.6498 |
| 1/3 | 5.0400 | 4.9735 | 4.9391 | 4.9040 | −3.5792 | −3.5801 |
| 1 | −0.21745 | −0.21649 | −0.21605 | −0.21564 | −2.0603 | −2.0662 |

[The checker](check_related.py) verifies the change of radial variables, the dilute drives and the expansion algebra with SymPy. Independently it integrates the Riccati angle $\arctan(q/k)$ with DOP853 from $kx=-35$ to the shell, starting at both endpoints of the range $[0,\pi/2]$. Scalar comparison traps any positive incoming ratio between those two solutions for these large degrees. The numerical terminal angles differ by less than $10^{-10}$. The code zeros the lapse mismatch after solving the other two conditions and then checks (1) using the calculated tides and density. For $\sigma=1$ it reproduces all three [previous rates][vac] to the six decimal places published. The numerics check the derivation and do not certify finite-degree error bounds.

## Public records and related projects

The [snapshot](INVENTORY.json) on 19 December 2026 UTC checks the [previous inventory](../../checkpoint_2026_12_18/medium/INVENTORY.json). Two creator-name searches using different page sizes agreed on **217 public Zenodo versions across nine concepts**. An ORCID search matched 207 of these. Ten name-only matches remain unattributed. The four additions were [the earlier tensor study](https://doi.org/10.5281/zenodo.25400740), [shell ripples](https://doi.org/10.5281/zenodo.25400717), [causal reply](https://doi.org/10.5281/zenodo.25400986) and [tidal bending](https://doi.org/10.5281/zenodo.25401369).

Seven GitHub main branches were compared. HDblast added four commits and the Unified Theory repository added two. The opening sections of the unchanged AntiMatter, black-holes-hrf, dmde-research, faster-than-light and Millennium-Prize-Problems repositories supplied no further material law for this calculation. The review covered public metadata, selected source files and project pages including the [HDblast arrival comparison](https://maldonado-research.github.io/HDblast/arrival/). The [causal deadline][reply] limits feedback from a distant receiver in the discharging model. That model's [regular launch conditions][launch] can also exclude an initial seed allowed by a static mode calculation. Neither result supplies the dynamical boundary data for a cloud. No cosmological inference or claim of historical priority follows.

[vac]: https://github.com/maldonado-research/HDblast/blob/64b7307ef08d459e3f0ea46fbef04f7bc0ccee73/research/HDBLAST_SHELL_RIPPLES_20261218/vacuum.md
[local]: https://github.com/maldonado-research/HDblast/blob/64b7307ef08d459e3f0ea46fbef04f7bc0ccee73/research/HDBLAST_SHELL_RIPPLES_20261218/local.md
[sign]: https://github.com/maldonado-research/HDblast/blob/64b7307ef08d459e3f0ea46fbef04f7bc0ccee73/research/HDBLAST_SHELL_RIPPLES_20261218/sign.md
[tide]: https://github.com/maldonado-research/HDblast/blob/64b7307ef08d459e3f0ea46fbef04f7bc0ccee73/research/HDBLAST_TIDAL_BENDING_20261219/intrinsic.md
[reply]: https://github.com/maldonado-research/HDblast/blob/64b7307ef08d459e3f0ea46fbef04f7bc0ccee73/research/HDBLAST_CAUSAL_REPLY_20261218/README.md
[launch]: https://github.com/maldonado-research/HDblast/blob/64b7307ef08d459e3f0ea46fbef04f7bc0ccee73/research/HDBLAST_TIDAL_BENDING_20261219/extension.md
