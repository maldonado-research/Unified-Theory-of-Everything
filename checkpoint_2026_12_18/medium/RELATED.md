# Can a growing shell distortion coexist with oscillating tensor waves?

**Yes.** At radius 1.81 the static HDblast comparison has an oscillating radius and a growing scalar quadrupole for a perfect fluid with unit pressure slope. In the very same equilibrium the lowest pure tensor quadrupole has real angular frequency **2.959888645** per unit shell proper time. We derive a positive lower bound for the tensor spectrum and give a rational certificate for its first frequency. This resolves a distinction between two angular responses. It leaves the discharging emitter and the earlier scalar synchronization test open.

## Which perturbation grows?

Use the [two-vacuum shell][vac] from [HDblast's ripple study][rip], a unit-radius AdS background in five dimensions, an empty regular core, exterior mass parameter eight and a fixed conformal boundary metric. There is no receiving wall. At each radius choose its own equilibrium pressure. For the surface fluid take $C=dp/d\Sigma=1$, no shear modulus, no bending rigidity and no emission.

| Radius $R$ | Radial exponent squared | One growing scalar quadrupole exponent | Lowest tensor quadrupole angular frequency |
|---:|---:|---:|---:|
| 1.80 | $+0.12599866$ | $0.6207356934$ | $2.975278194$ |
| 1.81 | $-0.28000820$ | $0.2747658732$ | $2.959888645$ |

The first two result columns are from the HDblast [radial test][rad] and [scalar determinant bounds][cert]. The final column is calculated below. A positive scalar exponent multiplies time in a real exponential. A tensor frequency multiplies time in an oscillatory phase. All rates use the shell clock.

The shell's scalar displacement has a trace-free curvature shear proportional to a scalar-derived harmonic. On the unit three-sphere a symmetric transverse traceless tensor $Q^{ij}$ satisfies
$$
 \int Q^{ij}\left(\nabla_i\nabla_j Y+\frac L3\sigma_{ij}Y\right)d\Omega_3=0,
 \qquad L=\ell(\ell+2).
$$
The first term vanishes by parts and the second by the trace condition. The same orthogonality holds for symmetrized derivatives of vector shifts. Linear equations on this spherical background separate the harmonic types. A pure tensor metric variation $2r^2 hQ_{ij}$ also gives zero first variation of the spatial volume element, hence of its expansion for the static unperturbed flow with no velocity perturbation. Detecting shear alone would not identify its harmonic type. Neither the absence of tensor growth nor the positivity of its energy establishes stability of the shell.

## A tensor gap in the shell clock

Put $f_\pm=1+r^2-m_\pm/r^2$, $m_-=0$, $m_+=8$, $A=\sqrt{f_-(R)}$, $D=\sqrt{f_+(R)}>0$. In shell proper time $\tau$, the lapse is $N=\sqrt f/a$ with $a=A,D$ in the two regions. Use continuous outward optical distance $dX=a\,dr/f$ with $X(R)=0$. With the HDblast coupling $\kappa_5^2=6$, the density is $\Sigma=3(A-D)/(\kappa_5^2 R)$. Thus the product $\kappa_5^2\Sigma$ agrees with the combination used in [the thin-layer analysis](THIN.md).

For comparison also allow a surface shear modulus $G=\chi\Sigma\ge0$ with instantaneous mixed tensor stress $-2GhQ^i{}_j$. The perfect fluid has $\chi=0$. Since $N(R)=1$ here, the matching conditions are
$$
 [h]=0,\qquad [h_X]=\gamma h,\qquad
 \gamma=2\kappa_5^2G=\frac{6\chi(A-D)}R .
$$
Use the vacuum tensor equation on each side, $h=e^{-i\omega\tau}u(X)$, regular $u=O(r^\ell)$ at zero and normalizable $u=O(r^{-4})$ at infinity. Integrate the equation in divergence form with the stated jump, giving
$$
 \omega^2=
 \frac{\displaystyle\int r^3\left(|u_X|^2+
       \frac{L N^2}{r^2}|u|^2\right)dX+\gamma R^3|u(0)|^2}
 {\displaystyle\int r^3|u|^2\,dX}
 \ \ge\ L\min\left\{\frac1{R^2},\frac1{D^2}\right\}>0 .
$$
Inside, $N^2/r^2$ decreases to $1/R^2$. Outside it is $(1+r^{-2}-8r^{-4})/D^2$, whose only interior stationary point is a maximum at $r=4$ if included. The integral controls the spectrum by a positive gap even at zero shear modulus. In particular a negative derivative jump for the rescaled field $r^{3/2}h$ at $\chi=0$ is consistent with stability in this sector.

The optical interval has finite length. In the rescaled variable the endpoint potentials are positive inverse squares with leading coefficients $L+3/4$ and $15/4$ in inverse distance squared. The finite interface term is form-bounded by the one-dimensional trace inequality with arbitrarily small relative derivative bound. The resulting self-adjoint form has compact embedding into $L^2$ by the finite-interval Sobolev theorem. Its lowest mode can be chosen strictly positive inside, since taking the absolute value preserves the form and an interior zero of a nonnegative mode forces both Cauchy data to vanish by the equation and the jump. In particular the lowest squared frequency increases strictly with $\chi$ by testing the larger-$\chi$ minimizer in the smaller-$\chi$ quotient.

## Certified first frequencies

Each entry below gives the **center** of a proved open interval of radius $10^{-8}$ for the lowest $\ell=2$ angular frequency. The extra digits specify the rational comparison values.

| $R$ | Perfect fluid $\chi=0$ | Shear law $\chi=1/4$ |
|---:|---:|---:|
| 1.80 | 2.975278194031 | 3.020394153994 |
| 1.81 | 2.959888644783 | 3.003740671726 |

The shear law cancels the concentrated jump of the rescaled variable. It changes the frequency and leaves the distributed potential and the two clocks in place. This column specifies the tensor response alone. Adding shear in a complete material can alter the scalar modes and characteristic speeds. The quoted fluid growth rates apply only to the first column.

### Proof by positive comparison fields

Let $\mathcal A=-r^{-3}\partial_X(r^3\partial_X)+L N^2/r^2$ in the bulk. For a real positive continuous trial function $v$ with the correct endpoint behavior define the bulk residual $E=(\mathcal A-W^2)v$ and the jump defect $J=\gamma v(0)-[v_X]$. If $u_0$ is the positive ground state, integration by parts gives
$$
 (\omega_0^2-W^2)\int r^3u_0v\,dX
 =\int r^3u_0 E\,dX+R^3u_0(0)J.
$$
Thus strictly positive residual and defect prove a lower bound. Reversing both signs proves an upper bound. These tests select the lowest eigenvalue without counting nodes of an approximate solution.

For $\ell=2$ take $z=(r/R)^2$ inside and $z=(R/r)^2$ outside. In either case $0\le z\le1$. Set $v=z^b P(z)$ with $b=1,2$ respectively and $P(1)=1$. With $d=r\partial_r$, the bulk residual multiplied by $a^2r^2$ equals
$$
 -f^2 d^2v-f(2f+df)dv+(8f-W^2 a^2r^2)v .
$$
Divide by $z^b$ and, outside only, multiply by $z^2$ to obtain a polynomial. Its constant coefficient vanishes. The code checks the strict sign of the remaining polynomial after dividing by $z$. The shell defect times $R$ is $A(dv_-+6\chi)-D(dv_++6\chi)$ at $z=1$.

[The offline checker](check_related.py) first proposes degree-44 polynomials by collocation at the roots of the shifted Chebyshev polynomial with the tabulated center frequency. It rounds and normalizes to rational coefficients. For sign $s=+1$ below the center and $s=-1$ above, set $W$ to the center minus $s\,10^{-8}$ and add $s\,10^{-10}(z-1)$ to the inner polynomial to control the defect without changing continuity.

All subsequent sign decisions use rational or integer arithmetic. For a polynomial $\sum a_j z^j$ of degree at most $n$, the Bernstein coefficients are $\sum_{j\le i}\binom ij a_j/\binom nj$. Positivity of all coefficients suffices on the whole interval. Where needed, midpoint subdivision by de Casteljau's algorithm gives the same test on smaller intervals. This verifies $P>0$ and $sE>0$ throughout both open arms. Integer square roots enclose $A,D$ to $10^{-35}$ and give $sJ>0$. The certificate does not require an error model for the collocation approximation. It applies to the stated linear equation and boundary conditions.

## What changed in the project collection?

The [snapshot](INVENTORY.json) compared the public data against the [previous inventory](../budget/INVENTORY.json) on 18 December 2026 UTC. Two creator-name searches with different page sizes agreed on 213 Zenodo versions in nine concepts. The ORCID search confirmed 203 of them. Ten name-only matches remain unverified. The only added record was the [previous pulse budget](https://doi.org/10.5281/zenodo.25399685).

Seven GitHub main branches were checked. HDblast added four commits including [emitter response][response] and [shell ripples][rip]. The Unified Theory repository added two commits. The unchanged summaries of DMDE, AntiMatter, black-holes-hrf, faster-than-light and Millennium-Prize-Problems supplied no extra shell law used here. We reviewed selected source texts, the [HDblast site](https://maldonado-research.github.io/HDblast/) and its [arrival comparison](https://maldonado-research.github.io/HDblast/arrival/), plus Zenodo metadata. This was a targeted review. The comparison uses a static shell with no radiation, distinct from [the radiating model][flux]. No cosmological detection or priority claim follows.

[rip]: https://github.com/maldonado-research/HDblast/blob/274813be6daa43df21ee766e1dc07f18b5cf28a9/research/HDBLAST_SHELL_RIPPLES_20261218/README.md
[vac]: https://github.com/maldonado-research/HDblast/blob/274813be6daa43df21ee766e1dc07f18b5cf28a9/research/HDBLAST_SHELL_RIPPLES_20261218/vacuum.md
[rad]: https://github.com/maldonado-research/HDblast/blob/274813be6daa43df21ee766e1dc07f18b5cf28a9/research/HDBLAST_SHELL_RIPPLES_20261218/radial.md
[cert]: https://github.com/maldonado-research/HDblast/blob/274813be6daa43df21ee766e1dc07f18b5cf28a9/research/HDBLAST_SHELL_RIPPLES_20261218/certificate.md
[response]: https://github.com/maldonado-research/HDblast/blob/274813be6daa43df21ee766e1dc07f18b5cf28a9/research/HDBLAST_EMITTER_RESPONSE_20261218/README.md
[flux]: https://github.com/maldonado-research/HDblast/blob/274813be6daa43df21ee766e1dc07f18b5cf28a9/research/HDBLAST_SHELL_RIPPLES_20261218/flux.md
