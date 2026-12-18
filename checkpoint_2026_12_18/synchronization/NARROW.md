# Which part of the narrow pulse cost survives a change of gauge?

**The angular shear sets the leading cost in the narrow radial limit for a single scalar harmonic.** A second choice of the metric to switch removes the leading radial and mixed stresses. The remaining trace-free angular Hessian gives a matching lower bound over the scalar choices described here.

## Scope and order of limits

Use the core metric with $x=\arctan r$, $f=1+r^2$, $N=\sqrt f$ and a fixed compact annulus $0<r_-<r<r_+$. Let $Y$ be a real unit-sphere scalar harmonic of degree $\ell\ge2$, $k=\ell(\ell+2)$. Use $\int Y^2\,d\Omega=1$ unless otherwise stated. The result scales quadratically under constant rescaling of $Y$. Write
$$
 E_{AB}=\nabla_A\nabla_B Y+\frac{k}{3}Y\sigma_{AB},\qquad
 H_Y=\max_{S^3}|E|^2,\qquad U=\frac{p}{2r^{3/2}},
$$
where $\sigma$ is the unit sphere metric. The angular tensor $E$ is trace-free. The integrated Bochner identity with unit-sphere Ricci tensor $2\sigma$ gives $\int |E|^2=2k(k-3)/3>0$.

Take the [nonlinear clock budget](ACTUATOR.md) and [first gauge change](DESIGN.md). For the spatial part $2M$ of the metric perturbation at $T=0$ use orthonormal components and write
$$
 K=M-\mathbf 1\,{\rm tr}\,M,\qquad
 \mathcal I=\int_{r_-}^{r_+}\frac{r^3}{f^2}\max_{S^3}\|K\|_{\rm F}^2\,dr.
$$
The physical coefficient of the switch's second derivative is $K/(\kappa_5^2 f)$. For each fixed representative, first let the switch time $b$ tend to zero. The leading coefficient of the padded mass budget $b^6 M_c/\delta$, optimized over the stipulated switches and readouts, is $16384\,\mathcal I/(3\kappa_5^2g_c^2)$.

Next minimize that coefficient over smooth first-order scalar gauge changes in the **same harmonic** with support inside the fixed annulus. Finally shrink the width $\epsilon$ of the displacement
$$
 p_\epsilon(r)=P((r-r_*)/\epsilon)
$$
for a fixed smooth nonzero shape supported in $[-1,1]$ and fixed interior radius $r_*$. The smoothness used in the example below is finite and exceeds the six derivatives required for launch. The result is
$$
 \boxed{\inf_{\rm scalar\ gauges}\mathcal I=
 \underbrace{\frac{H_Y}{4}\int_{r_-}^{r_+}\frac{p_\epsilon^2}{f^2}\,dr}_{\mathcal I_{\rm shear}}
 +O(\epsilon^2)=
 \frac{\epsilon H_Y}{4 f(r_*)^2}\int_{-1}^1 P(v)^2\,dv+O(\epsilon^2).}
$$
Neither a simultaneous limit in $b,\epsilon$ nor a limit of increasing degree is intended. The initial radius and shape here are test parameters. The result does not assert that a prescribed receiver history can be held fixed while varying them.

## The second gauge choice

Primes in this section denote $\partial_x=f\partial_r$. Add a covariant spatial generator $\xi_x=uY,\ \xi_A=w\nabla_A Y$ to the [first choice](DESIGN.md), with $\xi_T=0$. The zero extrinsic curvature of the static time slices means $\xi_T$ could not change $M$ here. At the slice the general resulting matrix has entries
$$
 M_{rr}=CY,\qquad M_{rA}=D\nabla_A Y,\qquad M_{AB}=AY\sigma_{AB}+B E_{AB},
$$
$$
 \begin{aligned}
 C&=-2kU/3+(u'-ru)/f,& A&=u/r-kw/(3r^2),\\
 D&=-NU+(w'+u-2fw/r)/(2Nr),& B&=U+w/r^2.
 \end{aligned}
$$
These follow from the spatial Christoffel coefficients $\Gamma^x_{xx}=r$, $\Gamma^x_{AB}=-r\sigma_{AB}$ and $\Gamma^A_{xB}=(f/r)\delta^A_B$. Taking the trace gives
$$
 \|K\|_{\rm F}^2=[9A^2+3(C+2A)^2]Y^2+2D^2|\nabla Y|^2+B^2|E|^2. \tag{1}
$$

Choose a smooth radial cutoff $\chi$ equal to one up to and across the pulse and decaying to zero in a fixed outer collar before $r_+$. Use
$$
 J(r)=\int_{r_-}^r \frac{2k}{3N(s)}U(s)\,ds,\qquad
 u=N\chi J,\qquad w=3ru/k .
$$
The integral is with respect to radius. Since $N'=rN$, the entries become
$$
 A=0,\qquad C=N J\,\partial_r\chi,\qquad
 D=\frac{(k-3)u}{2kNr}+\frac{3N}{2k}C,\qquad
 B=U+\frac{3u}{kr}.
$$
In particular $C=0$ across the pulse and $u,D,C$ are uniformly $O(\epsilon)$ throughout the annulus. The shift can be extended constantly in time near the launch slice, with a smooth temporal cutoff elsewhere. Applying the switch after this change gives a different conserved signed source, with a gauge-equivalent vacuum launch. The radial integral is evaluated from the specified initial design. It requires prior knowledge of the shape.

Equation (1) now bounds the cost on the pulse by $\mathcal I_{\rm shear}+O(\epsilon^2)$, since $U$ is bounded on a region of length $2\epsilon$. The rest of the annulus costs $O(\epsilon^2)$ even if $J(r_+)\ne0$. No zero-integral restriction on the launch is needed.

## Why the remaining shear cannot be removed at leading order

Let $\mathcal I_o$ be the contribution outside the pulse interval. By the upper bound it suffices to consider competitors with $\mathcal I\le C_0\epsilon$ for sufficiently large fixed $C_0$. Integrating (1) over angles in place of taking its maximum, up to the sphere volume, controls $\|C\|_2^2+\|D\|_2^2$ by a constant times $\mathcal I$. The radial quadratic form in $(A,C)$ is positive definite and $\int|\nabla Y|^2=k$. The weight $r^3/f^2$ is bounded away from zero. The same estimate on the exterior uses only $\mathcal I_o$.

For a general competitor the first-order radial system is
$$
 \partial_r u=\frac r f u+C+\frac{2k}3U,\qquad
 \partial_r w=\frac{2w}r-\frac{u}{f}+\frac{2r}{N}(D+NU).
$$
Its coefficients are bounded and both data vanish at the left end. The $L^1$ norms of $C,D$ are $O(\sqrt{\mathcal I_o})$ outside the pulse and $O(\sqrt{\epsilon\mathcal I})=O(\epsilon)$ inside by Cauchy–Schwarz. Also $\|U\|_1=O(\epsilon)$. Integration or Grönwall therefore gives $\|u\|_\infty+\|w\|_\infty\le C_1(\sqrt{\mathcal I_o}+\epsilon)$.

On the pulse keep only the Hessian term of (1), maximized over angles. Expanding $(U+w/r^2)^2$ and dropping the positive square of $w/r^2$ gives
$$
 \mathcal I\ge\mathcal I_{\rm shear}+\mathcal I_o-
 C_2\epsilon(\sqrt{\mathcal I_o}+\epsilon)
 \ge\mathcal I_{\rm shear}-C_3\epsilon^2,
$$
by completing the square. All constants can depend on the fixed degree, shape and annulus. This argument permits gauges depending on the radial width even if their derivatives have no uniform pointwise bound.

## Size and limits of the saving

For a peak-one zonal harmonic, the angular bound in [the first design](DESIGN.md) gives $H_Y\le2k(k-3)/15$ while the pole there contributes $4k^2/3$. Thus the limiting ratio of the new optimized cost to that design is at most $(k-3)/(10k)$. This comparison is independent of the overall normalization. It concerns the chosen source, gain cap and radial padding. It gives no lower bound on all gravitational sources, and says nothing about how cheaply the readout itself can be prepared.

For a numerical illustration set $r_*=4$, $P(v)=[1-v^2]_+^8$ and take the peak-one degree-two harmonic $Y=1-4\sin^2\theta/3$. Here $H_Y=128/27$. Let $\chi$ decrease on $[4.25,4.45]$ with derivative proportional to $-[t(1-t)]^8$ in the normalized collar coordinate $t$. The [checker](check_narrow.py) maximizes the quadratic in $\sin^2\theta$ exactly at each quadrature point and compares 48 and 96 Gauss nodes per interval. The table uses the explicit gauge above. Its finite-width cost need not be minimal.

| Width $\epsilon$ | Constructed $\mathcal I$ | $\mathcal I_{\rm shear}$ | Difference divided by $\epsilon^2$ |
| ---: | ---: | ---: | ---: |
| 0.01000 | 0.000055328 | 0.000017760 | 0.375683 |
| 0.00500 | 0.000018272 | 0.000008880 | 0.375683 |
| 0.00250 | 0.000006788 | 0.000004440 | 0.375682 |
| 0.00125 | 0.000002807 | 0.000002220 | 0.375682 |

The last column illustrates the size of the subleading term. The fixed collar dominates some of these finite-width examples, even though its contribution is asymptotically smaller than the shear.
