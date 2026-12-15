# Can the wall curve differently at the same energy density?

**Yes, as a local test of the junction equations.** A transfer between scalar kinetic energy and a component with radiation pressure can leave the total density and momentum unchanged at one instant. It still changes the wall's pressure and intrinsic spacetime curvature. A calculation based only on density could miss this response.

## What carries over from HDblast

The [HDblast scalar study](https://doi.org/10.5281/zenodo.25215372) uses a [shared impulse][flat] that adds energy to one component while removing it from the other. It [compares two gauges][newton] after starting a separate flat four-dimensional model six or seven e-folds after contact. That [matching prescription][method] changes $H$ and removes spatial curvature, the quadratic density term, the bulk mass term and the channel forces. The flat-gauge lapse $-3q/H$ and the time shift $\Psi/H$ cannot be used at a bounce. The comparison supplies a useful test of energy accounting.

Take a nonconstant scalar harmonic and the [post-pulse wall conventions](../../checkpoint_2026_12_14/tensor/JUNCTION.md). Write $E=\delta e$, $h=e+p$, and $\delta T^0{}_i=\partial_i q$ in tension units. Under a time shift $t\mapsto t+T$,
$$
E\mapsto E+3HhT,\qquad q\mapsto q+hT .
$$
Thus the total comoving density $E-3Hq$ remains regular through $H=0$. When $h>0$ use the comoving perturbation $\delta_c X=\delta X+\dot X q/h$ of any background scalar $X$. This fixes the clock for comparing pressures even when the density itself is stationary.

## An exchange that the trace detects

Write $R$ for [material energy density](../../checkpoint_2026_12_13/bath/ACTION.md), $u$ for the background scalar velocity and $Q$ for the material momentum potential. A test direction on the comoving slice is
$$
\delta_c\phi=0,\qquad \delta_c u=\xi,\qquad
\delta_c R=-u\xi,\qquad Q=0 .
$$
Here $Q$ denotes the material contribution to the momentum potential. On this slice $q=Q-u\,\delta_c\phi=0$, $\delta_c e=0$ and $\delta_c p=u\xi-u\xi/3=2u\xi/3$. This uses the local stress law only. There is no assumption of a thermal noise source.

Let $\mathcal R_4$ denote the Ricci scalar of the wall's four-dimensional metric. With the bulk Einstein equation $R_{AB}=-4g_{AB}$ and reflection symmetry, the contracted Gauss equation gives, through linear order,
$$
\mathcal R_4=-12+K^2-K^a{}_b K^b{}_a
=-12+12(1+e)^2-18(1+e)h .
$$
Here $K$ is the trace of the extrinsic curvature. The Israel eigenvalues on the background are $-(1+e)+3h$ and three copies of $-(1+e)$. Off-diagonal momentum perturbations drop out of the linear trace, as does the projected Weyl tensor. The exchange therefore requires
$$
\boxed{\delta_c\mathcal R_4=-12(1+e)u\,\xi .}
$$

## Size at the first minimum

On the [prescribed launches](../../checkpoint_2026_12_13/bath/TURN.md) including [allowed mixtures](../../checkpoint_2026_12_14/net/SPECTRA.md), the coefficient at the minimum satisfies
$$
0.0078<12(1+e_b)u_b<0.0162 .
$$
To reproduce the interval, use the [filtered momentum](../../checkpoint_2026_12_14/net/NET.md) $L=P-\sqrt8 Z/100$ with $P=c^3u$, $c=a/4.7$. The minimum occurs at conformal time $1.97<\eta_b<5.5$. The short-lag kernel error implies $|Z_N-Z|\le0.001(0.162)$. From shoulder exit at $\eta_s<0.046$ to the minimum, $0.966<c\le1$, $0<L\le P$ and
$$
L'=c^4 F_s-8P/c^2-\sqrt8(Z_N-Z),\qquad
0.0025(3.13)<F_s<0.008 .
$$
Hence $L'<0.00846-8L$ with $L_s<0.028$. From $\eta=0.41$ the stronger cone $L\ge0.8868P$ gives $L'>0.00635-9.7L$. Both exponential suppression factors at the minimum are below $2^{-15}$. It follows that
$$
\frac{0.00635(1-2^{-15})}{9.7}<u_b<
\frac{0.00846/8+0.028(2^{-15})}{0.8868(0.966)^3} .
$$
Use $0<e_b<0.016$ to obtain the stated coefficient in model units. The [symbolic and rational checks](check_related.py) test the gauge change, curvature trace, compensated exchange and bounds.

This is a necessary response per unit velocity perturbation **if** the data extend to a regular coupled solution. The calculation neither constructs bulk initial data nor establishes a distant signal. In a different geometry the [Kerr propagation study][kerr] illustrates how propagation and unknown source mixtures can hide a local contrast. Its numerical factors apply to that scattering problem alone. The [project inventory](RELATED.json) also records three unchanged public repositories from the [previous comparison](../../checkpoint_2026_12_14/tensor/RELATED.md).

[flat]: https://github.com/maldonado-research/HDblast/blob/0e43eeb706d1e035612faff623dc52ddd73b826b/research/HDBLAST_SCALAR_POWER_20261214/flat.py

[newton]: https://github.com/maldonado-research/HDblast/blob/0e43eeb706d1e035612faff623dc52ddd73b826b/research/HDBLAST_SCALAR_POWER_20261214/newton.md

[method]: https://github.com/maldonado-research/HDblast/blob/0e43eeb706d1e035612faff623dc52ddd73b826b/research/HDBLAST_SCALAR_POWER_20261214/method.md

[kerr]: https://github.com/maldonado-research/black-holes-hrf/blob/5c10debdc1c18c67eb70d5489cccaa7fec16b810/research/exterior/README.md
