# What a relaxation rate can mean

The [layer calculation](RELAXATION.md) employs a material response that is stiff at the front and softer after relaxation. Two checks matter when interpreting this law. Its high-frequency speed is already at the light-speed limit in a simple isotropic comparison. Also, two rates in an average can arise from a single local clock.

## A familiar constitutive law

At a fixed point use local proper time, zero initial perturbations, Laplace variable $s$, rate $\lambda>0$ and fractional drop $0<a\le1$. The response to a unit step in compression is

$$
 M(s)=1-\frac{a\lambda}{s+\lambda},\qquad
 \mathcal L^{-1}[M(s)/s](t)=1-a+a\,e^{-\lambda t}.
$$

For $a<1$ this is the one-mode Zener law with relaxed modulus $1-a$, relaxation strength $a/(1-a)$ and rate $\lambda$. The endpoint $a=1$ gives a Maxwell response with zero relaxed modulus. [Lombard and Piraux, Eqs. (1)–(4)](https://arxiv.org/pdf/1012.2669v2) give the general viscoelastic formula.

There is a relativistic material precedent. [Ghosh et al., Eqs. (2.17)–(2.20)](https://arxiv.org/pdf/2608.07311v2) calculate a complex sound speed squared for hyperonic reactions in neutron stars. Their frequency dependence becomes $M(i\omega)$ with frozen slope 1, equilibrium slope $1-a$ and rate $\gamma=\lambda$. These normalized values are choices in our model. The paper supplies no microscopic rate for our cloud.

## A speed check in a homogeneous comparison

Consider an auxiliary isotropic fluid in flat spacetime with enthalpy density $w=e+p>0$, $X=\delta e/w$, velocity $v$, and bulk stress $q_i=\Pi_i/w$ for each independent relaxing mode. Use units with light speed 1, spatial coordinate $z$ and equilibrium pressure slope $c\ge0$. Set $a_i,\lambda_i>0$. Linearize about rest,

$$
 \dot X=-\partial_z v,\qquad
 \dot v=-\partial_z(cX+\sum_i q_i),\qquad
 \dot q_i=-a_i\partial_z v-\lambda_i q_i .
$$

The total pressure slope is $c+\sum_i a_i s/(s+\lambda_i)$. Multiplying the equations by $cX,v,q_i/a_i$ gives

$$
 \partial_t\frac{cX^2+v^2+\sum_i q_i^2/a_i}{2}
 +\partial_z\left[v(cX+\sum_i q_i)\right]
 =-\sum_i\lambda_i q_i^2/a_i.
$$

At $c=0$ this energy does not control $X$. For a nonzero characteristic speed $u$, the principal equations imply $uX=v$, $u q_i=a_i v$ and $u v=cX+\sum_i q_i$. Hence $u^2=c+\sum_i a_i$.

For one mode, choose $c=1-a$, $\tau_\Pi=1/\lambda$ and $\zeta=a w\tau_\Pi$. The speed reaches one. This **saturates** the bulk-only linear causality inequality $\tau_\Pi\ge\zeta/[(1-c)w]$ in [Denicol et al., Eqs. (3), (5)](https://arxiv.org/pdf/2608.19334v1). Adding a positive second strength at fixed $c$ and first strength would exceed that speed. Splitting the same total strength between two modes preserves it. This calculation concerns an auxiliary medium. The actual curved layers have anisotropic stress and radial motion. Their stability requires a separate analysis.

## A local test for more than one rate

Set $c=1-\sum_i a_i\ge0$ and denote the resulting total slope by $M$. For finitely many active modes write

$$
 1-M(s)=\frac{m_1}{s}-\frac{m_2}{s^2}+\frac{m_3}{s^3}+O(s^{-4}),
 \qquad m_j=\sum_i a_i\lambda_i^j .
$$

Pairing the cross terms gives a weighted variance identity,

$$
 m_1m_3-m_2^2=\sum_{i<j}a_i a_j\lambda_i\lambda_j(\lambda_i-\lambda_j)^2 .
$$

It vanishes exactly when all active rates coincide, assuming at least one active mode. A negative value rules out the entire positive finite mixture under these assumptions. The first two coefficients alone always admit a single-mode fit $\lambda_*=m_2/m_1$, $a_*=m_1^2/m_2\le\sum_i a_i$ by Cauchy–Schwarz.

**Example.** Two rates 1 and 3 with strengths $1/4$ each give $(m_1,m_2,m_3)=(1,5/2,7)$. A single rate $5/2$ with strength $2/5$ matches the first two. The third differs by $3/4$. A separate measurement of the relaxed slope would also distinguish them.

**Clock ambiguity.** For a static observer in the unperturbed geometry, $d\tau=dT/\cos x$. A local proper rate $\gamma$ becomes $\gamma/\cos x$ in coordinate time $T$. Two layers at $\cos x=17/20$ and $17/60$ both lie in the previous broad annulus. Give each the same proper rate $17/20$ and strength $1/2$. Their equally weighted coordinate-time response is **exactly** the two-rate function above at every frequency. Conversely a prescribed common coordinate rate requires varying proper rates. These are averages of isolated constitutive functions. The measured gravity signal also weights radii through propagation and source dynamics. Its raw coefficients cannot be substituted into this variance test.

[Exact checks](check_context.py) cover the speed, energy and step identities in representative dimensions, the variance formula for three modes, the two-rate example and the recorded search counts.

## What the tide measures

- [Kodama and Ishibashi, Eq. (3.17) and Appendix C](https://arxiv.org/pdf/hep-th/0305147v3) relate scalar master variables by a radial power in a constant-curvature background. Their angular dimension is three here. [Cai and Cao, Eq. (6.90)](https://arxiv.org/pdf/1306.4927v1) relate projected Weyl perturbations to metric invariants and discuss the vacuum restriction. These provide checks on the choice of variables. The [detector calculation](DETECTOR.md) derives the radial coefficient in this project's normalization.
- [Podolský and Švarc, Eqs. (11), (18)–(19)](https://arxiv.org/pdf/1201.4790v2) separate the isotropic cosmological contribution and the frame-dependent Weyl term in relative free fall. Maintaining a fixed radius in AdS requires acceleration. Local free-fall comparisons and an extended supported instrument have different dynamics.
- [Guerrieri et al., Eq. (51) and Fig. 5](https://arxiv.org/pdf/2612.27391v1) show strong transport-law dependence of high-frequency reflection in a viscous star. Their axial scattering experiment motivates varying the constitutive law. A reflected power ratio would lose the sign of the local return.

## Project comparisons and search scope

[HDblast's first recoil study](https://doi.org/10.5281/zenodo.25695401) shows why a steady source fit can fail when a wave starts from rest. Its [minimum-duration test](https://github.com/maldonado-research/HDblast/blob/b975e58d517229d5d0eeb77d1b452f53d154778a/research/HDBLAST_FIRST_RECOIL_20261227/front/window.md) assumes a scalar guide and a prescribed impulse ratio. Here the analogous check is to compare the instantaneous and relaxed pressure slopes. No guide time or recoil is transferred. [HDblast's receiver study](https://github.com/maldonado-research/HDblast/blob/b975e58d517229d5d0eeb77d1b452f53d154778a/research/HDBLAST_RECEIVER_TIDES_20261219/README.md) also distinguishes the tide of a wall from bulk curvature measured in the gap.

On 28 December 2026 UTC eight full-text literature searches returned 72 ranked passages from 42 distinct arXiv identifiers. Eleven PDFs were obtained and seven informed the comparisons above. Recent manuscripts are treated as preprints. The [search record](CONTEXT.json) also compares seven GitHub main branches with the [previous inventory](../../checkpoint_2026_12_27/quiet/INVENTORY.json). HDblast advanced by three commits and this project by two. The other five branches were unchanged. Before this release two public Zenodo searches by creator name agreed on 235 versions across nine concepts. Of those, 225 matched the ORCID search. Ten remain name-only matches. The additions were the first recoil study and [the quiet cloud study](https://doi.org/10.5281/zenodo.25695030). This review covers metadata and selected passages. It cannot establish priority or experimental support.
